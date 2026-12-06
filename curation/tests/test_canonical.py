#!/usr/bin/env python3
"""
Unit tests (no network, no data files) for the rotation/strand-invariant
canonical form and the exact pair classifier in curlib.py.

    python3 tests/test_canonical.py            # correctness
    python3 tests/test_canonical.py --bench    # + throughput benchmark
"""

import os
import random
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import curlib  # noqa: E402
from curlib import (canonical_circular, classify_pair, is_circular_subsequence,  # noqa: E402
                    least_rotation, revcomp, sequence_keys)


def rand_seq(rng, n, alphabet=b"ACGT"):
    return bytes(bytearray(rng.choice(alphabet) for _ in range(n)))


def rot(s, i):
    i %= len(s)
    return s[i:] + s[:i]


def brute_canonical(s):
    r = revcomp(s)
    return min([rot(s, i) for i in range(len(s))] + [rot(r, i) for i in range(len(r))])


def variants(rng, s, k=6):
    """A few random rotations of s and of its reverse complement."""
    n = len(s)
    out = [s, revcomp(s)]
    for _ in range(k):
        i = rng.randrange(n)
        out.append(rot(s, i))
        out.append(revcomp(rot(s, i)))
        out.append(rot(revcomp(s), rng.randrange(n)))
    return out


def check_invariance(rng, s, methods, label):
    keys = {}
    for m in methods:
        base = sequence_keys(s, m)["circ_key"]
        for v in variants(rng, s):
            k = sequence_keys(v, m)["circ_key"]
            assert k == base, "%s: circ_key not invariant (method %s, n=%d)" % (label, m, len(s))
        keys[m] = base
    # the canonical string must itself be a rotation of s or of revcomp(s)
    for m in methods:
        c, strand, off, _, _ = canonical_circular(s, m)
        src = s if strand == "+" else revcomp(s)
        assert c == rot(src, off), "%s: strand/offset do not reproduce the canonical form" % label
    return keys


def main():
    rng = random.Random(20261206)
    methods = ["booth"] + (["minhash"] if curlib.np is not None else [])
    print("numpy:", "yes" if curlib.np is not None else "NO (minhash method not tested)")

    # 1. least_rotation against brute force
    for _ in range(300):
        n = rng.randrange(1, 40)
        s = rand_seq(rng, n, b"AC")
        i = least_rotation(s)
        assert rot(s, i) == min(rot(s, j) for j in range(n))
    print("ok  least_rotation == brute force (300 short binary strings)")

    # 2. booth canonical == brute-force canonical
    for _ in range(100):
        s = rand_seq(rng, rng.randrange(1, 60))
        assert canonical_circular(s, "booth")[0] == brute_canonical(s)
    print("ok  booth canonical == brute-force canonical (100 strings)")

    # 3. invariance under rotation + reverse complement, many shapes
    cases = []
    for n in (1, 2, 5, 20, 21, 22, 83, 84, 85, 200, 1000, 5000, 60000):
        cases.append(("random n=%d" % n, rand_seq(rng, n)))
    cases.append(("with Ns", rand_seq(rng, 3000) + b"N" * 50 + rand_seq(rng, 2000)))
    cases.append(("IUPAC codes", rand_seq(rng, 4000, b"ACGTRYKMSWN")))
    cases.append(("homopolymer", b"A" * 500))
    unit = rand_seq(rng, 37)
    cases.append(("pure tandem repeat", unit * 80))
    mono = rand_seq(rng, 4000)
    cases.append(("dimer (2 tandem copies)", mono + mono))
    cases.append(("tandem array inside", rand_seq(rng, 3000) + unit * 40 + rand_seq(rng, 3000)))
    ir = rand_seq(rng, 600)
    cases.append(("inverted repeats", rand_seq(rng, 2000) + ir + rand_seq(rng, 1500) + revcomp(ir)))
    pal = rand_seq(rng, 300)
    cases.append(("reverse-palindromic molecule", pal + revcomp(pal)))
    all_keys = {}
    for label, s in cases:
        all_keys[label] = check_invariance(rng, s, methods, label)
    print("ok  circ_key invariant under rotation and reverse complement (%d shapes x %s)"
          % (len(cases), "/".join(methods)))

    # 4. tie handling: force the repetitive-anchor paths
    if curlib.np is not None:
        old = curlib.TIE_WORK_CAP
        try:
            for cap in (1, 5000, 200000):
                curlib.TIE_WORK_CAP = cap
                for label, s in cases:
                    check_invariance(rng, s, ["minhash"], label + " cap=%d" % cap)
        finally:
            curlib.TIE_WORK_CAP = old
        print("ok  invariance holds when the tie cap forces next-hash / Booth fallback")

    # 5. distinct molecules must get distinct keys
    base = rand_seq(rng, 20000)
    n = len(base)
    negs = {}
    p = 7777
    negs["1 substitution"] = base[:p] + (b"A" if base[p:p + 1] != b"A" else b"C") + base[p + 1:]
    negs["1-bp deletion"] = base[:p] + base[p + 1:]
    negs["1-bp insertion"] = base[:p] + b"G" + base[p:]
    negs["segment inverted in place"] = base[:5000] + revcomp(base[5000:9000]) + base[9000:]
    negs["two blocks swapped"] = base[:3000] + base[8000:12000] + base[3000:8000] + base[12000:]
    negs["dimer"] = base + base
    negs["reverse (not complement)"] = base[::-1]
    negs["complement (not reverse)"] = base.translate(curlib.COMP_TABLE)
    # inversion between inverted repeats: same canonical k-mer multiset, different molecule
    rep = rand_seq(rng, 500)
    a, b, c = rand_seq(rng, 4000), rand_seq(rng, 4000), rand_seq(rng, 4000)
    m1 = a + rep + b + revcomp(rep) + c
    m2 = a + rep + revcomp(b) + revcomp(rep) + c
    for m in methods:
        kb = sequence_keys(base, m)["circ_key"]
        for label, s in negs.items():
            assert sequence_keys(s, m)["circ_key"] != kb, "false merge: %s (%s)" % (label, m)
            assert classify_pair(s, base)[0] == "different", label
        assert sequence_keys(m1, m)["circ_key"] != sequence_keys(m2, m)["circ_key"], \
            "false merge: inversion between inverted repeats (%s)" % m
    assert classify_pair(m1, m2)[0] == "different"
    print("ok  %d kinds of near-identical but distinct molecules are NOT merged" % (len(negs) + 1))

    # 6. the two methods induce the same grouping
    if len(methods) == 2:
        pool = []
        for _ in range(40):
            s = rand_seq(rng, rng.randrange(100, 3000))
            pool.extend(variants(rng, s, 2))
            pool.append(rand_seq(rng, len(s)))
        gb, gm = {}, {}
        for i, s in enumerate(pool):
            gb.setdefault(sequence_keys(s, "booth")["circ_key"], set()).add(i)
            gm.setdefault(sequence_keys(s, "minhash")["circ_key"], set()).add(i)
        assert sorted(map(sorted, gb.values())) == sorted(map(sorted, gm.values()))
        print("ok  minhash and booth methods give identical groupings (%d sequences, %d groups)"
              % (len(pool), len(gb)))

    # 7. classify_pair
    s = rand_seq(rng, 5000)
    assert classify_pair(s, s) == ("identical", 0)
    assert classify_pair(revcomp(s), s) == ("reverse_complement", 0)
    assert classify_pair(rot(s, 1234), s) == ("rotation", 1234)
    rel, off = classify_pair(revcomp(rot(s, 1234)), s)
    assert rel == "rotation_revcomp" and off == 1234, (rel, off)
    assert classify_pair(s[:-1], s)[0] == "different"
    # lin_key: equal for a sequence and its reverse complement only
    assert sequence_keys(s)["lin_key"] == sequence_keys(revcomp(s))["lin_key"]
    assert sequence_keys(s)["lin_key"] != sequence_keys(rot(s, 5))["lin_key"]
    print("ok  classify_pair / lin_key")

    # 8. subsequence across the linearisation point
    frag = s[4800:] + s[:300]
    assert is_circular_subsequence(frag, s, True) == ("+", 4800)
    assert is_circular_subsequence(revcomp(frag), s, True) == ("-", 4800)
    assert is_circular_subsequence(frag, s, False) is None
    assert is_circular_subsequence(s[100:900], s, False) == ("+", 100)
    assert is_circular_subsequence(rand_seq(rng, 800), s, True) is None
    print("ok  is_circular_subsequence")

    if "--bench" in sys.argv:
        for method in methods:
            for n, reps in ((5000, 400), (100000, 60), (2000000, 3)):
                if method == "booth" and n > 100000:
                    reps = 1
                seqs = [bytes(bytearray(os.urandom(n))).translate(
                    bytes(bytearray(b"ACGT"[i & 3] for i in range(256)))) for _ in range(reps)]
                t = time.time()
                for q in seqs:
                    sequence_keys(q, method)
                dt = time.time() - t
                print("bench %-8s n=%-8d %6.1f Mbp/s (%d seqs, %.2fs)"
                      % (method, n, n * reps / dt / 1e6, reps, dt))
    print("ALL TESTS PASSED")


if __name__ == "__main__":
    main()
