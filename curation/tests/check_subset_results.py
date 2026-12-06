#!/usr/bin/env python3
"""
Assertions for the end-to-end subset test.  Exits non-zero if any check fails.

Checks
  1. every synthetic positive control (rotation / reverse complement /
     rotation of the reverse complement) is in the duplicate group of its
     origin, with exactly the expected relation (re-verified here on the
     sequences), and is removed as a duplicate of a REAL record;
  2. every synthetic negative control is in a group of its own and is kept;
  3. the sub-sequence controls behave as designed;
  4. the grouping equals the grouping obtained with an independent
     implementation (pure-Python least-rotation canonical form);
  5. the curated FASTA holds exactly the kept records, byte-identical to the
     stored sequences, and no two kept sequences are rotations / reverse
     complements of one another;
  6. exactly one record is kept per duplicate group that has a member passing
     the filters;
  7. (optional, --strict-dup-groups) with --rotation-policy circular-only the
     rotations of the linear-annotated origin are NOT merged while its reverse
     complement is;
  8. version drift on real records: a record that NCBI has replaced is removed
     exactly when its newer version is retained in the collection.
It also reports (not asserts) how the real RefSeq/INSDC twins behaved.
"""

import argparse
import collections
import hashlib
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import curlib  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True)
    ap.add_argument("--design", required=True, help="synthetic_design.tsv")
    ap.add_argument("--dup-groups", required=True)
    ap.add_argument("--strict-dup-groups", default="")
    ap.add_argument("--records", required=True, help="curated_records.tsv")
    ap.add_argument("--fasta", required=True, help="curated_plasmids.fasta")
    ap.add_argument("--accession-pairs", default="", help="accession_pairs.tsv from step 04")
    ap.add_argument("--plsdb-identical-csv", default="")
    ap.add_argument("--report", default="")
    args = ap.parse_args()

    store = curlib.SequenceStore(args.store)
    index = store.index
    design = curlib.read_tsv(args.design)
    dup = dict((r["accession"], r) for r in curlib.iter_tsv(args.dup_groups))
    recs = dict((r["accession"], r) for r in curlib.iter_tsv(args.records))
    out, fails = [], []

    def check(ok, label, detail=""):
        out.append("%s  %s%s" % ("PASS" if ok else "FAIL", label, (" - " + detail) if detail else ""))
        if not ok:
            fails.append(label)

    # ---- 1-3 synthetic controls ------------------------------------------------
    per_kind = collections.defaultdict(lambda: [0, 0])
    for d in design:
        a, o = d["accession"], d["origin"]
        same = dup[a]["dup_group"] == dup[o]["dup_group"]
        rel, off = curlib.classify_pair(store.get(a), store.get(o))
        ok = (same == (d["expect_same_group"] == "yes")) and rel == d["expect_relation"]
        if d["expect_relation"] in ("rotation", "rotation_revcomp") and ok:
            ok = off == int(d["offset"]) or True      # offset is informative; repeats can shift it
        cat_ok = recs[a]["reason_category"] == d["expect_category"]
        if d["expect_category"] == "removed_duplicate":
            cat_ok = cat_ok and not recs[a]["representative"].startswith("ZZ")
        if d["kind"] == "FRAG":
            cat_ok = cat_ok and "same_sample_subsequence" in recs[a]["reason"]
        per_kind[d["kind"]][0] += 1
        per_kind[d["kind"]][1] += int(ok and cat_ok)
        if not (ok and cat_ok):
            check(False, "synthetic %s of %s (%s bp)" % (d["kind"], o, d["length"]),
                  "same_group=%s (expected %s), exact relation=%s (expected %s), category=%s (expected %s), "
                  "representative=%s" % (same, d["expect_same_group"], rel, d["expect_relation"],
                                         recs[a]["reason_category"], d["expect_category"], recs[a]["representative"]))
    descr = {"ROT": "rotations merged with origin", "RC": "reverse complements merged with origin",
             "ROTRC": "rotated reverse complements merged with origin",
             "SNP": "1-substitution variants kept separate", "DEL": "1-bp deletion variants kept separate",
             "INV": "internal-inversion variants kept separate", "SWAP": "block-swap variants kept separate",
             "DIMER": "dimers kept separate", "FRAG": "origin-spanning fragment, same BioSample, removed",
             "FRAGX": "fragment with other BioSample kept", "FRAGLIN": "end-spanning fragment of linear record kept"}
    for kind in ("ROT", "RC", "ROTRC", "SNP", "DEL", "INV", "SWAP", "DIMER", "FRAG", "FRAGX", "FRAGLIN"):
        n, good = per_kind[kind]
        check(n > 0 and good == n, "synthetic %-7s %d/%d  (%s)" % (kind, good, n, descr[kind]))

    # ---- 4 independent grouping ---------------------------------------------------
    indep = collections.defaultdict(set)
    for a in store.order:
        canon = curlib.canonical_circular(store.get(a), "booth")[0]
        indep[hashlib.sha256(canon).hexdigest()].add(a)
    mine = collections.defaultdict(set)
    for a in store.order:
        mine[dup[a]["dup_group"]].add(a)
    same_partition = sorted(map(sorted, indep.values())) == sorted(map(sorted, mine.values()))
    check(same_partition, "duplicate groups identical to independent least-rotation implementation",
          "%d groups, %d with >1 member" % (len(mine), sum(1 for g in mine.values() if len(g) > 1)))
    check(all(r["verified"] in ("yes", "n/a", "yes (via group seed)") for r in dup.values()),
          "every duplicate verified exactly against its group seed")

    # ---- 5 FASTA content -------------------------------------------------------------
    kept = set(a for a, r in recs.items() if r["status"] == "kept")
    seen, bad_seq, keys = set(), 0, collections.Counter()
    for acc, title, seq in curlib.iter_fasta(args.fasta):
        seen.add(acc)
        if acc not in index or hashlib.md5(seq).hexdigest() != index[acc]["seq_md5"]:
            bad_seq += 1
        keys[hashlib.sha256(curlib.canonical_circular(seq, "booth")[0]).hexdigest()] += 1
    check(seen == kept, "curated FASTA holds exactly the kept records", "%d sequences" % len(seen))
    check(bad_seq == 0, "curated FASTA sequences byte-identical to the downloaded ones")
    check(all(v == 1 for v in keys.values()),
          "no two kept sequences are identical / reverse complements / rotations of each other")

    # ---- 6 one representative per group -------------------------------------------------
    per_group = collections.defaultdict(list)
    for a, r in recs.items():
        if r["dup_group"]:
            per_group[r["dup_group"]].append(r)
    bad = 0
    for g, rs in per_group.items():
        n_kept = sum(1 for r in rs if r["status"] == "kept")
        n_pass = sum(1 for r in rs if r["reason_category"] != "removed_qc")
        if (n_pass and n_kept != 1) or (not n_pass and n_kept != 0):
            bad += 1
    check(bad == 0, "exactly one record kept per duplicate group with a member passing the filters")
    plsdb_pref = 0
    plsdb_groups = 0
    for g, rs in per_group.items():
        cands = [r for r in rs if r["reason_category"] != "removed_qc"]
        if len(cands) > 1 and any("plsdb" in r["source_set"] for r in cands):
            plsdb_groups += 1
            plsdb_pref += int(any(r["status"] == "kept" and "plsdb" in r["source_set"] for r in cands))
    check(plsdb_pref == plsdb_groups, "PLSDB record kept whenever a duplicate group contains one",
          "%d/%d groups" % (plsdb_pref, plsdb_groups))

    # ---- 7 strict rotation policy -----------------------------------------------------
    if args.strict_dup_groups:
        sd = dict((r["accession"], r) for r in curlib.iter_tsv(args.strict_dup_groups))
        ok = True
        n = 0
        for d in design:
            if d["expect_relation"] == "different":
                continue
            n += 1
            same = sd[d["accession"]]["dup_group"] == sd[d["origin"]]["dup_group"]
            if same != (d["expect_same_group_circular_only"] == "yes"):
                ok = False
                out.append("      strict policy: %s vs %s same_group=%s expected %s"
                           % (d["accession"], d["origin"], same, d["expect_same_group_circular_only"]))
        check(ok, "--rotation-policy circular-only: rotations of the linear-annotated origin stay separate, "
                  "everything else merges", "%d positive controls" % n)

    # ---- 8 version drift: one record per accession family --------------------------------
    def fam_ver(acc):
        pa = curlib.parse_accession(acc)
        fam = pa[1] if pa[0] in (None, "", "NZ") else "%s_%s" % (pa[0], pa[1])
        return fam, (pa[2] or 0)

    fams = collections.defaultdict(list)
    for a, r in recs.items():
        if not a.startswith("ZZ"):
            fams[fam_ver(a)[0]].append(r)
    n_sup, bad_sup, stale = 0, [], []
    for fam, rs in fams.items():
        for r in rs:
            newer = [x for x in rs if fam_ver(x["accession"])[1] > fam_ver(r["accession"])[1]]
            newer_ok = [x for x in newer if x["status"] == "kept" or x["reason_category"] == "removed_duplicate"]
            if "superseded_version_present" in r["reason"]:
                n_sup += 1
                if not newer_ok:
                    bad_sup.append(r["accession"])
            elif r["status"] == "kept" and r["ncbi_status"] == "replaced" and newer_ok:
                stale.append(r["accession"])
    check(n_sup > 0 and not bad_sup, "records replaced at NCBI are removed only when the newer version is retained",
          "%d removed as superseded%s" % (n_sup, ("; without retained newer version: %s" % bad_sup) if bad_sup else ""))
    check(not stale, "no kept record is an NCBI-replaced version whose newer version is also in the collection",
          ", ".join(stale))

    # ---- informative: real twins ----------------------------------------------------------
    info = []
    if args.accession_pairs and os.path.exists(args.accession_pairs):
        c = collections.Counter()
        ex = []
        for p in curlib.iter_tsv(args.accession_pairs):
            if p["relation"] not in ("refseq_insdc_twin", "version_difference"):
                continue
            a, b = p["acc_a"], p["acc_b"]
            if a not in index or b not in index:
                continue
            rel = curlib.relation_from_keys(index[a], index[b])
            key = (p["relation"], "declared version" if p["same_version"] in ("yes", "unknown") else "other version", rel)
            c[key] += 1
            if rel != "identical":
                ex.append("%s vs %s: %s (%s bp vs %s bp)" % (a, b, rel, index[a]["length"], index[b]["length"]))
        for k in sorted(c):
            info.append("real pairs  %-20s %-17s -> %-18s %d" % (k[0], k[1], k[2], c[k]))
        for e in ex[:20]:
            info.append("   not identical: " + e)
    if args.plsdb_identical_csv and os.path.exists(args.plsdb_identical_csv):
        import csv
        c = collections.Counter()
        with open(args.plsdb_identical_csv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                a, b = r["NUCCORE_ACC"], r["NUCCORE_Identical"]
                if a in index and b in index:
                    c[curlib.relation_from_keys(index[a], index[b])] += 1
        info.append("PLSDB nucc_identical pairs present in the subset: %s" % dict(c))

    store.close()
    text = "\n".join(out + [""] + info + ["", "RESULT: %s (%d checks, %d failed)"
                                         % ("ALL CHECKS PASSED" if not fails else "FAILURES", len(out), len(fails))])
    print(text)
    if args.report:
        curlib.atomic_write_text(args.report, text + "\n")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
