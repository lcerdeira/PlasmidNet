#!/usr/bin/env python3
"""
Build synthetic test records from real plasmid sequences already downloaded
for the subset test.

Positive controls (must be merged with their origin):
    ZZROT    rotation of the origin by a random offset
    ZZRC     reverse complement of the origin
    ZZROTRC  reverse complement of a rotation

Negative controls (must NOT be merged with their origin):
    ZZSNP    one substitution
    ZZDEL    one base deleted
    ZZINV    an internal segment reverse-complemented in place
    ZZSWAP   two blocks exchanged (not a rotation)
    ZZDIMER  two tandem copies of the origin

Sub-sequence controls for the PLSDB-2021 rule (step 06 / filter
same_sample_subsequence):
    ZZFRAG     fragment spanning the linearisation point of a circular origin,
               same BioSample                      -> must be removed
    ZZFRAGX    fragment of the same origin, different BioSample and title
                                                   -> must be kept
    ZZFRAGLIN  fragment spanning the ends of an origin annotated LINEAR, same
               BioSample                           -> must be kept (no wrap-around
                                                      for linear molecules)

All synthetic records get accessions starting with 'ZZ' (they always rank
last, so the real record is always the one that is kept) and belong to the
"NCBI set".  Metadata rows are derived from the origin's row.

Writes into --out-dir:
    synthetic.fa                   FASTA of the synthetic records
    metadata_with_synthetic.tsv    real metadata + synthetic rows
    synthetic_design.tsv           what was built and what is expected
"""

import argparse
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import curlib  # noqa: E402
from curlib import revcomp  # noqa: E402

DESIGN_COLUMNS = ["accession", "kind", "origin", "origin_set", "origin_topology", "length", "offset",
                  "expect_same_group", "expect_relation", "expect_same_group_circular_only",
                  "expect_category"]


def rot(s, i):
    return s[i:] + s[:i]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True, help="store built from the REAL subset only")
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    curlib.ensure_dir(args.out_dir)

    store = curlib.SequenceStore(args.store)
    meta = curlib.load_metadata(args.metadata)
    index = store.index
    counts = {}
    for a in store.order:
        counts[index[a]["circ_key"]] = counts.get(index[a]["circ_key"], 0) + 1

    def clean(a):
        """A record that should sail through every quality filter."""
        m = meta.get(a)
        if not m or m["meta_status"] != "ok":
            return False
        h = curlib.title_rule_hits(m["title"])
        return (m["status"] == "live" and m["completeness"] == "complete" and m["genome"] == "plasmid"
                and m["gb_domain"] == "Bacteria" and not h["title_orlek_exclusion"]
                and not h["title_plsdb_query_terms"] and not h["title_patlas_origin_cds"]
                and int(index[a]["n_other"]) == 0 and m["biosample"])

    def pick(pred, label):
        cands = [a for a in sorted(store.order) if clean(a) and pred(a)]
        if not cands:
            raise SystemExit("no origin available for: %s" % label)
        return rng.choice(cands)

    def topo(a):
        return meta[a]["topology"]

    def L(a):
        return index[a]["length"]

    def plsdb(a):
        return curlib.truthy(index[a]["in_plsdb"])

    def unique(a):
        return counts[index[a]["circ_key"]] == 1

    origins = [
        ("plsdb_refseq_with_twin", pick(lambda a: plsdb(a) and a.startswith("NZ_") and topo(a) == "circular"
                                        and not unique(a) and 20000 <= L(a) <= 150000, "PLSDB RefSeq with twin")),
        ("plsdb_unique_circular", pick(lambda a: plsdb(a) and topo(a) == "circular" and unique(a)
                                       and 5000 <= L(a) <= 60000, "PLSDB unique circular")),
        ("ncbi_unique_circular", pick(lambda a: not plsdb(a) and topo(a) == "circular" and unique(a)
                                      and 40000 <= L(a) <= 250000, "NCBI unique circular")),
        ("ncbi_unique_linear", pick(lambda a: not plsdb(a) and topo(a) == "linear" and unique(a)
                                    and 5000 <= L(a) <= 250000, "NCBI unique linear-annotated")),
        ("ncbi_megaplasmid", pick(lambda a: not plsdb(a) and unique(a) and L(a) >= 1000000, "NCBI megaplasmid")),
        ("plsdb_small", pick(lambda a: plsdb(a) and topo(a) == "circular" and 1500 <= L(a) <= 5000,
                             "PLSDB small circular")),
    ]

    fasta, design, meta_rows = [], [], []
    serial = [0]

    def add(kind, origin, seq, offset, same, relation, same_strict, category,
            biosample=None, title_suffix=" [test %s]", topology=None):
        serial[0] += 1
        acc = "ZZ%s%02d.1" % (kind, serial[0])
        fasta.append((acc, seq))
        m = dict(meta[origin])
        m["accession"] = acc
        m["uid"] = ""
        m["slen"] = str(len(seq))
        m["sourcedb"] = "insd"
        m["assemblyacc"] = ""
        m["gb_refseq_source"] = ""
        m["gb_refseq_relation"] = ""
        m["status"] = "live"
        m["replacedby"] = ""
        if biosample is not None:
            m["biosample"] = biosample
            m["gb_biosample"] = biosample
        if title_suffix:
            m["title"] = m["title"] + (title_suffix % kind if "%s" in title_suffix else title_suffix)
        if topology:
            m["topology"] = topology
        meta_rows.append(m)
        design.append({"accession": acc, "kind": kind, "origin": origin,
                       "origin_set": "plsdb" if plsdb(origin) else "ncbi",
                       "origin_topology": topo(origin), "length": len(seq), "offset": offset,
                       "expect_same_group": same, "expect_relation": relation,
                       "expect_same_group_circular_only": same_strict, "expect_category": category})

    # ---- positive controls -------------------------------------------------
    for label, o in origins:
        s = store.get(o)
        n = len(s)
        circ = topo(o) == "circular"
        i = rng.randrange(1, n)
        # title unchanged on purpose: same description as the origin
        add("ROT", o, rot(s, i), i, "yes", "rotation", "yes" if circ else "no", "removed_duplicate", title_suffix="")
        add("RC", o, revcomp(s), 0, "yes", "reverse_complement", "yes", "removed_duplicate", title_suffix="")
        j = rng.randrange(1, n)
        add("ROTRC", o, revcomp(rot(s, j)), j, "yes", "rotation_revcomp", "yes" if circ else "no",
            "removed_duplicate", title_suffix="")

    # ---- negative controls -------------------------------------------------
    for label, o in origins[1:3] + origins[5:6]:
        s = store.get(o)
        n = len(s)
        p = rng.randrange(n // 4, 3 * n // 4)
        sub = b"A" if s[p:p + 1] != b"A" else b"C"

        def neg(kind, seq):
            add(kind, o, seq, p, "no", "different", "no", "kept_unique",
                biosample="SAMN_SYNTHETIC_%s_%d" % (kind, serial[0] + 1))
        neg("SNP", s[:p] + sub + s[p + 1:])
        neg("DEL", s[:p] + s[p + 1:])
        a, b = n // 5, 2 * n // 5
        neg("INV", s[:a] + revcomp(s[a:b]) + s[b:])
        c, d = 3 * n // 5, 4 * n // 5
        neg("SWAP", s[:a] + s[c:d] + s[b:c] + s[a:b] + s[d:])
        neg("DIMER", s + s)

    # ---- sub-sequence controls ----------------------------------------------
    o = origins[2][1]                      # NCBI unique circular
    s = store.get(o)
    n = len(s)
    start = n - n // 5
    add("FRAG", o, s[start:] + s[:n // 5], start, "no", "different", "no", "removed_qc")
    add("FRAGX", o, s[n // 4:n // 4 + n // 3], n // 4, "no", "different", "no", "kept_unique",
        biosample="SAMN_SYNTHETIC_OTHER_SAMPLE")
    o = origins[3][1]                      # NCBI unique, annotated linear
    s = store.get(o)
    n = len(s)
    start = n - n // 5
    add("FRAGLIN", o, s[start:] + s[:n // 5], start, "no", "different", "no", "kept_unique")
    store.close()

    with open(os.path.join(args.out_dir, "synthetic.fa"), "wb") as fh:
        for acc, seq in fasta:
            fh.write((">%s in-silico test record\n" % acc).encode("ascii"))
            fh.write(curlib.wrap_sequence(seq, 70))
    cols = list(next(iter(meta.values())).keys())
    curlib.write_tsv(os.path.join(args.out_dir, "metadata_with_synthetic.tsv"),
                     list(meta.values()) + meta_rows, cols)
    curlib.write_tsv(os.path.join(args.out_dir, "synthetic_design.tsv"), design, DESIGN_COLUMNS)
    curlib.atomic_write_text(os.path.join(args.out_dir, "synthetic_accessions.txt"),
                             "\n".join(a for a, _ in fasta) + "\n")
    curlib.log("synthetic records: %d (%d positive, %d negative, 3 sub-sequence controls); origins: %s"
               % (len(fasta), 3 * len(origins), 15, ", ".join("%s=%s" % x for x in origins)))


if __name__ == "__main__":
    main()
