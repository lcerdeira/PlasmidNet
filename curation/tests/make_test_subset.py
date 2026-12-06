#!/usr/bin/env python3
"""
Choose a small, deliberately awkward subset of accessions for the end-to-end
test (about 250-300 records, a few tens of Mbp).

Reads the PlasmidNet SQLite DB read-only and, optionally, PLSDB's nuccore.csv
and nucc_identical.csv (from Figshare, written by step 01 --skip-fasta).

Writes into --out-dir:
    plsdb_subset.txt     accessions that play the role of the PLSDB set
    ncbi_subset.txt      accessions that play the role of the NCBI set
    subset_design.tsv    accession, set, category (why it was chosen)

The selection is deterministic (fixed seed).
"""

import argparse
import csv
import os
import random
import sqlite3
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import curlib  # noqa: E402


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=os.path.join(here, "..", "..", "data", "plsdb.db"))
    ap.add_argument("--plsdb-nuccore-csv", default="")
    ap.add_argument("--plsdb-identical-csv", default="")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--seed", type=int, default=20261206)
    ap.add_argument("--max-len", type=int, default=250000, help="length cap for ordinary picks")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    curlib.ensure_dir(args.out_dir)

    con = sqlite3.connect("file:%s?mode=ro" % os.path.abspath(args.db), uri=True)
    pl = dict((r[0], r) for r in con.execute(
        "SELECT NUCCORE_ACC, NUCCORE_Description, NUCCORE_Length, NUCCORE_CreateDate FROM nuccore"))
    nc = dict((r[0], r) for r in con.execute(
        "SELECT accession, description, length, create_date, organism FROM ncbi_extra"))
    con.close()

    declared, suppressed = {}, []
    if args.plsdb_nuccore_csv:
        with open(args.plsdb_nuccore_csv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r.get("NUCCORE_DuplicatedEntry"):
                    declared[r["NUCCORE_ACC"]] = (r["NUCCORE_DuplicatedEntry"].strip(), "plsdb_duplicated_entry")
                if r.get("STATUS"):
                    suppressed.append(r["NUCCORE_ACC"])
    rec = curlib.reconcile_accessions(pl.keys(), nc.keys(), declared)
    tw = [p for p in rec["pairs"] if p["relation"] == "refseq_insdc_twin"]
    vd = [p for p in rec["pairs"] if p["relation"] == "version_difference"]

    def length(a):
        return (pl.get(a) or nc.get(a))[2]

    chosen = {}     # acc -> (set, category)

    def add(acc, category):
        if acc in chosen:
            return
        if acc in pl:
            chosen[acc] = ("plsdb", category)
        elif acc in nc:
            chosen[acc] = ("ncbi", category)

    def pick_pairs(pairs, n, category, cap=args.max_len):
        pairs = [p for p in sorted(pairs, key=lambda p: (p["acc_a"], p["acc_b"]))
                 if length(p["acc_a"]) <= cap and length(p["acc_b"]) <= cap
                 and p["acc_a"] not in chosen and p["acc_b"] not in chosen]
        for p in rng.sample(pairs, min(n, len(pairs))):
            add(p["acc_a"], category)
            add(p["acc_b"], category)

    def cat(p):
        a_pl, b_pl = p["acc_a"] in pl, p["acc_b"] in pl
        if a_pl and not b_pl:
            return "plsdb_refseq__ncbi_insdc"
        if b_pl and not a_pl:
            return "plsdb_insdc__ncbi_refseq"
        return "both_plsdb" if a_pl else "both_ncbi"

    same = [p for p in tw if p["same_version"] == "yes"]
    pick_pairs([p for p in same if cat(p) == "plsdb_refseq__ncbi_insdc" and p["acc_a"].startswith("NZ_")],
               40, "twin: PLSDB NZ_ RefSeq + NCBI INSDC")
    pick_pairs([p for p in same if cat(p) == "plsdb_refseq__ncbi_insdc" and p["acc_a"].startswith("NC_")],
               10, "twin: PLSDB NC_ RefSeq + NCBI INSDC source")
    pick_pairs([p for p in same if cat(p) == "plsdb_insdc__ncbi_refseq"], 6,
               "twin: PLSDB INSDC + NCBI NZ_ RefSeq")
    pick_pairs([p for p in same if cat(p) == "both_ncbi"], 8, "twin: both in NCBI set")
    drift = [p for p in tw if p["same_version"] == "no" and cat(p) in
             ("plsdb_refseq__ncbi_insdc", "plsdb_insdc__ncbi_refseq")]
    pick_pairs([p for p in drift if length(p["acc_a"]) != length(p["acc_b"])], 3,
               "twin with version drift (lengths differ)")
    pick_pairs([p for p in drift if length(p["acc_a"]) == length(p["acc_b"])], 4,
               "twin with version drift (same length)")
    pick_pairs([p for p in tw if cat(p) == "both_plsdb"], 3, "twin: both members inside PLSDB")
    pick_pairs([p for p in vd if p["acc_a"] in pl and p["acc_b"] in pl], 4,
               "two versions of one accession inside PLSDB", cap=400000)

    if args.plsdb_identical_csv:
        with open(args.plsdb_identical_csv, newline="", encoding="utf-8") as fh:
            ident = [(r["NUCCORE_ACC"], r["NUCCORE_Identical"]) for r in csv.DictReader(fh)]
        ident = [(a, b) for a, b in sorted(ident) if a in pl and b in pl
                 and length(a) <= 60000 and a not in chosen and b not in chosen]
        for a, b in rng.sample(ident, min(5, len(ident))):
            add(a, "PLSDB nucc_identical pair (different isolates, same sequence according to PLSDB)")
            add(b, "PLSDB nucc_identical pair (different isolates, same sequence according to PLSDB)")

    twin_members = set()
    for p in tw:
        twin_members.add(p["acc_a"])
        twin_members.add(p["acc_b"])

    # NCBI-set records that the literature title filters should remove
    by_term = {}
    for a in sorted(nc):
        if a in twin_members:
            continue
        h = curlib.title_rule_hits(nc[a][1] or "")
        if h["title_orlek_exclusion"] and nc[a][2] <= 60000:
            by_term.setdefault(h["title_orlek_exclusion"], []).append(a)
    for term in sorted(by_term):
        for a in rng.sample(by_term[term], min(2, len(by_term[term]))):
            add(a, "title filter expected: '%s'" % term)

    # non-bacterial / synthetic organisms
    def org_pick(pattern, n, category):
        accs = [a for a in sorted(nc) if pattern in (nc[a][4] or "").lower()
                and nc[a][2] <= args.max_len and a not in chosen and a not in twin_members]
        for a in rng.sample(accs, min(n, len(accs))):
            add(a, category)

    org_pick("saccharomyces", 2, "taxonomy filter expected: eukaryote")
    org_pick("synthetic construct", 2, "taxonomy filter expected: synthetic construct")
    org_pick("haloferax", 2, "archaeal plasmid (kept: PLSDB 2025 includes Archaea)")
    org_pick("sulfolobus", 1, "archaeal plasmid (kept: PLSDB 2025 includes Archaea)")
    for a in ("M11163.1", "M11815.1", "X51320.1", "A13198.1"):
        add(a, "title matches neither Orlek inclusion nor exclusion pattern / odd old record")

    # ordinary records, spread over submission years (different sequencing eras)
    def era(d):
        y = int((d or "0")[:4] or 0)
        return "<2008" if y < 2008 else "2008-2013" if y < 2014 else "2014-2018" if y < 2019 \
            else "2019-2022" if y < 2023 else "2023+"

    for name, table, date_i, n_per in (("ncbi", nc, 3, 7), ("plsdb", pl, 3, 5)):
        pools = {}
        for a in sorted(table):
            if a in twin_members or a in chosen or table[a][2] > args.max_len:
                continue
            if name == "ncbi" and curlib.title_rule_hits(table[a][1] or "")["title_orlek_exclusion"]:
                continue
            pools.setdefault(era(table[a][date_i]), []).append(a)
        for e in sorted(pools):
            for a in rng.sample(pools[e], min(n_per, len(pools[e]))):
                add(a, "no accession-level twin, %s-only, created %s" % (name.upper() if name == "ncbi" else "PLSDB", e))

    # two large molecules (throughput on megaplasmids)
    big = [a for a in sorted(nc) if 1000000 <= nc[a][2] <= 1800000 and a not in twin_members]
    for a in rng.sample(big, min(2, len(big))):
        add(a, "large NCBI-only record (1-1.8 Mb)")

    # a few records PLSDB itself marks as suppressed
    sup = [a for a in sorted(suppressed) if a in pl and pl[a][2] <= args.max_len and a not in chosen]
    for a in rng.sample(sup, min(4, len(sup))):
        add(a, "PLSDB STATUS=suppressed")

    rows = [{"accession": a, "set": s, "category": c, "db_length": length(a)}
            for a, (s, c) in sorted(chosen.items(), key=lambda kv: (kv[1][1], kv[0]))]
    curlib.write_tsv(os.path.join(args.out_dir, "subset_design.tsv"), rows,
                     ["accession", "set", "category", "db_length"])
    for name in ("plsdb", "ncbi"):
        accs = sorted(a for a, (s, _) in chosen.items() if s == name)
        curlib.atomic_write_text(os.path.join(args.out_dir, "%s_subset.txt" % name), "\n".join(accs) + "\n")
        curlib.log("%s subset: %d accessions, %.1f Mbp" % (name, len(accs), sum(length(a) for a in accs) / 1e6))
    cats = {}
    for r in rows:
        cats[r["category"]] = cats.get(r["category"], 0) + 1
    for c in sorted(cats):
        curlib.log("  %3d  %s" % (cats[c], c))


if __name__ == "__main__":
    main()
