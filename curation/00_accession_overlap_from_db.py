#!/usr/bin/env python3
"""
Step 00 - FASTA-free, network-free accession-level overlap analysis.

Reads the two record sets straight from the PlasmidNet SQLite database
(read-only):

    nuccore      PLSDB 2025 records (NUCCORE_ACC)
    ncbi_extra   additional plasmids harvested from NCBI Nucleotide

and reports
  * identical accession.version present in both tables,
  * the same accession with a different version,
  * RefSeq/INSDC twins (NZ_CP157109.1 <-> CP157109.1; and, when the PLSDB
    nuccore.csv from Figshare is given, NC_ records and their INSDC source
    through PLSDB's own NUCCORE_DuplicatedEntry column),
  * a preview of the literature title filters on the stored descriptions.

It also exports the accession lists needed by the later steps, so that the
480 MB database does not have to be copied to the HPC.

The database does not store NUCCORE_DuplicatedEntry, so without nuccore.csv
the INSDC source of the NC_ records stays unknown and about 3,500 twin pairs
are missed.  The file is looked for automatically in <out-dir>/nuccore.csv and
<out-dir>/../01_plsdb/nuccore.csv; to get it (18 MB, no sequences):

    python3 01_download_plsdb.py --out-dir WORK/01_plsdb --skip-fasta

All outputs, including the report, go to --out-dir (never into the repository
unless --report says so).

Usage:
    python3 00_accession_overlap_from_db.py --out-dir WORK/00_db \
        [--db ../data/plsdb.db] [--plsdb-nuccore-csv WORK/01_plsdb/nuccore.csv] \
        [--report somewhere/accession_overlap_report.md]
"""

import argparse
import collections
import csv
import os
import random
import sqlite3
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import fmt_int, md_table, parse_accession  # noqa: E402


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=os.path.join(here, "..", "data", "plsdb.db"))
    ap.add_argument("--ncbi-list", default=os.path.join(here, "..", "data", "ncbi_accessions.txt"),
                    help="harvested accession list (only compared with the ncbi_extra table)")
    ap.add_argument("--plsdb-nuccore-csv", default="",
                    help="optional nuccore.csv of PLSDB 2024_05_31_v2 from Figshare (written by step 01); "
                         "adds PLSDB's declared INSDC twin (needed for NC_ records) and its STATUS column")
    ap.add_argument("--out-dir", required=True, help="directory for the TSV outputs (not inside the repo)")
    ap.add_argument("--report", default="", help="default: <out-dir>/accession_overlap_report.md")
    ap.add_argument("--examples", type=int, default=6)
    args = ap.parse_args()

    curlib.ensure_dir(args.out_dir)
    if not args.report:
        args.report = os.path.join(args.out_dir, "accession_overlap_report.md")
    if not args.plsdb_nuccore_csv:
        for cand in (os.path.join(args.out_dir, "nuccore.csv"),
                     os.path.join(args.out_dir, os.pardir, "01_plsdb", "nuccore.csv")):
            if os.path.exists(cand):
                args.plsdb_nuccore_csv = os.path.normpath(cand)
                curlib.log("using PLSDB nuccore.csv found at %s" % args.plsdb_nuccore_csv)
                break
        else:
            curlib.log("WARNING: no PLSDB nuccore.csv given or found - NC_ records cannot be matched to their "
                       "INSDC source (about 3,500 twin pairs will be missing). Get the file with: "
                       "01_download_plsdb.py --out-dir <dir> --skip-fasta, then pass --plsdb-nuccore-csv.")
    con = sqlite3.connect("file:%s?mode=ro" % os.path.abspath(args.db), uri=True)
    pl_rows = con.execute(
        "SELECT NUCCORE_ACC, NUCCORE_Description, NUCCORE_Length, NUCCORE_Source, "
        "NUCCORE_Topology, NUCCORE_Completeness, NUCCORE_CreateDate FROM nuccore").fetchall()
    nc_rows = con.execute(
        "SELECT accession, description, length, topology, create_date, organism FROM ncbi_extra").fetchall()
    con.close()
    pl = dict((r[0], r) for r in pl_rows)
    nc = dict((r[0], r) for r in nc_rows)
    unparsed = [a for a in list(pl) + list(nc) if not parse_accession(a)]

    declared = {}
    plsdb_status = {}
    if args.plsdb_nuccore_csv:
        with open(args.plsdb_nuccore_csv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r.get("NUCCORE_DuplicatedEntry"):
                    declared[r["NUCCORE_ACC"]] = (r["NUCCORE_DuplicatedEntry"].strip(), "plsdb_duplicated_entry")
                if r.get("STATUS"):
                    plsdb_status[r["NUCCORE_ACC"]] = (r["STATUS"], r.get("STATUS_note", ""))

    rec = curlib.reconcile_accessions(pl.keys(), nc.keys(), declared)
    pairs = rec["pairs"]
    info = rec["per_accession"]

    def length_of(a):
        if a in pl:
            return pl[a][2]
        if a in nc:
            return nc[a][2]
        return None

    for p in pairs:
        la, lb = length_of(p["acc_a"]), length_of(p["acc_b"])
        p["len_a"], p["len_b"] = la, lb
        p["same_length"] = "yes" if la == lb else "no"

    curlib.write_tsv(os.path.join(args.out_dir, "accession_pairs.tsv"), pairs,
                     ["relation", "acc_a", "set_a", "acc_b", "set_b", "same_version",
                      "evidence", "len_a", "len_b", "same_length"])

    # ---- exports for the later steps -----------------------------------
    curlib.atomic_write_text(os.path.join(args.out_dir, "plsdb_accessions.txt"),
                             "\n".join(sorted(pl)) + "\n")
    curlib.atomic_write_text(os.path.join(args.out_dir, "ncbi_accessions.txt"),
                             "\n".join(sorted(nc)) + "\n")
    rows = []
    for a in sorted(set(pl) | set(nc)):
        d = info[a]
        if a in pl:
            r = pl[a]
            title, length, topo, cdate = r[1], r[2], r[4], r[6]
        else:
            r = nc[a]
            title, length, topo, cdate = r[1], r[2], r[3], r[4]
        rows.append({"accession": a, "in_plsdb": int(a in pl), "in_ncbi": int(a in nc),
                     "source_db": d["source_db"], "db_length": length, "db_topology": topo,
                     "db_create_date": cdate, "twin": d["twin"], "twin_sets": d["twin_sets"],
                     "twin_same_version": d["twin_same_version"], "twin_evidence": d["twin_evidence"],
                     "other_versions": d["other_versions"], "db_title": title})
    curlib.write_tsv(os.path.join(args.out_dir, "db_records.tsv"), rows,
                     ["accession", "in_plsdb", "in_ncbi", "source_db", "db_length", "db_topology",
                      "db_create_date", "twin", "twin_sets", "twin_same_version", "twin_evidence",
                      "other_versions", "db_title"])

    # ---- counts -----------------------------------------------------------
    def prefix_counts(accs):
        c = collections.Counter()
        for a in accs:
            p = parse_accession(a)
            c[(p[0] + "_") if p and p[0] else "INSDC (no prefix)"] += 1
        return c

    exact_both = sorted(set(pl) & set(nc))
    vd = [p for p in pairs if p["relation"] == "version_difference"]
    tw = [p for p in pairs if p["relation"] == "refseq_insdc_twin"]

    def cat(p):
        a_pl, a_nc = "plsdb" in p["set_a"], "ncbi" in p["set_a"]
        b_pl, b_nc = "plsdb" in p["set_b"], "ncbi" in p["set_b"]
        if a_pl and b_nc and not b_pl:
            return "PLSDB RefSeq <-> NCBI-set INSDC"
        if b_pl and a_nc and not a_pl:
            return "PLSDB INSDC <-> NCBI-set RefSeq"
        if a_pl and b_pl:
            return "both in PLSDB"
        return "both in NCBI set"

    def vd_cat(p):
        sa, sb = p["set_a"], p["set_b"]
        if sa == sb == "plsdb":
            return "both versions in PLSDB"
        if sa == sb == "ncbi":
            return "both versions in NCBI set"
        return "one version in PLSDB, other in NCBI set"

    tw_by = collections.defaultdict(list)
    for p in tw:
        tw_by[cat(p)].append(p)
    vd_by = collections.defaultdict(list)
    for p in vd:
        vd_by[vd_cat(p)].append(p)

    # NCBI-set records redundant at accession level
    ncbi_twin_of_plsdb = set()
    ncbi_twin_of_plsdb_samever = set()
    for p in tw:
        for x, y in ((p["acc_a"], p["acc_b"]), (p["acc_b"], p["acc_a"])):
            if x in nc and x not in pl and y in pl:
                ncbi_twin_of_plsdb.add(x)
                if p["same_version"] == "yes":
                    ncbi_twin_of_plsdb_samever.add(x)
    ncbi_version_of_plsdb = set()
    for p in vd:
        for x, y in ((p["acc_a"], p["acc_b"]), (p["acc_b"], p["acc_a"])):
            if x in nc and x not in pl and y in pl:
                ncbi_version_of_plsdb.add(x)
    redundant_with_plsdb = ncbi_twin_of_plsdb | ncbi_version_of_plsdb | set(exact_both)
    # within the NCBI set: INSDC member of a RefSeq/INSDC pair where both are NCBI-only
    within_ncbi_insdc = set()
    for p in tw_by["both in NCBI set"]:
        insdc = p["acc_b"] if curlib.is_refseq(p["acc_a"]) else p["acc_a"]
        if insdc not in redundant_with_plsdb:
            within_ncbi_insdc.add(insdc)
    remaining = set(nc) - redundant_with_plsdb - within_ncbi_insdc

    plsdb_with_twin_in_ncbi = set()
    for p in tw:
        for x, y in ((p["acc_a"], p["acc_b"]), (p["acc_b"], p["acc_a"])):
            if x in pl and y in nc:
                plsdb_with_twin_in_ncbi.add(x)

    # harvested list vs table
    lst = curlib.read_accession_list(args.ncbi_list) if args.ncbi_list and os.path.exists(args.ncbi_list) else None

    # title rule preview
    def title_preview(d):
        c = collections.Counter()
        n_any = 0
        ex = collections.defaultdict(list)
        for a, r in d.items():
            h = curlib.title_rule_hits(r[1] or "")
            trig = [k for k in h if h[k] and k != "title_orlek_inclusion_match"]
            if trig:
                n_any += 1
            for k in trig:
                c[k] += 1
                if len(ex[k]) < 2:
                    ex[k].append((a, h[k], (r[1] or "")[:110]))
        return n_any, c, ex

    pl_any, pl_c, _ = title_preview(pl)
    nc_any, nc_c, nc_ex = title_preview(nc)
    nc_title_flagged_remaining = sum(
        1 for a in remaining
        if any(v for k, v in curlib.title_rule_hits(nc[a][1] or "").items()
               if k in ("title_orlek_exclusion", "title_plsdb_query_terms", "title_patlas_origin_cds")))

    rng = random.Random(1)

    def examples(plist, n=args.examples):
        plist = sorted(plist, key=lambda p: (p["acc_a"], p["acc_b"]))
        if len(plist) > n:
            plist = sorted(rng.sample(plist, n), key=lambda p: (p["acc_a"], p["acc_b"]))
        return [(p["acc_a"], p["set_a"], p["acc_b"], p["set_b"], p["same_version"],
                 p["evidence"], p["len_a"], p["len_b"]) for p in plist]

    ex_header = ["RefSeq / lower version", "set", "INSDC / higher version", "set",
                 "same version", "evidence", "length A", "length B"]

    # ---- report -------------------------------------------------------------
    L = []
    L.append("# Accession-level overlap between PLSDB (`nuccore`) and the NCBI additions (`ncbi_extra`)")
    L.append("")
    L.append("Generated by `curation/00_accession_overlap_from_db.py` on %s from `%s` (read-only)."
             % (time.strftime("%Y-%m-%d"), os.path.relpath(os.path.abspath(args.db), os.path.join(here, ".."))))
    L.append("This analysis uses accession strings and the lengths stored in the database only. "
             "**No sequence was compared here**: sequence identity of the pairs below is established by "
             "steps 05-07 of the pipeline, from FASTA.")
    if args.plsdb_nuccore_csv:
        L.append("")
        L.append("Additional input: PLSDB `nuccore.csv` (Figshare 10.6084/m9.figshare.27252609.v2), used only for "
                 "the `NUCCORE_DuplicatedEntry` column (the INSDC record PLSDB itself lists as the twin of each "
                 "RefSeq record - the only FASTA-free way to resolve `NC_` records) and for the `STATUS` column.")
    else:
        L.append("")
        L.append("PLSDB `nuccore.csv` was not supplied: `NC_` records cannot be matched to their INSDC source "
                 "by accession alone and are **not** counted as twins below.")
    L.append("")
    L.append("## 1. Record sets")
    L.append("")
    pc, ncnt = prefix_counts(pl), prefix_counts(nc)
    keys = sorted(set(pc) | set(ncnt), key=lambda k: (k != "INSDC (no prefix)", k))
    L.append(md_table(["accession type", "PLSDB `nuccore`", "NCBI `ncbi_extra`"],
                      [[k, fmt_int(pc.get(k, 0)), fmt_int(ncnt.get(k, 0))] for k in keys]
                      + [["**total**", "**%s**" % fmt_int(len(pl)), "**%s**" % fmt_int(len(nc))]]))
    L.append("")
    if unparsed:
        L.append("Accessions that could not be parsed: %d (e.g. %s)." % (len(unparsed), ", ".join(unparsed[:5])))
        L.append("")
    if lst is not None:
        sl = set(lst)
        L.append("`data/ncbi_accessions.txt` lists %s accessions; %s of them are in `ncbi_extra`, "
                 "%s are missing from the table, and the table holds %s accessions that are not in the list%s."
                 % (fmt_int(len(sl)), fmt_int(len(sl & set(nc))), fmt_int(len(sl - set(nc))),
                    fmt_int(len(set(nc) - sl)),
                    (" (e.g. " + ", ".join(sorted(set(nc) - sl)[:4]) + ")") if set(nc) - sl else ""))
        L.append("The pipeline should be run on the table content (exported to `ncbi_accessions.txt` in the "
                 "step-00 output directory), not on the shorter list.")
        L.append("")
    L.append("## 2. Headline numbers")
    L.append("")
    rows = [
        ["Identical accession.version in both sets", fmt_int(len(exact_both))],
        ["Same accession, different version, one in each set", fmt_int(len(vd_by["one version in PLSDB, other in NCBI set"]))],
        ["RefSeq/INSDC twin pairs, PLSDB RefSeq <-> NCBI-set INSDC", fmt_int(len(tw_by["PLSDB RefSeq <-> NCBI-set INSDC"]))],
        ["RefSeq/INSDC twin pairs, PLSDB INSDC <-> NCBI-set RefSeq", fmt_int(len(tw_by["PLSDB INSDC <-> NCBI-set RefSeq"]))],
        ["RefSeq/INSDC twin pairs, both members in the NCBI set", fmt_int(len(tw_by["both in NCBI set"]))],
        ["RefSeq/INSDC twin pairs, both members in PLSDB", fmt_int(len(tw_by["both in PLSDB"]))],
        ["**PLSDB records with a twin in the NCBI set**",
         "**%s** of %s (%.1f%%)" % (fmt_int(len(plsdb_with_twin_in_ncbi)), fmt_int(len(pl)),
                                    100.0 * len(plsdb_with_twin_in_ncbi) / max(1, len(pl)))],
        ["**NCBI-set records that are the twin (or another version) of a PLSDB record**",
         "**%s** of %s (%.1f%%)" % (fmt_int(len(redundant_with_plsdb)), fmt_int(len(nc)),
                                    100.0 * len(redundant_with_plsdb) / max(1, len(nc)))],
        ["... of which the twin has exactly the version PLSDB/NCBI names", fmt_int(len(ncbi_twin_of_plsdb_samever))],
        ["NCBI-set INSDC records whose RefSeq twin is also in the NCBI set (and not already counted)",
         fmt_int(len(within_ncbi_insdc))],
        ["**NCBI-set records left after removing both kinds of accession-level redundancy**",
         "**%s** (%.1f%%)" % (fmt_int(len(remaining)), 100.0 * len(remaining) / max(1, len(nc)))],
        ["... of which flagged by a literature title filter (gene / complete cds / vector ...)",
         fmt_int(nc_title_flagged_remaining)],
    ]
    L.append(md_table(["quantity", "count"], rows))
    L.append("")
    L.append("Reading: about half of `ncbi_extra` is the INSDC (GenBank) copy of a record PLSDB already holds "
             "as RefSeq. The harvest query matched both copies and `ncbi_harvest.py` only skipped a record "
             "when the *same* accession string (with or without version) was already in PLSDB, so "
             "`CP157109.1` was not recognised as the source of `NZ_CP157109.1`.")
    L.append("")
    L.append("## 3. RefSeq/INSDC twins in detail")
    L.append("")
    rows = []
    for k in ("PLSDB RefSeq <-> NCBI-set INSDC", "PLSDB INSDC <-> NCBI-set RefSeq",
              "both in NCBI set", "both in PLSDB"):
        ps = tw_by[k]
        ev = collections.Counter(p["evidence"] for p in ps)
        rows.append([k, fmt_int(len(ps)),
                     fmt_int(sum(1 for p in ps if p["same_version"] == "yes")),
                     fmt_int(sum(1 for p in ps if p["same_version"] == "no")),
                     fmt_int(sum(1 for p in ps if p["same_version"] == "unknown")),
                     fmt_int(sum(1 for p in ps if p["same_length"] == "yes")),
                     fmt_int(sum(1 for p in ps if p["same_length"] == "no")),
                     "; ".join("%s: %s" % (e, fmt_int(n)) for e, n in sorted(ev.items()))])
    L.append(md_table(["pair type", "pairs", "same version", "different version", "version not stated",
                       "same length in DB", "different length in DB", "evidence"], rows))
    L.append("")
    L.append("`evidence`: `prefix` = the RefSeq accession is `NZ_` + the INSDC accession; "
             "`plsdb_duplicated_entry` = PLSDB's own `NUCCORE_DuplicatedEntry` column names the INSDC record. "
             "\"Different version\" means the INSDC record present is not the version the RefSeq record was "
             "made from (e.g. PLSDB holds `NZ_X.1`, the NCBI set holds `X.2`): these are *not* guaranteed to "
             "be the same sequence. \"Version not stated\": PLSDB names the INSDC source without a version number.")
    L.append("")
    nc_tw = [p for p in tw if p["acc_a"].startswith("NC_")]
    L.append("`NC_` records: %s twin pairs found (%s)."
             % (fmt_int(len(nc_tw)), "via PLSDB `NUCCORE_DuplicatedEntry`" if args.plsdb_nuccore_csv
                else "none can be found without NCBI/PLSDB metadata"))
    L.append("")
    for k in ("PLSDB RefSeq <-> NCBI-set INSDC", "PLSDB INSDC <-> NCBI-set RefSeq", "both in NCBI set", "both in PLSDB"):
        if not tw_by[k]:
            continue
        L.append("Examples - %s:" % k)
        L.append("")
        L.append(md_table(ex_header, examples(tw_by[k])))
        L.append("")
    if nc_tw:
        L.append("Examples - `NC_` records and their INSDC source:")
        L.append("")
        L.append(md_table(ex_header, examples(nc_tw)))
        L.append("")
    diffver = [p for p in tw if p["same_version"] == "no"]
    if diffver:
        L.append("Examples - twins whose versions do not correspond (%s pairs; sequence may differ):" % fmt_int(len(diffver)))
        L.append("")
        L.append(md_table(ex_header, examples(diffver)))
        L.append("")
    L.append("## 4. Same accession, different version")
    L.append("")
    rows = [[k, fmt_int(len(vd_by[k]))] for k in ("one version in PLSDB, other in NCBI set",
                                                  "both versions in PLSDB", "both versions in NCBI set")]
    L.append(md_table(["case", "pairs"], rows))
    L.append("")
    L.append("A cross-set count of zero is expected: `ncbi_harvest.py` dropped any NCBI hit whose accession "
             "(ignoring the version) was already in PLSDB. Version drift therefore only shows up through the "
             "twins (section 3).")
    L.append("")
    for k in ("one version in PLSDB, other in NCBI set", "both versions in PLSDB", "both versions in NCBI set"):
        if vd_by[k]:
            L.append("Examples - %s:" % k)
            L.append("")
            L.append(md_table(ex_header, examples(vd_by[k])))
            L.append("")
    L.append("## 5. Other observations from the database")
    L.append("")
    topo = collections.Counter((r[3] or "").lower() for r in nc.values())
    topo_counts = (fmt_int(topo.get("linear", 0)), fmt_int(len(nc)), fmt_int(topo.get("circular", 0)))
    if nc and topo.get("linear", 0) > 0.9 * len(nc):
        L.append("* `ncbi_extra.topology` is `linear` for %s of %s records (%s `circular`). This is an artefact "
                 "of earlier versions of `ncbi_harvest.py`, which did not read the topology from NCBI and fell "
                 "back to the word \"circular\" in the title. `python sync_ncbi.py --refresh-topology` "
                 "repairs the column; the pipeline does not use it (step 02 retrieves the topology from NCBI)."
                 % topo_counts)
    else:
        L.append("* `ncbi_extra.topology`: `linear` for %s of %s records, `circular` for %s, the rest not stated "
                 "by NCBI. The pipeline does not use this column (step 02 retrieves the topology from NCBI)."
                 % topo_counts)
    if plsdb_status:
        notes = collections.Counter(v[1] for v in plsdb_status.values())
        L.append("* %s of the %s `nuccore` records carry `STATUS = suppressed` in PLSDB's own `nuccore.csv` "
                 "(the PLSDB 2025 paper counts %s plasmids = %s - %s). Reasons given by PLSDB: %s."
                 % (fmt_int(len(plsdb_status)), fmt_int(len(pl)), fmt_int(len(pl) - len(plsdb_status)),
                    fmt_int(len(pl)), fmt_int(len(plsdb_status)),
                    "; ".join("%s (%d)" % (k, v) for k, v in notes.most_common())))
    L.append("* Title-filter preview (rules and citations are in `curation/README.md`; the real filtering "
             "happens in step 09 on the titles returned by NCBI):")
    L.append("")
    rule_names = [("title_orlek_exclusion", "Orlek et al. 2017 exclusion regex (used by PLSDB)"),
                  ("title_plsdb_query_terms", "PLSDB 2025 Entrez `NOT ...[TITL]` terms"),
                  ("title_patlas_origin_cds", "pATLAS: single 'origin' / single 'cds' in header"),
                  ("title_patlas_no_plasmid_keyword", "pATLAS: header lacks the word 'plasmid'")]
    L.append(md_table(["rule", "PLSDB records hit", "NCBI-set records hit"],
                      [[n, fmt_int(pl_c.get(k, 0)), fmt_int(nc_c.get(k, 0))] for k, n in rule_names]
                      + [["any of the above", fmt_int(pl_any), fmt_int(nc_any)]]))
    L.append("")
    if nc_ex.get("title_orlek_exclusion"):
        L.append("Examples of NCBI-set records hit by the Orlek/PLSDB exclusion regex:")
        L.append("")
        L.append(md_table(["accession", "matched term", "description (truncated)"],
                          [list(x) for x in nc_ex["title_orlek_exclusion"]]))
        L.append("")
    L.append("## 6. Files")
    L.append("")
    L.append("Written to the `--out-dir` given on the command line (kept outside the repository):")
    L.append("")
    L.append("* `accession_pairs.tsv` - every pair counted above (%s rows)" % fmt_int(len(pairs)))
    L.append("* `db_records.tsv` - one row per accession with its twin, if any (%s rows)" % fmt_int(len(rows) and len(set(pl) | set(nc))))
    L.append("* `plsdb_accessions.txt` (%s) and `ncbi_accessions.txt` (%s) - inputs for steps 02 and 03"
             % (fmt_int(len(pl)), fmt_int(len(nc))))
    L.append("")
    curlib.atomic_write_text(args.report, "\n".join(L) + "\n")
    curlib.log("report: %s" % args.report)
    curlib.log("PLSDB %d, NCBI %d; twin pairs %d; NCBI redundant with PLSDB %d; within-NCBI INSDC twins %d; remaining %d"
               % (len(pl), len(nc), len(tw), len(redundant_with_plsdb), len(within_ncbi_insdc), len(remaining)))


if __name__ == "__main__":
    main()
