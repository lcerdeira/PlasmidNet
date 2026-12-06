#!/usr/bin/env python3
"""
Step 07 - containment report: is PLSDB contained in the NCBI set?

For every PLSDB record two independent questions are answered:

  by accession  is the same accession.version, another version of it, or its
                RefSeq/INSDC twin present in the NCBI set?   (step 04)
  by sequence   does the NCBI set hold a record whose sequence is identical,
                the reverse complement, or a rotation of it? (steps 05/06)

and the two answers are cross-tabulated, which exposes the interesting
disagreements:

  accession yes / sequence no   the twin exists but its sequence differs
                                (typically a version change after PLSDB's
                                snapshot of 2024-05-31)
  accession no / sequence yes   the same molecule under an unrelated accession
                                (e.g. the same plasmid from another isolate)

The mirror table is produced for the NCBI set (which NCBI records duplicate a
PLSDB record, duplicate another NCBI record, or are new).

Outputs (in --out-dir):
    plsdb_in_ncbi.tsv        one row per PLSDB record
    ncbi_vs_plsdb.tsv        one row per NCBI-set record
    containment_report.md
    containment_stats.json

Usage:
    python3 07_containment_report.py --store WORK/05_store --dup-groups WORK/06_dedup/dup_groups.tsv \
        --accession-status WORK/04_reconcile/accession_status.tsv --out-dir WORK/07_containment
"""

import argparse
import collections
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import fmt_int, log, md_table, truthy  # noqa: E402

REL_ORDER = ["identical", "reverse_complement", "rotation", "rotation_revcomp"]


def best_relation(me, others, index):
    """Strongest relation (identical > reverse complement > rotation ...) of `me` to any of `others`."""
    best, best_acc = None, ""
    for o in others:
        rel = curlib.relation_from_keys(index[me], index[o])
        if rel == "different":
            continue
        if best is None or REL_ORDER.index(rel) < REL_ORDER.index(best):
            best, best_acc = rel, o
    return best or "", best_acc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True)
    ap.add_argument("--dup-groups", required=True)
    ap.add_argument("--accession-status", default="", help="accession_status.tsv from step 04")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)

    index = dict((r["accession"], r) for r in curlib.load_index(os.path.join(args.store, "index.tsv")))
    groups = collections.defaultdict(list)
    grp_of = {}
    for r in curlib.iter_tsv(args.dup_groups):
        groups[r["dup_group"]].append(r["accession"])
        grp_of[r["accession"]] = r["dup_group"]
    status = {}
    all_plsdb, all_ncbi = set(), set()
    if args.accession_status and os.path.exists(args.accession_status):
        for r in curlib.iter_tsv(args.accession_status):
            status[r["accession"]] = r
            if truthy(r["in_plsdb"]):
                all_plsdb.add(r["accession"])
            if truthy(r["in_ncbi"]):
                all_ncbi.add(r["accession"])
    P = set(a for a, r in index.items() if r["in_plsdb"])
    N = set(a for a, r in index.items() if r["in_ncbi"])
    missing_p = sorted(all_plsdb - P)
    missing_n = sorted(all_ncbi - N)

    def accession_answer(a, other_set_label):
        """(yes/no, kind, partner) from the accession-level reconciliation."""
        in_other = index[a]["in_ncbi"] if other_set_label == "ncbi" else index[a]["in_plsdb"]
        if in_other:
            return "yes", "same_accession_version", a
        st = status.get(a)
        if not st:
            return "no", "", ""
        if st["twin"] and other_set_label in st["twin_sets"].split("+"):
            kind = "refseq_insdc_twin" if st["twin_same_version"] in ("yes", "unknown") \
                else "refseq_insdc_twin_other_version"
            return "yes", kind, st["twin"]
        for o in [x for x in st["other_versions"].split(";") if x]:
            so = status.get(o)
            if so and truthy(so["in_ncbi" if other_set_label == "ncbi" else "in_plsdb"]):
                return "yes", "other_version", o
        return "no", "", ""

    def table_for(accs, other_label, other_set):
        rows = []
        for a in sorted(accs):
            members = groups[grp_of[a]]
            others = [m for m in members if m != a and m in other_set]
            rel, partner = best_relation(a, others, index)
            acc_yes, acc_kind, acc_partner = accession_answer(a, other_label)
            seq_yes = "yes" if rel else "no"
            # does the accession-level partner have the same sequence?
            partner_same = ""
            if acc_partner and acc_partner in index and acc_partner != a:
                partner_same = "yes" if grp_of.get(acc_partner) == grp_of[a] else "no"
            elif acc_partner and acc_partner not in index:
                partner_same = "partner_sequence_missing"
            if acc_yes == "yes" and seq_yes == "yes":
                category = "accession+sequence"
            elif acc_yes == "yes":
                category = "accession_only"
            elif seq_yes == "yes":
                category = "sequence_only"
            else:
                category = "not_contained"
            same_set_dups = [m for m in members if m != a and m not in other_set]
            rows.append({"accession": a, "length": index[a]["length"], "category": category,
                         "by_accession": acc_yes, "accession_relation": acc_kind,
                         "accession_partner": acc_partner, "partner_has_same_sequence": partner_same,
                         "by_sequence": seq_yes, "sequence_relation": rel, "sequence_partner": partner,
                         "n_sequence_partners": len(others), "dup_group": grp_of[a],
                         "n_duplicates_in_own_set": len(same_set_dups)})
        return rows

    cols = ["accession", "length", "category", "by_accession", "accession_relation", "accession_partner",
            "partner_has_same_sequence", "by_sequence", "sequence_relation", "sequence_partner",
            "n_sequence_partners", "dup_group", "n_duplicates_in_own_set"]
    prow = table_for(P, "ncbi", N)
    nrow = table_for(N, "plsdb", P)
    curlib.write_tsv(os.path.join(args.out_dir, "plsdb_in_ncbi.tsv"), prow, cols)
    curlib.write_tsv(os.path.join(args.out_dir, "ncbi_vs_plsdb.tsv"), nrow, cols)

    def summarise(rows):
        c = collections.Counter(r["category"] for r in rows)
        rel = collections.Counter(r["sequence_relation"] for r in rows if r["sequence_relation"])
        kinds = collections.Counter(r["accession_relation"] for r in rows if r["accession_relation"])
        partner = collections.Counter(r["partner_has_same_sequence"] for r in rows
                                      if r["partner_has_same_sequence"])
        return c, rel, kinds, partner

    pc, prel, pkinds, ppartner = summarise(prow)
    ncnt, nrel, nkinds, npartner = summarise(nrow)
    n_dup_within_ncbi = sum(1 for r in nrow if r["category"] in ("not_contained",)
                            and r["n_duplicates_in_own_set"] > 0)

    def pct(n, d):
        return "%.1f%%" % (100.0 * n / d) if d else "n/a"

    L = ["# Containment report: PLSDB vs the NCBI set", ""]
    L.append("Sequences available: %s PLSDB records, %s NCBI-set records (%s in both by accession.version)."
             % (fmt_int(len(P)), fmt_int(len(N)), fmt_int(len(P & N))))
    if missing_p or missing_n:
        L.append("")
        L.append("**No sequence in the store** for %s PLSDB and %s NCBI-set accessions listed in step 04 "
                 "(download failures or records dead at NCBI); they are not part of the tables below."
                 % (fmt_int(len(missing_p)), fmt_int(len(missing_n))))
    L.append("")
    L.append("## Is PLSDB contained in the NCBI set?")
    L.append("")
    tot = len(prow)
    L.append(md_table(["PLSDB record is present in the NCBI set ...", "records", "share"], [
        ["by accession (twin / version) **and** by sequence", fmt_int(pc["accession+sequence"]), pct(pc["accession+sequence"], tot)],
        ["by accession only (a twin exists, but no NCBI-set record has this sequence)", fmt_int(pc["accession_only"]), pct(pc["accession_only"], tot)],
        ["by sequence only (same molecule under an unrelated accession)", fmt_int(pc["sequence_only"]), pct(pc["sequence_only"], tot)],
        ["**not contained** (neither accession nor sequence)", fmt_int(pc["not_contained"]), pct(pc["not_contained"], tot)],
        ["total", fmt_int(tot), ""],
    ]))
    L.append("")
    L.append("By sequence, %s of %s PLSDB records (%s) have at least one exact counterpart in the NCBI set: %s."
             % (fmt_int(sum(prel.values())), fmt_int(tot), pct(sum(prel.values()), tot),
                ", ".join("%s %s" % (fmt_int(prel[k]), k) for k in REL_ORDER if prel[k]) or "none"))
    L.append("")
    L.append("Accession-level relation of the PLSDB records that have one: %s."
             % (", ".join("%s %s" % (fmt_int(v), k) for k, v in sorted(pkinds.items())) or "none"))
    L.append("Does the accession-level partner carry the same sequence? %s."
             % (", ".join("%s: %s" % (k, fmt_int(v)) for k, v in sorted(ppartner.items())) or "n/a"))
    L.append("")
    ex = [r for r in prow if r["category"] == "accession_only"][:8]
    if ex:
        L.append("Examples - twin present but sequence differs:")
        L.append("")
        L.append(md_table(["PLSDB record", "length", "accession partner", "relation"],
                          [[r["accession"], r["length"], r["accession_partner"], r["accession_relation"]] for r in ex]))
        L.append("")
    ex = [r for r in prow if r["category"] == "sequence_only"][:8]
    if ex:
        L.append("Examples - same sequence under an unrelated accession:")
        L.append("")
        L.append(md_table(["PLSDB record", "length", "NCBI-set record", "relation"],
                          [[r["accession"], r["length"], r["sequence_partner"], r["sequence_relation"]] for r in ex]))
        L.append("")
    L.append("## The NCBI set seen from PLSDB")
    L.append("")
    tot = len(nrow)
    L.append(md_table(["NCBI-set record ...", "records", "share"], [
        ["duplicates a PLSDB record by accession and by sequence", fmt_int(ncnt["accession+sequence"]), pct(ncnt["accession+sequence"], tot)],
        ["is the twin/version of a PLSDB record but with a different sequence", fmt_int(ncnt["accession_only"]), pct(ncnt["accession_only"], tot)],
        ["duplicates a PLSDB record by sequence only", fmt_int(ncnt["sequence_only"]), pct(ncnt["sequence_only"], tot)],
        ["has no counterpart in PLSDB", fmt_int(ncnt["not_contained"]), pct(ncnt["not_contained"], tot)],
        ["... of which duplicated inside the NCBI set itself", fmt_int(n_dup_within_ncbi), pct(n_dup_within_ncbi, tot)],
        ["total", fmt_int(tot), ""],
    ]))
    L.append("")
    L.append("Sequence relations of NCBI-set records to PLSDB: %s."
             % (", ".join("%s %s" % (fmt_int(nrel[k]), k) for k in REL_ORDER if nrel[k]) or "none"))
    L.append("")
    curlib.atomic_write_text(os.path.join(args.out_dir, "containment_report.md"), "\n".join(L) + "\n")
    stats = {"plsdb_records": len(prow), "ncbi_records": len(nrow),
             "plsdb_categories": dict(pc), "plsdb_sequence_relations": dict(prel),
             "plsdb_accession_relations": dict(pkinds),
             "plsdb_partner_same_sequence": dict(ppartner),
             "ncbi_categories": dict(ncnt), "ncbi_sequence_relations": dict(nrel),
             "ncbi_not_in_plsdb_but_duplicated_within_ncbi": n_dup_within_ncbi,
             "plsdb_without_sequence": len(missing_p), "ncbi_without_sequence": len(missing_n)}
    curlib.atomic_write_text(os.path.join(args.out_dir, "containment_stats.json"), json.dumps(stats, indent=1) + "\n")
    log("PLSDB in NCBI set: %s" % dict(pc))
    log("NCBI set vs PLSDB: %s" % dict(ncnt))


if __name__ == "__main__":
    main()
