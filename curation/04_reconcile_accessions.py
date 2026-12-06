#!/usr/bin/env python3
"""
Step 04 - accession-level reconciliation of the PLSDB set and the NCBI set.

Detects, without looking at any sequence:

  * the same accession.version in both sets;
  * the same accession with different versions (inside a set or across sets);
  * RefSeq/INSDC twins.  Three independent sources of evidence are combined:
      prefix                  NZ_CP157109.1 <-> CP157109.1 (accession arithmetic)
      ncbi_refseq_comment     GenBank COMMENT "REFSEQ INFORMATION: The reference
                              sequence is identical to X" (step 02)
      ncbi_assemblyacc        esummary field 'assemblyacc' of the RefSeq record
      plsdb_duplicated_entry  PLSDB nuccore.csv column NUCCORE_DuplicatedEntry
    The last three are what resolves NC_ records, whose accession does not
    contain the INSDC accession;
  * records NCBI reports as replaced / suppressed, and whether the replacing
    version is present in either set.

Outputs (in --out-dir):
    accession_pairs.tsv         one row per related pair
    accession_status.tsv        one row per accession
    accession_reconciliation.md counts and examples

Usage:
    python3 04_reconcile_accessions.py --plsdb-accessions P.txt --ncbi-accessions N.txt \
        [--metadata WORK/02_metadata/metadata.tsv] [--plsdb-nuccore-csv WORK/01_plsdb/nuccore.csv] \
        --out-dir WORK/04_reconcile
"""

import argparse
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import fmt_int, log, md_table  # noqa: E402

PAIR_COLUMNS = ["relation", "acc_a", "set_a", "acc_b", "set_b", "same_version", "evidence",
                "len_a", "len_b", "same_length"]
STATUS_COLUMNS = ["accession", "in_plsdb", "in_ncbi", "source_db", "twin", "twin_sets",
                  "twin_same_version", "twin_evidence", "other_versions", "ncbi_status",
                  "replacedby", "replacedby_sets"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plsdb-accessions", required=True)
    ap.add_argument("--ncbi-accessions", required=True)
    ap.add_argument("--metadata", default="")
    ap.add_argument("--plsdb-nuccore-csv", default="")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)

    P = curlib.read_accession_list(args.plsdb_accessions)
    N = curlib.read_accession_list(args.ncbi_accessions)
    meta = curlib.load_metadata(args.metadata, ["slen", "assemblyacc", "gb_refseq_source",
                                                "gb_refseq_relation", "status", "replacedby", "sourcedb"])
    declared = collections.defaultdict(list)
    for a, m in meta.items():
        if not curlib.is_refseq(a):
            continue
        if m.get("gb_refseq_source"):
            declared[a].append((m["gb_refseq_source"], "ncbi_refseq_comment"))
        if m.get("assemblyacc"):
            declared[a].append((m["assemblyacc"], "ncbi_assemblyacc"))
    n_plsdb_decl = 0
    if args.plsdb_nuccore_csv and os.path.exists(args.plsdb_nuccore_csv):
        with open(args.plsdb_nuccore_csv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r.get("NUCCORE_DuplicatedEntry"):
                    declared[r["NUCCORE_ACC"]].append((r["NUCCORE_DuplicatedEntry"].strip(),
                                                       "plsdb_duplicated_entry"))
                    n_plsdb_decl += 1
    log("PLSDB set %d, NCBI set %d; declared RefSeq sources: %d from NCBI metadata, %d from PLSDB"
        % (len(P), len(N), sum(1 for a in declared if any(e.startswith("ncbi") for _, e in declared[a])),
           n_plsdb_decl))

    rec = curlib.reconcile_accessions(P, N, declared)
    pairs, info = rec["pairs"], rec["per_accession"]
    Ps, Ns = rec["plsdb"], rec["ncbi"]

    def slen(a):
        v = meta.get(a, {}).get("slen", "")
        return int(v) if str(v).isdigit() else ""

    for p in pairs:
        p["len_a"], p["len_b"] = slen(p["acc_a"]), slen(p["acc_b"])
        p["same_length"] = "" if p["len_a"] == "" or p["len_b"] == "" else \
            ("yes" if p["len_a"] == p["len_b"] else "no")

    def sets_of(a):
        s = []
        if a in Ps:
            s.append("plsdb")
        if a in Ns:
            s.append("ncbi")
        return "+".join(s)

    # NCBI-declared replacements
    n_status = collections.Counter()
    for a in sorted(Ps | Ns):
        m = meta.get(a, {})
        st = m.get("status", "")
        info[a]["ncbi_status"] = st
        info[a]["replacedby"] = m.get("replacedby", "")
        info[a]["replacedby_sets"] = sets_of(m["replacedby"]) if m.get("replacedby") else ""
        if st:
            n_status[(st, "plsdb" if a in Ps else "ncbi")] += 1
        if m.get("replacedby"):
            pairs.append({"relation": "replaced_by", "acc_a": a, "set_a": sets_of(a),
                          "acc_b": m["replacedby"], "set_b": sets_of(m["replacedby"]) or "absent",
                          "same_version": "no", "evidence": "ncbi_status",
                          "len_a": slen(a), "len_b": slen(m["replacedby"]), "same_length": ""})

    curlib.write_tsv(os.path.join(args.out_dir, "accession_pairs.tsv"), pairs, PAIR_COLUMNS)
    rows = []
    for a in sorted(Ps | Ns):
        d = dict(info[a])
        d["in_plsdb"] = int(a in Ps)
        d["in_ncbi"] = int(a in Ns)
        rows.append(d)
    curlib.write_tsv(os.path.join(args.out_dir, "accession_status.tsv"), rows, STATUS_COLUMNS)

    # ---- report ---------------------------------------------------------------
    tw = [p for p in pairs if p["relation"] == "refseq_insdc_twin"]
    vd = [p for p in pairs if p["relation"] == "version_difference"]
    rp = [p for p in pairs if p["relation"] == "replaced_by"]

    def cat(p):
        a_pl, b_pl = p["acc_a"] in Ps, p["acc_b"] in Ps
        a_nc, b_nc = p["acc_a"] in Ns, p["acc_b"] in Ns
        if a_pl and b_pl:
            return "both in PLSDB set"
        if a_nc and b_nc and not a_pl and not b_pl:
            return "both in NCBI set"
        if a_pl:
            return "PLSDB RefSeq <-> NCBI-set INSDC"
        return "PLSDB INSDC <-> NCBI-set RefSeq"

    L = ["# Accession-level reconciliation", ""]
    L.append("PLSDB set: %s accessions; NCBI set: %s accessions; in both (identical accession.version): %s."
             % (fmt_int(len(Ps)), fmt_int(len(Ns)), fmt_int(len(Ps & Ns))))
    L.append("")
    L.append("## RefSeq/INSDC twins")
    L.append("")
    by = collections.defaultdict(list)
    for p in tw:
        by[cat(p)].append(p)
    trows = []
    for k in ("PLSDB RefSeq <-> NCBI-set INSDC", "PLSDB INSDC <-> NCBI-set RefSeq",
              "both in NCBI set", "both in PLSDB set"):
        ps = by[k]
        ev = collections.Counter(p["evidence"] for p in ps)
        trows.append([k, fmt_int(len(ps)),
                      fmt_int(sum(1 for p in ps if p["same_version"] == "yes")),
                      fmt_int(sum(1 for p in ps if p["same_version"] == "no")),
                      fmt_int(sum(1 for p in ps if p["same_version"] == "unknown")),
                      fmt_int(sum(1 for p in ps if p["same_length"] == "no")),
                      "; ".join("%s: %d" % kv for kv in sorted(ev.items()))])
    L.append(md_table(["pair type", "pairs", "declared version present", "other version present",
                       "source version not stated", "lengths differ (NCBI)", "evidence"], trows))
    L.append("")
    nc_pairs = [p for p in tw if p["acc_a"].startswith("NC_")]
    L.append("`NC_` records matched to their INSDC source: %s pairs." % fmt_int(len(nc_pairs)))
    L.append("")
    ex, ex_seen = [], set()
    for p in sorted(tw, key=lambda p: (p["same_version"] == "yes", p["acc_a"]))[:5] + \
            sorted(nc_pairs, key=lambda p: (p["same_version"] != "yes", p["acc_a"]))[:5]:
        if (p["acc_a"], p["acc_b"]) not in ex_seen:
            ex_seen.add((p["acc_a"], p["acc_b"]))
            ex.append(p)
    if ex:
        L.append(md_table(["RefSeq", "set", "INSDC", "set", "same version", "evidence", "len A", "len B"],
                          [[p["acc_a"], p["set_a"], p["acc_b"], p["set_b"], p["same_version"],
                            p["evidence"], p["len_a"], p["len_b"]] for p in ex]))
        L.append("")
    L.append("## Same accession, different version")
    L.append("")
    vby = collections.Counter()
    for p in vd:
        vby[("%s / %s" % (p["set_a"], p["set_b"]))] += 1
    L.append(md_table(["sets of the two versions", "pairs"], [[k, v] for k, v in sorted(vby.items())] or [["-", 0]]))
    L.append("")
    if vd:
        L.append(md_table(["lower version", "set", "higher version", "set", "len A", "len B"],
                          [[p["acc_a"], p["set_a"], p["acc_b"], p["set_b"], p["len_a"], p["len_b"]]
                           for p in sorted(vd, key=lambda p: p["acc_a"])[:8]]))
        L.append("")
    L.append("## Record status at NCBI (step 02)")
    L.append("")
    if n_status:
        L.append(md_table(["status", "set", "records"],
                          [[k[0], k[1], fmt_int(v)] for k, v in sorted(n_status.items())]))
        L.append("")
        def twin_present(acc):
            t = curlib.insdc_twin_by_prefix(acc) if curlib.is_refseq(acc) else "NZ_" + acc
            return bool(t) and (t in Ps or t in Ns)
        n_direct = sum(1 for p in rp if p["set_b"] != "absent")
        n_twin = sum(1 for p in rp if p["set_b"] == "absent" and twin_present(p["acc_b"]))
        L.append("Replaced records: %s; the replacing record is present in one of the sets for %s of them, "
                 "and only its RefSeq/INSDC twin for another %s (step 09, filter `superseded_version_present`, "
                 "removes the replaced record in both cases)."
                 % (fmt_int(len(rp)), fmt_int(n_direct), fmt_int(n_twin)))
    else:
        L.append("No NCBI metadata supplied.")
    L.append("")
    # headline: NCBI-set records redundant at accession level
    red = set()
    for p in tw + vd:
        for x, y in ((p["acc_a"], p["acc_b"]), (p["acc_b"], p["acc_a"])):
            if x in Ns and x not in Ps and y in Ps:
                red.add(x)
    within = set()
    for p in by["both in NCBI set"]:
        insdc = p["acc_b"] if curlib.is_refseq(p["acc_a"]) else p["acc_a"]
        if insdc not in red:
            within.add(insdc)
    L.append("## Headline")
    L.append("")
    L.append(md_table(["quantity", "count"], [
        ["NCBI-set records that are the twin / another version of a PLSDB record", fmt_int(len(red))],
        ["NCBI-set INSDC records whose RefSeq twin is also in the NCBI set", fmt_int(len(within))],
        ["NCBI-set records with no accession-level relative", fmt_int(len(Ns - Ps - red - within))],
    ]))
    L.append("")
    L.append("Accession relationships are *claims* of identity. Steps 05-07 test them on the sequences.")
    curlib.atomic_write_text(os.path.join(args.out_dir, "accession_reconciliation.md"), "\n".join(L) + "\n")
    log("twin pairs %d, version pairs %d, replaced %d; report written to %s"
        % (len(tw), len(vd), len(rp), args.out_dir))


if __name__ == "__main__":
    main()
