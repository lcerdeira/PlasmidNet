#!/usr/bin/env python3
"""
Step 10 - write the curated, non-redundant collection.

Decision per record:

  1. Quality filters (step 09): a record with qc_pass = no is removed
     (reason_category = removed_qc, reason = the filter ids).
  2. Duplicate groups (step 06): among the members of a group that passed the
     filters, the best-ranked one is kept as representative, the others are
     removed (reason_category = removed_duplicate, reason = relation to the
     representative).  Ranking = --priority, default
     "plsdb,refseq,version,accession":
         a record that is in PLSDB  >  a record only in the NCBI set
         RefSeq                     >  INSDC
         higher accession version   >  lower
         alphabetical accession (tie-break, makes the result deterministic)
  3. Accessions that were requested but for which no sequence could be
     obtained are listed with reason_category = no_sequence.

Outputs (in --out-dir):
    curated_plasmids.fasta[.gz]  sequences of the kept records ('>accession title')
    curated_records.tsv          one row per accession (kept and removed)
    curation_summary.md          counts

Usage:
    python3 10_finalize.py --store WORK/05_store --dup-groups WORK/06_dedup/dup_groups.tsv \
        --qc WORK/09_qc/qc.tsv --platform WORK/08_platform/platform.tsv \
        --metadata WORK/02_metadata/metadata.tsv \
        --accession-status WORK/04_reconcile/accession_status.tsv --out-dir WORK/10_final
"""

import argparse
import collections
import gzip
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import fmt_int, log, md_table, truthy  # noqa: E402

RECORD_COLUMNS = [
    "accession", "source_set", "source_db", "status", "reason_category", "reason",
    "dup_group", "dup_group_size", "representative", "relation_to_representative",
    "length", "gc_content", "topology", "platform_category", "platform_families",
    "seq_tech_raw", "assembly_method_raw", "genome_coverage_raw", "accession_twin",
    "ncbi_status", "qc_flags", "qc_not_enforced", "title",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True)
    ap.add_argument("--dup-groups", required=True)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--platform", default="")
    ap.add_argument("--metadata", default="")
    ap.add_argument("--accession-status", default="")
    ap.add_argument("--containment-stats", default="", help="containment_stats.json from step 07 (for the summary)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--priority", default=curlib.DEFAULT_PRIORITY)
    ap.add_argument("--line-width", type=int, default=80, help="FASTA line width (0 = one line per sequence)")
    ap.add_argument("--gzip", action="store_true", help="write curated_plasmids.fasta.gz")
    ap.add_argument("--no-fasta", action="store_true", help="write only the TSV and the summary")
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)
    t0 = time.time()

    store = curlib.SequenceStore(args.store)
    index = store.index
    qc = dict((r["accession"], r) for r in curlib.iter_tsv(args.qc))
    dup = dict((r["accession"], r) for r in curlib.iter_tsv(args.dup_groups))
    plat = dict((r["accession"], r) for r in curlib.iter_tsv(args.platform)) \
        if args.platform and os.path.exists(args.platform) else {}
    meta = curlib.load_metadata(args.metadata, ["title", "topology", "status", "createdate", "seq_tech_raw"])
    status = dict((r["accession"], r) for r in curlib.iter_tsv(args.accession_status)) \
        if args.accession_status and os.path.exists(args.accession_status) else {}

    missing = [a for a in store.order if a not in qc or a not in dup]
    if missing:
        raise SystemExit("ERROR: %d records of the store are missing from qc.tsv / dup_groups.tsv "
                         "(e.g. %s) - re-run steps 06 and 09 on this store" % (len(missing), missing[0]))

    def rec_for_rank(a):
        m = meta.get(a, {})
        return {"accession": a, "in_plsdb": truthy(index[a]["in_plsdb"]),
                "topology": m.get("topology", ""), "createdate": m.get("createdate", ""),
                "has_platform": bool(m.get("seq_tech_raw"))}

    groups = collections.defaultdict(list)
    for a in store.order:
        groups[dup[a]["dup_group"]].append(a)

    decision = {}      # acc -> (status, category, reason, representative, relation)
    for gid, members in groups.items():
        passing = [a for a in members if qc[a]["qc_pass"] == "yes"]
        rep = min(passing, key=lambda a: curlib.rank_key(rec_for_rank(a), args.priority)) if passing else ""
        for a in members:
            if qc[a]["qc_pass"] != "yes":
                decision[a] = ("removed", "removed_qc", qc[a]["removal_reasons"], rep,
                               curlib.relation_from_keys(index[a], index[rep]) if rep else "")
            elif a == rep:
                decision[a] = ("kept", "kept_representative" if len(passing) > 1 else "kept_unique", "", a, "self")
            else:
                rel = curlib.relation_from_keys(index[a], index[rep])
                decision[a] = ("removed", "removed_duplicate", "%s to %s" % (rel, rep), rep, rel)

    rows = []
    for a in store.order:
        r = index[a]
        st, cat, reason, rep, rel = decision[a]
        acgt = sum(int(r[k]) for k in ("n_A", "n_C", "n_G", "n_T"))
        p = plat.get(a, {})
        m = meta.get(a, {})
        s = status.get(a, {})
        rows.append({
            "accession": a, "source_set": r["source_label"], "source_db": "RefSeq" if curlib.is_refseq(a) else "INSDC",
            "status": st, "reason_category": cat, "reason": reason,
            "dup_group": dup[a]["dup_group"], "dup_group_size": len(groups[dup[a]["dup_group"]]),
            "representative": rep, "relation_to_representative": rel,
            "length": r["length"],
            "gc_content": ("%.4f" % ((int(r["n_G"]) + int(r["n_C"])) / float(acgt))) if acgt else "",
            "topology": m.get("topology", ""),
            "platform_category": p.get("platform_category", "unknown"),
            "platform_families": p.get("platform_families", ""),
            "seq_tech_raw": p.get("seq_tech_raw", ""),
            "assembly_method_raw": p.get("assembly_method_raw", ""),
            "genome_coverage_raw": p.get("genome_coverage_raw", ""),
            "accession_twin": s.get("twin", ""), "ncbi_status": m.get("status", ""),
            "qc_flags": qc[a]["flags"], "qc_not_enforced": qc[a]["not_enforced"],
            "title": m.get("title") or r["fasta_title"],
        })
    # requested accessions without a sequence
    n_noseq = 0
    for a in sorted(status):
        if a in index:
            continue
        s = status[a]
        n_noseq += 1
        p = plat.get(a, {})
        m = meta.get(a, {})
        rows.append({"accession": a, "source_set": curlib.set_label(truthy(s["in_plsdb"]), truthy(s["in_ncbi"])),
                     "source_db": "RefSeq" if curlib.is_refseq(a) else "INSDC", "status": "removed",
                     "reason_category": "no_sequence", "reason": "no sequence obtained (see download manifest)",
                     "platform_category": p.get("platform_category", "unknown"),
                     "platform_families": p.get("platform_families", ""), "seq_tech_raw": p.get("seq_tech_raw", ""),
                     "accession_twin": s.get("twin", ""), "ncbi_status": m.get("status", ""),
                     "topology": m.get("topology", ""), "title": m.get("title", "")})
    curlib.write_tsv(os.path.join(args.out_dir, "curated_records.tsv"), rows, RECORD_COLUMNS)

    kept = [r for r in rows if r["status"] == "kept"]
    kept_bp = sum(int(r["length"]) for r in kept)
    fasta_name = ""
    if not args.no_fasta:
        fasta_name = "curated_plasmids.fasta" + (".gz" if args.gzip else "")
        path = os.path.join(args.out_dir, fasta_name)
        tmp = path + ".part"
        titles = dict((r["accession"], r["title"]) for r in kept)
        with open(tmp, "wb") as raw:
            fh = gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=4, mtime=0) if args.gzip else raw
            for a in store.order:               # store order = sequential reads
                if decision[a][0] != "kept":
                    continue
                fh.write((">%s %s\n" % (a, titles.get(a, ""))).encode("utf-8"))
                fh.write(curlib.wrap_sequence(store.get(a), args.line_width))
            if fh is not raw:
                fh.close()
            raw.flush()
            os.fsync(raw.fileno())
        os.replace(tmp, path)
    store.close()

    # ---- summary ---------------------------------------------------------------
    def count(pred):
        return sum(1 for r in rows if pred(r))

    n = len(rows)
    by_set = collections.Counter(r["source_set"] for r in rows)
    kept_by_set = collections.Counter(r["source_set"] for r in kept)
    cats = collections.Counter(r["reason_category"] for r in rows)
    cats_by_set = collections.Counter((r["reason_category"], r["source_set"]) for r in rows)
    rel = collections.Counter(r["relation_to_representative"] for r in rows if r["reason_category"] == "removed_duplicate")
    qc_reasons = collections.Counter()
    qc_reasons_set = collections.Counter()
    for r in rows:
        if r["reason_category"] == "removed_qc":
            for f in r["reason"].split(";"):
                qc_reasons[f] += 1
                qc_reasons_set[(f, r["source_set"])] += 1
    plat_kept = collections.Counter(r["platform_category"] for r in kept)
    plat_all = collections.Counter(r["platform_category"] for r in rows)
    multi = [g for g, m in groups.items() if len(m) > 1]
    sets = sorted(by_set)

    L = ["# Curation summary", ""]
    L.append("Generated %s by `curation/10_finalize.py` (pipeline %s). Representative rule: `%s`."
             % (time.strftime("%Y-%m-%d %H:%M"), curlib.PIPELINE_VERSION, args.priority))
    L.append("")
    L.append("## Result")
    L.append("")
    L.append(md_table(["", "records"] + sets, [
        ["input records"] + [fmt_int(n)] + [fmt_int(by_set[s]) for s in sets],
        ["**kept (curated, non-redundant)**"] + ["**%s**" % fmt_int(len(kept))] + [fmt_int(kept_by_set[s]) for s in sets],
        ["removed: duplicate sequence"] + [fmt_int(cats["removed_duplicate"])] + [fmt_int(cats_by_set[("removed_duplicate", s)]) for s in sets],
        ["removed: quality filter"] + [fmt_int(cats["removed_qc"])] + [fmt_int(cats_by_set[("removed_qc", s)]) for s in sets],
        ["removed: no sequence obtained"] + [fmt_int(cats["no_sequence"])] + [fmt_int(cats_by_set[("no_sequence", s)]) for s in sets],
    ]))
    L.append("")
    L.append("Kept sequence: %s bp in %s records%s."
             % (fmt_int(kept_bp), fmt_int(len(kept)), (" -> `%s`" % fasta_name) if fasta_name else ""))
    L.append("")
    L.append("## Duplicates")
    L.append("")
    L.append("%s duplicate groups contain %s records; %s records were removed as duplicates of a kept record."
             % (fmt_int(len(multi)), fmt_int(sum(len(groups[g]) for g in multi)), fmt_int(cats["removed_duplicate"])))
    L.append("")
    L.append(md_table(["relation of the removed record to its representative", "records"],
                      [[k, fmt_int(rel[k])] for k in ("identical", "reverse_complement", "rotation", "rotation_revcomp") if rel[k]]
                      or [["-", 0]]))
    L.append("")
    reps = collections.Counter()
    for r in rows:
        if r["reason_category"] == "kept_representative":
            reps[(r["source_set"], r["source_db"])] += 1
    if reps:
        L.append("Representatives of duplicate groups by origin: %s."
                 % ", ".join("%s %s/%s" % (fmt_int(v), k[0], k[1]) for k, v in sorted(reps.items())))
        L.append("")
    L.append("## Quality filters (records removed; a record can fail several)")
    L.append("")
    L.append(md_table(["filter"] + ["all"] + sets,
                      [[f, fmt_int(c)] + [fmt_int(qc_reasons_set[(f, s)]) for s in sets]
                       for f, c in qc_reasons.most_common()] or [["-", 0] + [0] * len(sets)]))
    L.append("")
    not_enf = collections.Counter()
    for r in rows:
        for f in [x for x in (r.get("qc_not_enforced") or "").split(";") if x]:
            not_enf[f] += 1
    if not_enf:
        L.append("Triggered but not enforced (PLSDB records under `--enforce-on ncbi`, disabled filters, or "
                 "dependent rules whose reference record was itself removed): %s."
                 % ", ".join("%s %s" % (fmt_int(v), k) for k, v in not_enf.most_common()))
        L.append("")
    L.append("## Sequencing platform")
    L.append("")
    L.append(md_table(["platform category", "kept records", "share of kept", "all input records"],
                      [[c, fmt_int(plat_kept[c]), "%.1f%%" % (100.0 * plat_kept[c] / max(1, len(kept))),
                        fmt_int(plat_all[c])] for c in curlib.PLATFORM_CATEGORIES]))
    L.append("")
    if args.containment_stats and os.path.exists(args.containment_stats):
        with open(args.containment_stats) as fh:
            cs = json.load(fh)
        pc = cs.get("plsdb_categories", {})
        L.append("## PLSDB contained in the NCBI set? (step 07)")
        L.append("")
        L.append(md_table(["PLSDB records", "count"], [
            ["present in the NCBI set by accession and sequence", fmt_int(pc.get("accession+sequence", 0))],
            ["twin/version present but sequence differs", fmt_int(pc.get("accession_only", 0))],
            ["present by sequence only", fmt_int(pc.get("sequence_only", 0))],
            ["not contained", fmt_int(pc.get("not_contained", 0))],
        ]))
        L.append("")
    L.append("## Files")
    L.append("")
    if fasta_name:
        L.append("* `%s` - %s sequences" % (fasta_name, fmt_int(len(kept))))
    L.append("* `curated_records.tsv` - %s rows (every input accession, kept or removed, with the reason)" % fmt_int(n))
    L.append("")
    curlib.atomic_write_text(os.path.join(args.out_dir, "curation_summary.md"), "\n".join(L) + "\n")
    log("final: %d input, %d kept (%.3f Gbp), %d duplicates removed, %d removed by filters, %d without sequence; %.0fs"
        % (n, len(kept), kept_bp / 1e9, cats["removed_duplicate"], cats["removed_qc"], n_noseq, time.time() - t0))


if __name__ == "__main__":
    main()
