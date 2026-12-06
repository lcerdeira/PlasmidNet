#!/usr/bin/env python3
"""
Step 09 - quality filters derived from the pATLAS and PLSDB papers.

Every filter can be switched on/off individually (--disable / --enable) and
every removal is recorded with the filter id and a human-readable detail.
See README.md ("Quality filters") for the citation behind each rule and for
what could NOT be verified or implemented.

Filter ids (default state):

  title_orlek_exclusion            on   Orlek et al. 2017 exclusion regex (used by PLSDB)
  title_plsdb_query_terms          on   PLSDB 2025 Entrez "NOT ...[TITL]" terms
  title_patlas_origin_cds          on   pATLAS: exactly one 'origin' or one 'cds' in the header
  title_patlas_no_plasmid_keyword  on   pATLAS: header must contain 'plasmid'
  completeness_tag                 on   NCBI completeness tag present and not 'complete'
  no_completeness_evidence         on   tag empty AND title lacks 'complete sequence|genome|plasmid'
  genome_tag_not_plasmid           on   NCBI genome/location tag is not 'plasmid'
  biomol_not_genomic               on   NCBI biomol is not 'genomic'
  taxonomy_domain                  on   lineage not in --allowed-domains (Bacteria,Archaea)
  length_range                     on   length < --min-length (1000) or > --max-length (4000000)
  same_sample_subsequence          on   exact sub-sequence of a longer plasmid of the same
                                        BioSample / description (from step 06)            (*)
  plsdb_suppressed                 on   PLSDB's own STATUS=suppressed (always applied to PLSDB records)
  ncbi_status_not_live             on   NCBI status suppressed / withdrawn / dead        [PlasmidNet addition]
  superseded_version_present       on   NCBI status 'replaced' and the replacing record
                                        (or its RefSeq/INSDC twin) is in the collection   [PlasmidNet addition]
                                        (*) (always applied, also to PLSDB records)
  length_differs_from_ncbi         on   stored sequence length != length reported by NCBI (integrity, always applied)
  non_iupac_characters             on   sequence contains non-IUPAC characters           (integrity, always applied)
  external_blacklist               on   accession listed in --blacklist (always applied)
  no_metadata                      on   no NCBI metadata for the accession (not found, or step 02 failed
                                        for it: re-run step 02 with --retry-failed)       [PlasmidNet addition]
  ambiguous_bases                  off  fraction of non-ACGT bases > --max-ambiguous-fraction [PlasmidNet addition]

Scope: by default the filters are ENFORCED only on records that are not part
of PLSDB (--enforce-on ncbi): PLSDB records already went through the PLSDB
pipeline, including steps that cannot be reproduced here (rMLST chromosome
screen, manual inspection).  For PLSDB records a triggered filter is reported
in column `not_enforced`.  Use --enforce-on all for uniform treatment.
The filters marked "always applied" ignore --enforce-on.

(*) Dependent rules.  These two rules remove a record only because ANOTHER
record represents the same plasmid better, so they are enforced only when that
other record itself survives all filters (otherwise the plasmid would vanish
from the collection); if it does not, the rule is reported in `not_enforced`
as `...(reference_removed)`.  A newer version that happens to be an exact
sub-sequence of an older version of the same accession (the submitter trimmed
the record) is NOT removed by same_sample_subsequence - the version rule
decides that case (flag `subsequence_of_other_version`).

Informational flags (never remove anything): gc_outlier / length_outlier
(IQR rule of PLSDB 2025, which used it to select candidates for manual
inspection), superseded_newer_version_absent, topology_linear,
refseq_derived_from_insdc, title_without_completeness_phrase.

Outputs (in --out-dir): qc.tsv (one row per record), qc_filter_counts.tsv.

Usage:
    python3 09_quality_filters.py --store WORK/05_store --metadata WORK/02_metadata/metadata.tsv \
        --subsequence-hits WORK/06_dedup/subsequence_hits.tsv \
        --plsdb-nuccore-csv WORK/01_plsdb/nuccore.csv --out-dir WORK/09_qc
"""

import argparse
import collections
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

# id -> (default on, scope, short source)
#   scope 'std'   : enforced according to --enforce-on
#   scope 'plsdb' : enforced on PLSDB records
#   scope 'all'   : always enforced
FILTERS = collections.OrderedDict([
    ("title_orlek_exclusion", (True, "std", "Orlek 2017 Suppl. Methods S1; Galata 2019; Molano 2025")),
    ("title_plsdb_query_terms", (True, "std", "Molano 2025 (Entrez query)")),
    ("title_patlas_origin_cds", (True, "std", "Jesus 2019 (pATLAS)")),
    ("title_patlas_no_plasmid_keyword", (True, "std", "Jesus 2019 (pATLAS)")),
    ("completeness_tag", (True, "std", "Galata 2019; Molano 2025")),
    ("no_completeness_evidence", (True, "std", "Orlek 2017 inclusion regex + completeness tag (our combination)")),
    ("genome_tag_not_plasmid", (True, "std", "Galata 2019 ('plasmid' location tag); Molano 2025 (plasmid[FILT])")),
    ("biomol_not_genomic", (True, "std", "Molano 2025 (biomol_genomic[PROP])")),
    ("taxonomy_domain", (True, "std", "Galata 2019 (Bacteria); Molano 2025 (+Archaea)")),
    ("length_range", (True, "std", "Molano 2025 (<1 kb, >4 Mb); Schmartz 2022 (minimum size, value not stated)")),
    ("same_sample_subsequence", (True, "std", "Schmartz 2022")),
    ("plsdb_suppressed", (True, "plsdb", "PLSDB 2024_05_31_v2 nuccore.csv STATUS column")),
    ("ncbi_status_not_live", (True, "std", "PlasmidNet addition")),
    ("superseded_version_present", (True, "all", "PlasmidNet addition")),
    ("length_differs_from_ncbi", (True, "all", "integrity check")),
    ("non_iupac_characters", (True, "all", "integrity check")),
    ("external_blacklist", (True, "all", "user supplied (e.g. rMLST chromosome screen)")),
    ("ambiguous_bases", (False, "std", "PlasmidNet addition")),
    ("no_metadata", (True, "std", "PlasmidNet addition")),
])
DEPENDENT = ("same_sample_subsequence", "superseded_version_present")
QC_COLUMNS = ["accession", "in_plsdb", "in_ncbi", "qc_pass", "removal_reasons", "not_enforced",
              "flags", "details"]


def quartile_fences(values):
    """Tukey fences (Q1 - 1.5 IQR, Q3 + 1.5 IQR) with linear interpolation."""
    v = sorted(values)
    if len(v) < 4:
        return None

    def q(p):
        x = (len(v) - 1) * p
        lo = int(math.floor(x))
        hi = min(lo + 1, len(v) - 1)
        return v[lo] + (v[hi] - v[lo]) * (x - lo)
    q1, q3 = q(0.25), q(0.75)
    iqr = q3 - q1
    return q1 - 1.5 * iqr, q3 + 1.5 * iqr


def family(acc):
    """Accession without version; the NZ_ prefix is ignored (NZ_CP1.1 and CP1.2 are one family)."""
    p = curlib.parse_accession(acc)
    if not p:
        return acc
    return p[1] if p[0] in (None, "", "NZ") else "%s_%s" % (p[0], p[1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True)
    ap.add_argument("--metadata", default="")
    ap.add_argument("--subsequence-hits", default="")
    ap.add_argument("--plsdb-nuccore-csv", default="")
    ap.add_argument("--blacklist", default="", help="TSV: accession <tab> reason (no header needed)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--enforce-on", choices=("ncbi", "all"), default="ncbi")
    ap.add_argument("--disable", default="", help="comma-separated filter ids to switch off")
    ap.add_argument("--enable", default="", help="comma-separated filter ids to switch on")
    ap.add_argument("--min-length", type=int, default=1000)
    ap.add_argument("--max-length", type=int, default=4000000)
    ap.add_argument("--allowed-domains", default="Bacteria,Archaea")
    ap.add_argument("--max-ambiguous-fraction", type=float, default=0.01)
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)

    enabled = dict((k, v[0]) for k, v in FILTERS.items())
    for name, state in ((args.disable, False), (args.enable, True)):
        for f in [x.strip() for x in name.split(",") if x.strip()]:
            if f not in FILTERS:
                raise SystemExit("ERROR: unknown filter id '%s'. Known: %s" % (f, ", ".join(FILTERS)))
            enabled[f] = state
    allowed_domains = set(d.strip().lower() for d in args.allowed_domains.split(",") if d.strip())

    index = curlib.load_index(os.path.join(args.store, "index.tsv"))
    meta = curlib.load_metadata(args.metadata, [
        "meta_status", "title", "slen", "topology", "completeness", "genome", "biomol",
        "status", "replacedby", "gb_domain", "gb_lineage", "gb_refseq_relation"])
    present = set(r["accession"] for r in index)

    subseq = collections.defaultdict(list)
    if args.subsequence_hits and os.path.exists(args.subsequence_hits):
        for r in curlib.iter_tsv(args.subsequence_hits):
            subseq[r["accession"]].append(r)
    plsdb_sup = {}
    if args.plsdb_nuccore_csv and os.path.exists(args.plsdb_nuccore_csv):
        with open(args.plsdb_nuccore_csv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if (r.get("STATUS") or "").strip():
                    plsdb_sup[r["NUCCORE_ACC"]] = "%s: %s" % (r["STATUS"], r.get("STATUS_note", ""))
    blacklist = {}
    if args.blacklist:
        with open(args.blacklist, encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts and parts[0] and not parts[0].startswith("#") and parts[0].lower() != "accession":
                    blacklist[parts[0]] = parts[1] if len(parts) > 1 else "listed"
    log("records %d; metadata %d; PLSDB-suppressed list %d; blacklist %d; records with a sub-sequence hit %d"
        % (len(index), len(meta), len(plsdb_sup), len(blacklist), len(subseq)))
    n_nometa = sum(1 for r in index if (meta.get(r["accession"]) or {}).get("meta_status") not in ("ok", "gb_missing"))
    if n_nometa:
        log("WARNING: %d of %d records have no usable NCBI metadata (%.1f%%). If step 02 was interrupted or had "
            "failures, re-run it with --retry-failed before trusting the filters."
            % (n_nometa, len(index), 100.0 * n_nometa / max(1, len(index))))

    # GC / length fences over all records (PLSDB 2025 IQR rule; informational)
    gcs, loglens = [], []
    for r in index:
        acgt = sum(int(r[k]) for k in ("n_A", "n_C", "n_G", "n_T"))
        r["_gc"] = (int(r["n_G"]) + int(r["n_C"])) / float(acgt) if acgt else None
        if r["_gc"] is not None:
            gcs.append(r["_gc"])
        loglens.append(math.log10(max(1, r["length"])))
    gc_f = quartile_fences(gcs)
    len_f = quartile_fences(loglens)

    def replacement_present(acc):
        """Is the record that replaced `acc`, or that record's RefSeq/INSDC twin, in the collection?"""
        if not acc:
            return ""
        cands = [acc]
        p = curlib.parse_accession(acc)
        if p:
            ver = ("." + str(p[2])) if p[2] is not None else ""
            if p[0] == "NZ":
                cands.append(p[1] + ver)
            elif not p[0]:
                cands.append("NZ_" + p[1] + ver)
        for c in cands:
            if c in present:
                return c
        return ""

    rows = []
    pending = {}
    counts = collections.defaultdict(lambda: collections.Counter())
    for r in index:
        a = r["accession"]
        m = meta.get(a)
        has_meta = bool(m) and m.get("meta_status") in ("ok", "gb_missing")
        has_gb = bool(m) and m.get("meta_status") == "ok"
        title = (m.get("title") if has_meta else "") or r["fasta_title"]
        hits = curlib.title_rule_hits(title)
        trig = collections.OrderedDict()     # filter id -> detail
        deps = {}                            # dependent filter id -> records that justify the removal
        flags = []

        for f in ("title_orlek_exclusion", "title_plsdb_query_terms", "title_patlas_origin_cds",
                  "title_patlas_no_plasmid_keyword"):
            if hits[f]:
                trig[f] = "matched: %s" % hits[f]
        if has_meta:
            comp = (m.get("completeness") or "").strip().lower()
            if comp and comp != "complete":
                trig["completeness_tag"] = "completeness=%s" % comp
            if not comp and not hits["title_orlek_inclusion_match"]:
                trig["no_completeness_evidence"] = "no completeness tag and no 'complete sequence|genome|plasmid' in title"
            genome = (m.get("genome") or "").strip().lower()
            if genome != "plasmid":
                trig["genome_tag_not_plasmid"] = "genome=%s" % (genome or "(empty)")
            biomol = (m.get("biomol") or "").strip().lower()
            if biomol != "genomic":
                trig["biomol_not_genomic"] = "biomol=%s" % (biomol or "(empty)")
            dom = (m.get("gb_domain") or "").strip()
            if not has_gb or not dom:
                flags.append("taxonomy_unknown")      # GenBank header missing: do not guess
            elif dom.lower() not in allowed_domains:
                trig["taxonomy_domain"] = "domain=%s" % dom
            st = (m.get("status") or "").strip().lower()
            if st and st not in ("live", "replaced"):
                trig["ncbi_status_not_live"] = "status=%s" % st
            if st == "replaced":
                rep = replacement_present(m.get("replacedby", ""))
                if rep:
                    trig["superseded_version_present"] = "replaced by %s; %s is in the collection" % (
                        m.get("replacedby"), rep)
                    deps["superseded_version_present"] = [rep]
                else:
                    flags.append("superseded_newer_version_absent(%s)" % m.get("replacedby", "?"))
            slen = m.get("slen", "")
            if str(slen).isdigit() and int(slen) != r["length"]:
                trig["length_differs_from_ncbi"] = "store=%d ncbi=%s" % (r["length"], slen)
            if (m.get("topology") or "").lower() == "linear":
                flags.append("topology_linear")
            if m.get("gb_refseq_relation") == "derived":
                flags.append("refseq_derived_from_insdc")
        else:
            trig["no_metadata"] = "no NCBI metadata"
            if not hits["title_orlek_inclusion_match"]:
                flags.append("title_without_completeness_phrase")
        if has_meta and not hits["title_orlek_inclusion_match"]:
            flags.append("title_without_completeness_phrase")
        if r["length"] < args.min_length or r["length"] > args.max_length:
            trig["length_range"] = "length=%d" % r["length"]
        if a in subseq:
            other = [h for h in subseq[a] if family(h["contained_in"]) != family(a)]
            if other:
                h = other[0]
                trig["same_sample_subsequence"] = "exact sub-sequence of %s (%s bp, shared %s)" % (
                    h["contained_in"], h["container_length"], h["shared"])
                deps["same_sample_subsequence"] = [x["contained_in"] for x in other]
            else:
                flags.append("subsequence_of_other_version(%s)" % subseq[a][0]["contained_in"])
        if a in plsdb_sup:
            trig["plsdb_suppressed"] = plsdb_sup[a]
        if a in blacklist:
            trig["external_blacklist"] = blacklist[a]
        if int(r["n_non_iupac"]) > 0:
            trig["non_iupac_characters"] = "%s characters" % r["n_non_iupac"]
        amb = int(r["n_other"]) / float(r["length"]) if r["length"] else 0.0
        if amb > args.max_ambiguous_fraction:
            trig["ambiguous_bases"] = "%.4f of bases are not A/C/G/T" % amb
        if gc_f and r["_gc"] is not None and not (gc_f[0] <= r["_gc"] <= gc_f[1]):
            flags.append("gc_outlier(%.3f)" % r["_gc"])
        if len_f and not (len_f[0] <= math.log10(max(1, r["length"])) <= len_f[1]):
            flags.append("length_outlier(%d)" % r["length"])

        hard, dependent, not_enf = [], [], []
        setkey = "plsdb" if r["in_plsdb"] else "ncbi_only"
        for f, detail in trig.items():
            default_on, scope, _ = FILTERS[f]
            counts[f]["triggered_" + setkey] += 1
            if not enabled[f]:
                not_enf.append("%s(disabled)" % f)
                continue
            if scope == "all":
                enforce = True
            elif scope == "plsdb":
                enforce = r["in_plsdb"]
            else:
                enforce = args.enforce_on == "all" or not r["in_plsdb"]
            if not enforce:
                not_enf.append("%s(plsdb_record)" % f)
            elif f in DEPENDENT:
                dependent.append(f)
            else:
                hard.append(f)
        pending[a] = {"hard": hard, "dependent": dependent, "deps": deps, "not_enf": not_enf,
                      "trig": trig, "flags": flags, "setkey": setkey,
                      "in_plsdb": int(r["in_plsdb"]), "in_ncbi": int(r["in_ncbi"])}

    # ---- second pass: dependent rules need a surviving reference record -------------
    survives = {}

    def resolve(a, stack=()):
        if a in survives:
            return survives[a]
        p = pending.get(a)
        if p is None:
            return False
        if a in stack:                       # cannot happen (shorter -> longer, old -> new); be safe
            return True
        p["removal"] = list(p["hard"])
        if not p["hard"]:
            for f in p["dependent"]:
                refs = [o for o in p["deps"].get(f, []) if o != a and resolve(o, stack + (a,))]
                if refs:
                    p["removal"].append(f)
                    if f == "same_sample_subsequence":
                        p["trig"][f] += "; reference kept: %s" % refs[0]
                else:
                    p["not_enf"].append("%s(reference_removed)" % f)
        else:
            # already removed for an independent reason; list the dependent rules too
            p["removal"].extend(p["dependent"])
        survives[a] = not p["removal"]
        return survives[a]

    for r in index:
        resolve(r["accession"])
    for r in index:
        a = r["accession"]
        p = pending[a]
        for f in p["removal"]:
            counts[f]["removed_" + p["setkey"]] += 1
        rows.append({"accession": a, "in_plsdb": p["in_plsdb"], "in_ncbi": p["in_ncbi"],
                     "qc_pass": "no" if p["removal"] else "yes", "removal_reasons": ";".join(p["removal"]),
                     "not_enforced": ";".join(p["not_enf"]), "flags": ";".join(p["flags"]),
                     "details": "; ".join("%s=%s" % kv for kv in p["trig"].items())})

    curlib.write_tsv(os.path.join(args.out_dir, "qc.tsv"), rows, QC_COLUMNS)
    crow = []
    for f, (default_on, scope, src) in FILTERS.items():
        c = counts[f]
        crow.append({"filter": f, "enabled": "yes" if enabled[f] else "no", "scope": scope,
                     "triggered_plsdb": c["triggered_plsdb"], "triggered_ncbi_only": c["triggered_ncbi_only"],
                     "removed_plsdb": c["removed_plsdb"], "removed_ncbi_only": c["removed_ncbi_only"],
                     "source": src})
    curlib.write_tsv(os.path.join(args.out_dir, "qc_filter_counts.tsv"), crow,
                     ["filter", "enabled", "scope", "triggered_plsdb", "triggered_ncbi_only",
                      "removed_plsdb", "removed_ncbi_only", "source"])
    n_fail = sum(1 for r in rows if r["qc_pass"] == "no")
    log("qc: %d records, %d fail (%d PLSDB, %d NCBI-only); enforce-on=%s"
        % (len(rows), n_fail, sum(1 for r in rows if r["qc_pass"] == "no" and r["in_plsdb"]),
           sum(1 for r in rows if r["qc_pass"] == "no" and not r["in_plsdb"]), args.enforce_on))
    for c in crow:
        if c["triggered_plsdb"] or c["triggered_ncbi_only"]:
            log("  %-32s %-3s triggered: plsdb %5d, ncbi-only %5d | removed: plsdb %5d, ncbi-only %5d"
                % (c["filter"], "on" if c["enabled"] == "yes" else "off", c["triggered_plsdb"],
                   c["triggered_ncbi_only"], c["removed_plsdb"], c["removed_ncbi_only"]))


if __name__ == "__main__":
    main()
