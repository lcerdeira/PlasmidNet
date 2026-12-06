#!/usr/bin/env python3
"""
Step 08 - sequencing platform of every record.

Source: the GenBank structured comment (##Genome-Assembly-Data## or the older
##Assembly-Data##) retrieved in step 02 from the record header only.  The
three raw fields are kept verbatim:

    Sequencing Technology  ->  seq_tech_raw
    Assembly Method        ->  assembly_method_raw
    Genome Coverage        ->  genome_coverage_raw

and the free text of "Sequencing Technology" is normalised into

    platform_category   Illumina | PacBio | Oxford Nanopore | hybrid | Sanger |
                        454 | Ion Torrent | other | unknown
    platform_families   every platform family recognised, '+'-joined
    platform_read_class short | long | sanger and combinations

Rules (curlib.normalise_platform): empty / "unknown" / "NA" -> unknown;
exactly one family -> that family (families outside the six main ones, e.g.
MGI/BGI DNBSEQ or SOLiD -> other); two or more distinct families -> hybrid;
text with no recognisable platform -> other.

No network access: this step can be re-run at any time after editing the
rules.  A table of all distinct raw strings and how they were classified is
written for review (platform_raw_values.tsv).

Usage:
    python3 08_sequencing_platform.py --metadata WORK/02_metadata/metadata.tsv --out-dir WORK/08_platform
"""

import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

COLUMNS = ["accession", "platform_category", "platform_families", "platform_read_class",
           "seq_tech_raw", "assembly_method_raw", "genome_coverage_raw", "genome_coverage_x",
           "platform_source"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)

    rows = []
    raw_counts = collections.Counter()
    raw_class = {}
    cat_counts = collections.Counter()
    for m in curlib.iter_tsv(args.metadata):
        raw = m.get("seq_tech_raw", "")
        cat, fams, classes = curlib.normalise_platform(raw)
        if m.get("meta_status") != "ok":
            source = "no_metadata"
        elif not m.get("structured_comment"):
            source = "no_structured_comment"
        elif not raw:
            source = "structured_comment_without_sequencing_technology"
        else:
            source = "genbank_structured_comment"
        rows.append({"accession": m["accession"], "platform_category": cat, "platform_families": fams,
                     "platform_read_class": classes, "seq_tech_raw": raw,
                     "assembly_method_raw": m.get("assembly_method_raw", ""),
                     "genome_coverage_raw": m.get("genome_coverage_raw", ""),
                     "genome_coverage_x": curlib.parse_coverage(m.get("genome_coverage_raw", "")),
                     "platform_source": source})
        raw_counts[raw] += 1
        raw_class[raw] = (cat, fams)
        cat_counts[cat] += 1
    curlib.write_tsv(os.path.join(args.out_dir, "platform.tsv"), rows, COLUMNS)
    curlib.write_tsv(os.path.join(args.out_dir, "platform_raw_values.tsv"),
                     [{"records": n, "seq_tech_raw": raw, "platform_category": raw_class[raw][0],
                       "platform_families": raw_class[raw][1]} for raw, n in raw_counts.most_common()],
                     ["records", "platform_category", "platform_families", "seq_tech_raw"])
    curlib.write_tsv(os.path.join(args.out_dir, "platform_counts.tsv"),
                     [{"platform_category": c, "records": cat_counts.get(c, 0)} for c in curlib.PLATFORM_CATEGORIES],
                     ["platform_category", "records"])
    log("platform: %d records; %s" % (len(rows), ", ".join("%s %d" % (c, cat_counts.get(c, 0))
                                                           for c in curlib.PLATFORM_CATEGORIES)))
    log("distinct raw 'Sequencing Technology' strings: %d (review platform_raw_values.tsv, "
        "especially the rows classified 'other')" % len(raw_counts))


if __name__ == "__main__":
    main()
