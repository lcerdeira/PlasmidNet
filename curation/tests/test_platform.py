#!/usr/bin/env python3
"""
Unit tests (no network, no data files) for the sequencing-platform rules in
curlib.normalise_platform.  Every string below occurs in real GenBank records.

    python3 tests/test_platform.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from curlib import normalise_platform, parse_coverage  # noqa: E402

# raw text of 'Sequencing Technology' -> (category, families)
CASES = [
    # one platform
    ("Illumina MiSeq", "Illumina", "Illumina"),
    ("Illumina Hiseq, 100x100 bp paired-end reads", "Illumina", "Illumina"),
    ("PacBio RSII", "PacBio", "PacBio"),
    ("PacBio Sequel2 hifi", "PacBio", "PacBio"),
    ("Pacific Biosciences", "PacBio", "PacBio"),
    ("Oxford Nanopore PromethION - SUP model", "Oxford Nanopore", "Oxford Nanopore"),
    ("MinION", "Oxford Nanopore", "Oxford Nanopore"),
    ("Sanger dideoxy sequencing", "Sanger", "Sanger"),
    ("ABI3730", "Sanger", "Sanger"),
    ("3130 Genetic Analyzer", "Sanger", "Sanger"),
    ("454 GS FLX Titanium", "454", "454"),
    ("IonTorrent", "Ion Torrent", "Ion Torrent"),
    ("Ion Personal Genome Machine (PGM)", "Ion Torrent", "Ion Torrent"),
    # two or more platforms
    ("Illumina MiSeq; Oxford Nanopore MinION", "hybrid", "Illumina+Oxford Nanopore"),
    ("Hybrid: Illumina and OXFORD_NANOPORE", "hybrid", "Illumina+Oxford Nanopore"),
    ("Pacbio; Illumina", "hybrid", "Illumina+PacBio"),
    ("Roche 454 (GS FLX); ABI 3700x1", "hybrid", "454+Sanger"),
    ("454FLX; 3730xl", "hybrid", "454+Sanger"),
    # misspellings
    ("Ilumina MiSeq", "Illumina", "Illumina"),
    ("IIIumina", "Illumina", "Illumina"),
    ("IIIumina; Nanopore", "hybrid", "Illumina+Oxford Nanopore"),
    ("llumina 454", "hybrid", "454+Illumina"),
    ("454; Illuminus", "hybrid", "454+Illumina"),
    ("nanopre", "Oxford Nanopore", "Oxford Nanopore"),
    ("Oxford Nanopore MinlON", "Oxford Nanopore", "Oxford Nanopore"),
    ("MilON Flow Cell", "Oxford Nanopore", "Oxford Nanopore"),
    ("Illumina HiSeq; MinlON", "hybrid", "Illumina+Oxford Nanopore"),
    ("Single Molecule, Real-Time", "PacBio", "PacBio"),
    # a platform outside the main list
    ("Complete Genomics", "other", "MGI/BGI"),
    ("DNBSEQ-G400", "other", "MGI/BGI"),
    ("DNBSEQ; narnopore", "hybrid", "MGI/BGI+Oxford Nanopore"),
    ("SOLiD", "other", "SOLiD"),
    # text that names no platform
    ("hybrid", "other", ""),
    ("WGS", "other", ""),
    ("245.0 x", "other", ""),
    ("2 million reads", "other", ""),
    # nothing stated
    ("", "unknown", ""),
    ("unknown", "unknown", ""),
    ("NA", "unknown", ""),
    ("Not applicable", "unknown", ""),
]

COVERAGE = [("317x", "317"), ("100.0x", "100"), ("1,250x", "1250"), ("", ""), ("high", "")]


def main():
    failed = 0
    for raw, category, families in CASES:
        got = normalise_platform(raw)[:2]
        if got != (category, families):
            failed += 1
            print("FAIL %r: expected %s, got %s" % (raw, (category, families), got))
    for raw, expected in COVERAGE:
        got = parse_coverage(raw)
        if got != expected:
            failed += 1
            print("FAIL coverage %r: expected %r, got %r" % (raw, expected, got))
    total = len(CASES) + len(COVERAGE)
    if failed:
        print("%d of %d checks failed" % (failed, total))
        sys.exit(1)
    print("all %d platform checks passed" % total)


if __name__ == "__main__":
    main()
