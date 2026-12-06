#!/usr/bin/env python3
"""
Import the results of the curation pipeline (curation/) into the database.

Three inputs, in any combination:

    --overlap WORK/00_db/db_records.tsv
        Step 00 of the pipeline: which NCBI records are the RefSeq/INSDC twin
        of a PLSDB record, or of another NCBI record.  Needs no sequences, so
        it can be run on the server itself.  Fills ``ncbi_redundant``.

    --curated WORK/10_final/curated_records.tsv
        Step 10: the outcome of the whole pipeline (duplicates by sequence,
        quality filters, sequencing platform) for every record.  Fills
        ``curation``.

    --platform WORK/08_platform/platform.tsv
        Step 08: the sequencing platform of every record, read from its
        GenBank record.  Needs the metadata of step 02 but no sequences.
        Fills ``seq_platform``.

Nothing is deleted: redundant and removed records stay in ``ncbi_extra`` and
are left out when plasmids are counted or exported.  To go back to the raw
counts, drop the tables this script creates:

    python import_curation.py --clear

Usage:
    W=/tmp/plasmidnet_cur
    python curation/01_download_plsdb.py --out-dir $W/01_plsdb --skip-fasta
    python curation/00_accession_overlap_from_db.py --out-dir $W/00_db \
        --plsdb-nuccore-csv $W/01_plsdb/nuccore.csv
    python import_curation.py --overlap $W/00_db/db_records.tsv

The first command fetches the PLSDB record table (17 MB).  Without it step 00
cannot match the ``NC_`` records and finds fewer copies.
"""

import argparse
import csv
import os
import sqlite3
import sys

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.path.join(BASE_DIR, "data", "plsdb.db")

CURATION_COLUMNS = [  # column in curated_records.tsv -> column in the table
    ("accession", "accession"),
    ("source_set", "source_set"),
    ("status", "status"),
    ("reason_category", "reason_category"),
    ("reason", "reason"),
    ("representative", "representative"),
    ("relation_to_representative", "relation"),
    ("platform_category", "platform_category"),
    ("platform_families", "platform_families"),
    ("seq_tech_raw", "seq_tech"),
    ("assembly_method_raw", "assembly_method"),
    ("genome_coverage_raw", "coverage"),
    ("qc_flags", "qc_flags"),
]


PLATFORM_COLUMNS = [  # column in platform.tsv -> column in the table
    ("accession", "accession"),
    ("platform_category", "platform_category"),
    ("platform_families", "platform_families"),
    ("platform_read_class", "read_class"),
    ("seq_tech_raw", "seq_tech"),
    ("assembly_method_raw", "assembly_method"),
    ("genome_coverage_raw", "coverage"),
]


def _is_refseq(accession):
    return len(accession) > 2 and accession[2] == "_"


def redundant_rows(path):
    """Yield (accession, twin, twin_set, same_version, evidence) for the NCBI
    records that should not be counted as separate plasmids.

    A record of the NCBI set is redundant when its twin is in PLSDB, or when
    it is the INSDC copy of a RefSeq record that is also in the NCBI set (the
    RefSeq copy is the one kept, as in PLSDB).
    """
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("in_ncbi") != "1" or row.get("in_plsdb") == "1":
                continue
            twin = (row.get("twin") or "").strip()
            if not twin:
                continue
            sets = set((row.get("twin_sets") or "").replace(";", ",").split(","))
            if "plsdb" in sets:
                twin_set = "plsdb"
            elif "ncbi" in sets and not _is_refseq(row["accession"]):
                twin_set = "ncbi"
            else:
                continue
            yield (row["accession"], twin, twin_set,
                   1 if row.get("twin_same_version") == "yes" else 0,
                   row.get("twin_evidence") or "")


def import_overlap(conn, path):
    if not conn.execute("SELECT 1 FROM sqlite_master WHERE type = 'table' "
                        "AND name = 'ncbi_extra'").fetchone():
        sys.exit("This database has no ncbi_extra table (run ncbi_harvest.py "
                 "and build_db.py first); nothing was changed.")
    rows = list(redundant_rows(path))
    conn.execute("DROP TABLE IF EXISTS ncbi_redundant")
    conn.execute("""
        CREATE TABLE ncbi_redundant (
            accession    TEXT PRIMARY KEY,   -- record of ncbi_extra
            twin         TEXT NOT NULL,      -- the record it duplicates
            twin_set     TEXT NOT NULL,      -- 'plsdb' or 'ncbi'
            same_version INTEGER NOT NULL,   -- 1: made from exactly that version
            evidence     TEXT
        )
    """)
    conn.executemany("INSERT OR REPLACE INTO ncbi_redundant VALUES (?, ?, ?, ?, ?)", rows)
    conn.commit()
    total = conn.execute("SELECT COUNT(*) FROM ncbi_extra").fetchone()[0]
    flagged = conn.execute(
        "SELECT twin_set, COUNT(*) FROM ncbi_redundant r "
        "JOIN ncbi_extra e ON e.accession = r.accession GROUP BY twin_set").fetchall()
    by_set = dict(flagged)
    n_flagged = sum(by_set.values())
    print(f"ncbi_extra records:                    {total:,}")
    print(f"  twin of a PLSDB record:              {by_set.get('plsdb', 0):,}")
    print(f"  INSDC copy of an NCBI RefSeq record: {by_set.get('ncbi', 0):,}")
    print(f"  left as separate plasmids:           {total - n_flagged:,}")
    if len(rows) != n_flagged:
        print(f"  ({len(rows) - n_flagged:,} flagged accessions are not in "
              f"ncbi_extra: the file was made from another database)")


def import_curated(conn, path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        missing = [src for src, _ in CURATION_COLUMNS if src not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"{path}: missing column(s) {', '.join(missing)}")
        # a row cut short has None in its last columns
        rows = [tuple(row[src] or "" for src, _ in CURATION_COLUMNS) for row in reader]
    cols = [dst for _, dst in CURATION_COLUMNS]
    conn.execute("DROP TABLE IF EXISTS curation")
    conn.execute("CREATE TABLE curation (accession TEXT PRIMARY KEY, "
                 + ", ".join(f"{c} TEXT" for c in cols[1:]) + ")")
    conn.executemany(
        f"INSERT OR REPLACE INTO curation ({', '.join(cols)}) "
        f"VALUES ({', '.join('?' * len(cols))})", rows)
    conn.execute("CREATE INDEX idx_curation_status ON curation(source_set, status)")
    conn.commit()
    print(f"curation rows imported: {len(rows):,}")
    for source_set, status, n in conn.execute(
            "SELECT source_set, status, COUNT(*) FROM curation GROUP BY 1, 2 ORDER BY 1, 2"):
        print(f"  {source_set:6s} {status:8s} {n:,}")


def import_platform(conn, path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        missing = [src for src, _ in PLATFORM_COLUMNS if src not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"{path}: missing column(s) {', '.join(missing)}")
        rows, not_returned = [], 0
        for row in reader:
            # NCBI did not return the record (withdrawn or suppressed), so
            # nothing is known about it: leave it out rather than call it
            # "not stated in the record".
            if row.get("platform_source") == "no_metadata":
                not_returned += 1
                continue
            rows.append(tuple(row[src] or "" for src, _ in PLATFORM_COLUMNS))
    cols = [dst for _, dst in PLATFORM_COLUMNS]
    conn.execute("DROP TABLE IF EXISTS seq_platform")
    conn.execute("CREATE TABLE seq_platform (accession TEXT PRIMARY KEY, "
                 + ", ".join(f"{c} TEXT" for c in cols[1:]) + ")")
    conn.executemany(
        f"INSERT OR REPLACE INTO seq_platform ({', '.join(cols)}) "
        f"VALUES ({', '.join('?' * len(cols))})", rows)
    conn.commit()
    print(f"sequencing platform rows imported: {len(rows):,}"
          + (f" ({not_returned:,} records not returned by NCBI left out)" if not_returned else ""))
    for category, n in conn.execute(
            "SELECT platform_category, COUNT(*) FROM seq_platform GROUP BY 1 ORDER BY 2 DESC"):
        print(f"  {category:16s} {n:,}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--overlap", help="db_records.tsv from curation step 00")
    parser.add_argument("--curated", help="curated_records.tsv from curation step 10")
    parser.add_argument("--platform", help="platform.tsv from curation step 08")
    parser.add_argument("--clear", action="store_true",
                        help="drop the ncbi_redundant, curation and seq_platform tables")
    parser.add_argument("--db", default=DB_PATH)
    args = parser.parse_args()
    if not (args.overlap or args.curated or args.platform or args.clear):
        parser.error("give --overlap, --curated, --platform or --clear")
    conn = sqlite3.connect(args.db, timeout=60)
    if args.clear:
        for table in ("ncbi_redundant", "curation", "seq_platform"):
            conn.execute(f"DROP TABLE IF EXISTS {table}")
        conn.commit()
        print("Dropped ncbi_redundant, curation and seq_platform.")
    if args.overlap:
        import_overlap(conn, args.overlap)
    if args.curated:
        import_curated(conn, args.curated)
    if args.platform:
        import_platform(conn, args.platform)
    conn.close()
