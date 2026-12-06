#!/usr/bin/env python3
"""
Incremental sync of PlasmidNet with NCBI Nucleotide.

Asks NCBI for complete plasmids that entered or changed in the database since
the last successful run, and adds the ones PlasmidNet does not have yet to the
``ncbi_extra`` table of the live SQLite database.  It is safe to run while the
app is serving: each run is one short write transaction, and the dashboard
reads the new totals from the database on the next page load.

    python sync_ncbi.py                # since the last run (first run: 30 days)
    python sync_ncbi.py --days 90      # look back a fixed number of days
    python sync_ncbi.py --dry-run      # report what would be added

Meant to run from the systemd timer in deploy/plasmidnet-sync.timer.

New plasmids arrive with NCBI metadata only (accession, length, topology,
organism, dates).  Typing, resistance genes and curation come from the
annotation pipeline (see curation/) and are imported separately.

Set NCBI_API_KEY in the environment to raise the NCBI rate limit.
"""

import argparse
import datetime as dt
import sqlite3
import sys
import time

import requests

from ncbi_harvest import (API_KEY, BATCH_SIZE, DB_PATH, NCBI_ESEARCH,
                          efetch_batch, parse_docsum)

SEARCH_TERM = (
    "plasmid[title] AND complete[title] AND biomol_genomic[prop] "
    'AND ("1000"[SLEN] : "10000000"[SLEN])'
)
FIRST_RUN_DAYS = 30
OVERLAP_DAYS = 3   # re-read a few days each run: NCBI indexing lags releases


def ensure_tables(conn):
    conn.execute("""
        CREATE TABLE IF NOT EXISTS ncbi_extra (
            accession    TEXT PRIMARY KEY,
            description  TEXT,
            length       INTEGER,
            topology     TEXT,
            create_date  TEXT,
            organism     TEXT,
            taxid        INTEGER
        )
    """)
    conn.execute("""
        CREATE TABLE IF NOT EXISTS sync_log (
            id          INTEGER PRIMARY KEY AUTOINCREMENT,
            run_at      TEXT NOT NULL,      -- UTC, ISO 8601
            since       TEXT NOT NULL,      -- first day searched (YYYY/MM/DD)
            found       INTEGER NOT NULL,   -- records NCBI returned
            added       INTEGER NOT NULL,   -- new rows in ncbi_extra
            status      TEXT NOT NULL       -- 'ok' or the error message
        )
    """)
    conn.commit()


def last_ok_run(conn):
    row = conn.execute(
        "SELECT run_at FROM sync_log WHERE status = 'ok' ORDER BY id DESC LIMIT 1"
    ).fetchone()
    return dt.datetime.fromisoformat(row[0]) if row else None


def record_key(accession):
    """One key for a sequence and its RefSeq copy.

    RefSeq re-issues an INSDC record ``CP000001.1`` as ``NZ_CP000001.1``; the
    two are the same plasmid and must be counted once.  Versions are ignored.
    """
    base = accession.split(".")[0]
    return base[3:] if base.startswith("NZ_") else base


def known_keys(conn):
    """record_key() of every plasmid already in PlasmidNet."""
    known = set()
    for table, column in (("nuccore", "NUCCORE_ACC"), ("ncbi_extra", "accession")):
        try:
            for (acc,) in conn.execute(f"SELECT {column} FROM {table}"):
                known.add(record_key(acc))
        except sqlite3.OperationalError:
            pass  # table not built yet
    return known


def search_since(since, until):
    """NCBI history handle for plasmids modified between two dates."""
    params = {
        "db": "nuccore", "term": SEARCH_TERM, "retmax": 0, "usehistory": "y",
        "datetype": "mdat", "tool": "plasmidnet",
        "mindate": since.strftime("%Y/%m/%d"),
        "maxdate": until.strftime("%Y/%m/%d"),
    }
    if API_KEY:
        params["api_key"] = API_KEY
    import xml.etree.ElementTree as ET
    resp = requests.get(NCBI_ESEARCH, params=params, timeout=60)
    resp.raise_for_status()
    root = ET.fromstring(resp.text)
    error = root.findtext("ERROR")
    if error:
        raise RuntimeError(f"NCBI esearch: {error}")
    return (int(root.findtext("Count", "0")), root.findtext("WebEnv", ""),
            root.findtext("QueryKey", "1"))


def sync(days=None, dry_run=False, db_path=DB_PATH):
    conn = sqlite3.connect(db_path, timeout=60)
    ensure_tables(conn)
    now = dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)

    if days is None:
        last = last_ok_run(conn)
        since = (last - dt.timedelta(days=OVERLAP_DAYS) if last
                 else now - dt.timedelta(days=FIRST_RUN_DAYS))
    else:
        since = now - dt.timedelta(days=days)
    since_label = since.strftime("%Y/%m/%d")

    found = added = 0
    try:
        count, webenv, query_key = search_since(since, now)
        print(f"NCBI: {count:,} complete plasmids modified since {since_label}")
        known = known_keys(conn)
        candidates = {}  # record_key -> row; a RefSeq copy replaces its INSDC twin
        for start in range(0, count, BATCH_SIZE):
            records = parse_docsum(efetch_batch(webenv, query_key, start, BATCH_SIZE))
            found += len(records)
            for r in records:
                acc = r["accession"]
                if not acc or record_key(acc) in known:
                    continue
                key = record_key(acc)
                if key in candidates and not acc.startswith("NZ_"):
                    continue
                candidates[key] = (
                    acc, r["description"], r["length"], r["topology"],
                    r["create_date"], r["organism"],
                    int(r["taxid"]) if str(r["taxid"]).isdigit() else None)
            time.sleep(0.12 if API_KEY else 0.4)
        new_rows = list(candidates.values())

        print(f"New to PlasmidNet: {len(new_rows):,}")
        if dry_run:
            for row in new_rows[:20]:
                print("  ", row[0], row[2], row[5])
            return len(new_rows)

        with conn:  # one transaction: all rows and the log entry, or nothing
            cur = conn.executemany(
                "INSERT OR IGNORE INTO ncbi_extra "
                "(accession, description, length, topology, create_date, "
                " organism, taxid) VALUES (?, ?, ?, ?, ?, ?, ?)", new_rows)
            added = cur.rowcount if cur.rowcount is not None else len(new_rows)
            conn.execute(
                "INSERT INTO sync_log (run_at, since, found, added, status) "
                "VALUES (?, ?, ?, ?, 'ok')",
                (now.isoformat(timespec="seconds"), since_label, found, added))
        print(f"Added {added:,} plasmids to ncbi_extra")
        return added
    except Exception as e:
        if not dry_run:
            with conn:
                conn.execute(
                    "INSERT INTO sync_log (run_at, since, found, added, status) "
                    "VALUES (?, ?, ?, 0, ?)",
                    (now.isoformat(timespec="seconds"), since_label, found,
                     str(e)[:500]))
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--days", type=int, default=None,
                        help="look back this many days instead of since the last run")
    parser.add_argument("--dry-run", action="store_true",
                        help="report new plasmids without writing")
    args = parser.parse_args()
    try:
        sync(days=args.days, dry_run=args.dry_run)
    except Exception as e:
        print(f"Sync failed: {e}", file=sys.stderr)
        sys.exit(1)
