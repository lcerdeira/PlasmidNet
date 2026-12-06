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
    python sync_ncbi.py --refresh-topology   # re-read the topology of every record

Meant to run from the systemd timer in deploy/plasmidnet-sync.timer.

``--refresh-topology`` is a one-off repair for databases harvested before the
topology was read from NCBI (those hold "linear" for nearly every record).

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
                          NCBI_ESUMMARY, efetch_batch, parse_docsum, record_key,
                          summary_count)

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
    try:
        row = conn.execute(
            "SELECT run_at FROM sync_log WHERE status = 'ok' ORDER BY id DESC LIMIT 1"
        ).fetchone()
    except sqlite3.OperationalError:
        return None  # no sync has run on this database
    return dt.datetime.fromisoformat(row[0]) if row else None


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


def read_batch(webenv, query_key, start, expected):
    """One batch of the search: (plasmid records, summaries NCBI returned).

    NCBI now and then answers with an error document instead of the
    summaries.  That is asked again, and raised when it persists: a run that
    could not read a batch must not be logged as a success, or the plasmids
    of that batch would never be looked at again.
    """
    for attempt in range(3):
        xml_text = efetch_batch(webenv, query_key, start, BATCH_SIZE)
        returned = summary_count(xml_text)
        if returned > 0:
            return parse_docsum(xml_text), returned
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"NCBI returned no summaries for records "
                       f"{start + 1:,} to {start + expected:,}")


def sync(days=None, dry_run=False, db_path=DB_PATH):
    conn = sqlite3.connect(db_path, timeout=60)
    if not dry_run:  # a dry run writes nothing, not even empty tables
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
            records, returned = read_batch(webenv, query_key, start,
                                           min(BATCH_SIZE, count - start))
            found += returned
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
        if found < 0.99 * count:  # a few records can vanish between the two calls
            raise RuntimeError(f"NCBI returned {found:,} of {count:,} records")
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


def summaries_by_accession(accessions):
    """esummary answer (XML) for a list of accessions."""
    data = {"db": "nuccore", "id": ",".join(accessions), "version": "2.0",
            "retmode": "xml", "tool": "plasmidnet"}
    if API_KEY:
        data["api_key"] = API_KEY
    for attempt in range(4):
        try:
            resp = requests.post(NCBI_ESUMMARY, data=data, timeout=120)
            resp.raise_for_status()
            return resp.text
        except Exception as e:
            if attempt == 3:
                raise
            print(f"    retry {attempt + 1} after error: {e}")
            time.sleep(5 * (attempt + 1))


def refresh_topology(db_path=DB_PATH, batch_size=200):
    """Set ncbi_extra.topology to what NCBI records for each accession.

    A record NCBI no longer returns gets an empty topology (unknown).  A
    batch that could not be read is left as it was and reported, so the
    command can simply be run again.
    """
    conn = sqlite3.connect(db_path, timeout=60)
    changed = not_returned = 0
    failed = []
    try:
        try:
            accessions = [a for (a,) in conn.execute(
                "SELECT accession FROM ncbi_extra ORDER BY accession")]
        except sqlite3.OperationalError:
            print("This database has no ncbi_extra table: nothing to refresh")
            return 0, 0
        print(f"Re-reading the topology of {len(accessions):,} NCBI records")
        for start in range(0, len(accessions), batch_size):
            batch = accessions[start:start + batch_size]
            try:
                found = {r["accession"]: r["topology"]
                         for r in parse_docsum(summaries_by_accession(batch))}
            except Exception as e:
                print(f"    batch at {start:,} failed: {e}")
                found = {}
            if not found:  # nothing readable: do not blank 200 records on it
                failed.append(start)
                continue
            not_returned += sum(1 for acc in batch if acc not in found)
            with conn:  # one short transaction per batch
                for acc in batch:
                    topology = found.get(acc, "")
                    cur = conn.execute(
                        "UPDATE ncbi_extra SET topology = ? "
                        "WHERE accession = ? AND IFNULL(topology, '') != ?",
                        (topology, acc, topology))
                    changed += cur.rowcount
            done = start + len(batch)
            if (start // batch_size) % 25 == 24 or done == len(accessions):
                print(f"  {done:,} / {len(accessions):,} read, {changed:,} changed")
            time.sleep(0.12 if API_KEY else 0.4)
        counts = conn.execute(
            "SELECT IFNULL(NULLIF(topology, ''), 'unknown'), COUNT(*) "
            "FROM ncbi_extra GROUP BY 1 ORDER BY 2 DESC").fetchall()
    finally:
        conn.close()
    print(f"Changed {changed:,} records; {not_returned:,} not returned by NCBI")
    for topology, n in counts:
        print(f"  {topology:9s} {n:,}")
    if failed:
        print(f"{len(failed)} batch(es) could not be read; run the command again")
    return changed, len(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--days", type=int, default=None,
                        help="look back this many days instead of since the last run")
    parser.add_argument("--dry-run", action="store_true",
                        help="report new plasmids without writing")
    parser.add_argument("--refresh-topology", action="store_true",
                        help="re-read the topology of every record in ncbi_extra, "
                             "then exit")
    args = parser.parse_args()
    if args.refresh_topology:
        sys.exit(1 if refresh_topology()[1] else 0)
    try:
        sync(days=args.days, dry_run=args.dry_run)
    except Exception as e:
        print(f"Sync failed: {e}", file=sys.stderr)
        sys.exit(1)
