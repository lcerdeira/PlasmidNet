#!/usr/bin/env python3
"""
Recompute ``biosample_location.country`` in an existing PlasmidNet database.

build_db.py used to take the first comma-separated element of the location
as the country. That is right for "China,changchun" and wrong for a geocoded
address such as "Alfred Hospital, 55, Commercial Road, Melbourne, Victoria,
3004, Australia", where the country comes last: streets, buildings and
hospitals were stored as countries. build_db.py now uses
``countries.resolve_country``; this script applies the same function to a
database that is already built, without rebuilding it.

Only the ``country`` column is written. Coordinates, ``location_raw`` and the
number of rows stay as they are. A location that names no country (an ocean,
a bay, a research station) gets an empty country and is listed.

Usage:
    python fix_country.py                    # report only, writes nothing
    python fix_country.py --apply            # update the database
    python fix_country.py --db /path/to/plsdb.db --apply
    python fix_country.py --restore data/country_before_fix.csv

``--apply`` first saves the values it replaces to a CSV next to the database
(``country_before_fix.csv``); ``--restore`` puts them back. Running it twice
is harmless: the second run finds nothing to change.

The app keeps its heavy charts in memory, so restart it after ``--apply``.
"""

import argparse
import collections
import csv
import os
import sqlite3
import sys

from countries import ends_disagree, resolve_country

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.path.join(BASE_DIR, "data", "plsdb.db")
TOP = 30


def load(conn):
    """One row per location: id, text, stored country, plasmids sampled there."""
    return conn.execute("""
        SELECT b.BIOSAMPLE_UID, b.location_raw, b.country,
               COUNT(n.NUCCORE_ACC) AS plasmids
        FROM biosample_location b
        LEFT JOIN nuccore n ON n.BIOSAMPLE_UID = b.BIOSAMPLE_UID
        GROUP BY b.BIOSAMPLE_UID
    """).fetchall()


def _per_country(pairs):
    """Plasmids per country, the empty country left out."""
    counts = collections.Counter()
    for country, plasmids in pairs:
        if country:
            counts[country] += plasmids
    return counts


def _by_text(rows):
    """Plasmids and locations per location text, most plasmids first."""
    groups = {}
    for text, plasmids in rows:
        g = groups.setdefault(text, [0, 0])
        g[0] += plasmids
        g[1] += 1
    return sorted(groups.items(), key=lambda kv: (-kv[1][0], kv[0]))


def report(rows):
    """Print the before/after figures. Returns the rows whose country changes
    as (BIOSAMPLE_UID, old country, new country)."""
    new = {uid: resolve_country(raw) for uid, raw, _, _ in rows}
    changes = [(uid, old, new[uid]) for uid, _, old, _ in rows
               if (old or "") != new[uid]]

    plasmids = sum(n for *_, n in rows)
    before = _per_country((old, n) for _, _, old, n in rows)
    after = _per_country((new[uid], n) for uid, _, _, n in rows)
    unresolved = [(raw, n) for uid, raw, _, n in rows if not new[uid]]
    disagree = [(raw, n) for uid, raw, _, n in rows
                if new[uid] and ends_disagree(raw)]

    print(f"{len(rows):,} locations, {plasmids:,} plasmids\n")
    print(f"{'':30}{'before':>10}{'after':>10}")
    print(f"{'distinct countries':30}{len(before):>10,}{len(after):>10,}")
    print(f"{'plasmids without a country':30}"
          f"{plasmids - sum(before.values()):>10,}"
          f"{plasmids - sum(after.values()):>10,}")
    print(f"{'locations without a country':30}"
          f"{sum(1 for _, _, old, _ in rows if not old):>10,}"
          f"{len(unresolved):>10,}")
    changed = sum(n for uid, _, old, n in rows if (old or "") != new[uid])
    print(f"\n{len(changes):,} locations change country ({changed:,} plasmids)")

    print(f"\nTop {TOP} countries by plasmids")
    print(f"  {'before':<34}{'after'}")
    b, a = before.most_common(TOP), after.most_common(TOP)
    for i in range(max(len(b), len(a))):
        left = f"{b[i][0][:24]:<24}{b[i][1]:>8,}" if i < len(b) else ""
        right = f"{a[i][0][:24]:<24}{a[i][1]:>8,}" if i < len(a) else ""
        print(f"  {left:<34}{right}")

    groups = _by_text(unresolved)
    print(f"\nNo country in the text: {len(groups):,} different texts, "
          f"{len(unresolved):,} locations, "
          f"{sum(n for _, n in unresolved):,} plasmids")
    for text, (n, locations) in groups:
        print(f"  {n:>6,} plasmids  {locations:>4,} locations  {text}")

    groups = _by_text(disagree)
    print(f"\nBoth ends name a country, the first is kept: "
          f"{len(groups):,} different texts, "
          f"{sum(n for _, n in disagree):,} plasmids")
    for text, (n, _) in groups:
        print(f"  {n:>6,} plasmids  {text}  ->  {resolve_country(text)}")
    return changes


def apply(conn, changes, backup_path):
    if not changes:
        print("\nNothing to change.")
        return
    if os.path.exists(backup_path):
        sys.exit(f"\n{backup_path} exists and holds the values of an earlier "
                 "run. Move it away or name another file with --backup.")
    with open(backup_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["BIOSAMPLE_UID", "country"])
        writer.writerows((uid, old) for uid, old, _ in changes)
    with conn:
        conn.executemany(
            "UPDATE biosample_location SET country = ? WHERE BIOSAMPLE_UID = ?",
            [(new, uid) for uid, _, new in changes])
    print(f"\nUpdated {len(changes):,} locations. The previous values are in "
          f"{backup_path}.\nRestart the app so that its charts are drawn again.")


def restore(conn, backup_path):
    with open(backup_path, newline="") as f:
        saved = [(row["country"], int(row["BIOSAMPLE_UID"]))
                 for row in csv.DictReader(f)]
    with conn:
        conn.executemany(
            "UPDATE biosample_location SET country = ? WHERE BIOSAMPLE_UID = ?",
            saved)
    print(f"Restored the country of {len(saved):,} locations from {backup_path}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--db", default=DB_PATH,
                        help="database to read and fix (default: data/plsdb.db)")
    parser.add_argument("--apply", action="store_true",
                        help="write the new countries (default: report only)")
    parser.add_argument("--backup", metavar="CSV",
                        help="where --apply saves the replaced values "
                             "(default: country_before_fix.csv next to the database)")
    parser.add_argument("--restore", metavar="CSV",
                        help="put back the values saved by an earlier --apply")
    args = parser.parse_args()

    if not os.path.exists(args.db):
        sys.exit(f"{args.db} not found")
    conn = sqlite3.connect(args.db, timeout=60)
    try:
        if args.restore:
            restore(conn, args.restore)
            return
        changes = report(load(conn))
        if args.apply:
            backup = args.backup or os.path.join(
                os.path.dirname(os.path.abspath(args.db)),
                "country_before_fix.csv")
            apply(conn, changes, backup)
        elif changes:
            print("\nNothing was written. Run again with --apply to update "
                  "the database.")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
