#!/usr/bin/env python3
"""
Import the pling clustering of PLSDB into the PlasmidNet SQLite database.

pling (Frolova et al.) groups plasmids by the number of rearrangements and
indels separating them (DCJ-Indel distance).  The authors published their
clustering of PLSDB on Zenodo:

    Frolova D, Roberts L, Iqbal Z. "pling PLSDB clusters".
    https://doi.org/10.5281/zenodo.23336685  (CC-BY-4.0)

Two files are used:

    typing.tsv        plasmid <TAB> community_<n>_subcommunity_<m>
    hub_plasmids.csv  plasmids pling set aside as "hubs" (they link many
                      otherwise unrelated plasmids, so they get no community)

Usage:
    python import_pling.py              # download if needed, then import
    python import_pling.py --no-download  # use files already in data/raw/pling

Creates (or replaces) the table ``pling``:

    NUCCORE_ACC   accession, as in ``nuccore``
    community     integer, NULL for hubs
    subcommunity  integer, NULL for hubs
    pling_type    the original label, e.g. community_0_subcommunity_7133
    is_hub        1 for hub plasmids, else 0
"""

import csv
import os
import re
import sqlite3
import sys

import requests

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.path.join(BASE_DIR, "data", "plsdb.db")
PLING_DIR = os.path.join(BASE_DIR, "data", "raw", "pling")
ZENODO_FILES = "https://zenodo.org/records/23336685/files"
FILES = ("typing.tsv", "hub_plasmids.csv")

_TYPE_RE = re.compile(r"^community_(\d+)_subcommunity_(\d+)$")


def download(force=False):
    os.makedirs(PLING_DIR, exist_ok=True)
    for name in FILES:
        path = os.path.join(PLING_DIR, name)
        if os.path.exists(path) and not force:
            continue
        print(f"Downloading {name} ...")
        resp = requests.get(f"{ZENODO_FILES}/{name}", params={"download": "1"},
                            timeout=300)
        resp.raise_for_status()
        with open(path, "wb") as f:
            f.write(resp.content)


def read_rows():
    """Yield (accession, community, subcommunity, pling_type, is_hub)."""
    with open(os.path.join(PLING_DIR, "typing.tsv"), newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("plasmid") or "").strip()
            label = (row.get("type") or "").strip()
            m = _TYPE_RE.match(label)
            if not acc or not m:
                continue
            yield acc, int(m.group(1)), int(m.group(2)), label, 0

    hub_path = os.path.join(PLING_DIR, "hub_plasmids.csv")
    if os.path.exists(hub_path):
        with open(hub_path) as f:
            for line in f:
                acc = line.strip()
                if acc and acc != "hub_plasmids":
                    yield acc, None, None, "hub", 1


def import_pling(db_path=DB_PATH):
    rows = list(read_rows())
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    cur.execute("DROP TABLE IF EXISTS pling")
    cur.execute("""
        CREATE TABLE pling (
            NUCCORE_ACC  TEXT PRIMARY KEY,
            community    INTEGER,
            subcommunity INTEGER,
            pling_type   TEXT,
            is_hub       INTEGER NOT NULL DEFAULT 0
        )
    """)
    cur.executemany("INSERT OR REPLACE INTO pling VALUES (?, ?, ?, ?, ?)", rows)
    cur.execute("CREATE INDEX idx_pling_community ON pling(community)")
    cur.execute("CREATE INDEX idx_pling_sub ON pling(community, subcommunity)")
    conn.commit()

    total = cur.execute("SELECT COUNT(*) FROM pling").fetchone()[0]
    hubs = cur.execute("SELECT COUNT(*) FROM pling WHERE is_hub = 1").fetchone()[0]
    matched = cur.execute(
        "SELECT COUNT(*) FROM pling p JOIN nuccore n ON n.NUCCORE_ACC = p.NUCCORE_ACC"
    ).fetchone()[0]
    plsdb = cur.execute("SELECT COUNT(*) FROM nuccore").fetchone()[0]
    communities = cur.execute(
        "SELECT COUNT(DISTINCT community) FROM pling WHERE is_hub = 0").fetchone()[0]
    subcommunities = cur.execute(
        "SELECT COUNT(*) FROM (SELECT DISTINCT community, subcommunity "
        "FROM pling WHERE is_hub = 0)").fetchone()[0]
    conn.close()

    print(f"pling rows imported:   {total:,} ({hubs:,} hubs)")
    print(f"matched to nuccore:    {matched:,} of {plsdb:,} PLSDB plasmids")
    print(f"communities:           {communities:,}")
    print(f"subcommunities:        {subcommunities:,}")


if __name__ == "__main__":
    if "--no-download" not in sys.argv:
        download(force="--force" in sys.argv)
    import_pling()
