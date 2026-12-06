# Database

PlasmidNet uses a local SQLite database (`data/plsdb.db`) built from PLSDB and
NCBI data. Nothing is fetched at query time except the GenBank record of a
plasmid opened in the Viewer.

## Data sources

| Source | Content |
|--------|---------|
| [PLSDB 2025](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/) (version 2024_05_31_v2) | 72,556 curated plasmids with typing, resistance genes, taxonomy and sample metadata |
| [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/) | Complete plasmids that are not in PLSDB, added by `ncbi_harvest.py` and kept current by `sync_ncbi.py` |
| [pling PLSDB clusters](https://doi.org/10.5281/zenodo.23336685) | Community and subcommunity of each PLSDB plasmid |

The number of NCBI plasmids changes with every sync; the current totals are in
the banner of the dashboard and in `GET /api/stats`.

## Tables

| Table | Description |
|-------|-------------|
| `nuccore` | PLSDB plasmid metadata (accession, length, GC, topology, dates) |
| `taxonomy` | Host taxonomy (kingdom to strain) |
| `typing` | MOB typing (Inc groups, mobility, relaxase, MPF, pMLST) |
| `amr` | Resistance gene annotations (gene, class, positions) |
| `plasmidfinder` | PlasmidFinder typing results |
| `typing_markers` | MOB-suite markers with coordinates |
| `pgap_features` | PGAP annotations (toxin–antitoxin, phage, transposase) |
| `biosample_location` | Geographic locations with host category |
| `ncbi_extra` | NCBI plasmids that are not in PLSDB (metadata only) |
| `pling` | pling community and subcommunity per PLSDB plasmid |
| `sync_log` | One row per run of the NCBI sync |

## Building the database

```bash
python build_db.py       # downloads the PLSDB tables from Figshare and builds the database
python ncbi_harvest.py   # optional: harvest the complete plasmids NCBI has beyond PLSDB
python build_db.py       # rebuild with the NCBI data
python import_pling.py   # add the pling clusters
```

### Figshare files used

Downloaded from [doi:10.6084/m9.figshare.27252609.v2](https://doi.org/10.6084/m9.figshare.27252609.v2):

| File | Size | Content |
|------|------|---------|
| nuccore.csv | 16 MB | Plasmid metadata |
| typing.csv | 22 MB | MOB typing results |
| amr.tsv | 36 MB | Resistance annotations |
| taxonomy.csv | 2.3 MB | Host taxonomy |
| biosample.csv | 11 MB | Sample metadata and locations |
| plasmidfinder.csv | 15 MB | PlasmidFinder results |
| typing_markers.csv | 75 MB | MOB-suite markers |
| proteins.csv | 637 MB | PGAP annotations (filtered to toxin–antitoxin, phage and transposase genes) |

## pling communities

[pling](https://github.com/iqbal-lab-org/pling) groups plasmids by the number
of rearrangements and indels that separate them (DCJ-Indel distance), which
follows plasmid evolution more closely than sequence identity alone. Its
authors published the clustering of PLSDB:

> Frolova D, Roberts L, Iqbal Z. *pling PLSDB clusters*. Zenodo.
> [doi:10.5281/zenodo.23336685](https://doi.org/10.5281/zenodo.23336685) (CC-BY-4.0)

`import_pling.py` downloads two files of that record (3 MB) into
`data/raw/pling/` and creates the `pling` table:

| Column | Content |
|--------|---------|
| `NUCCORE_ACC` | Accession, as in `nuccore` |
| `community` | Community number; `NULL` for hubs |
| `subcommunity` | Subcommunity number within the community; `NULL` for hubs |
| `pling_type` | Original label, e.g. `community_0_subcommunity_6169` |
| `is_hub` | 1 for hub plasmids |

- **Communities** are broad: plasmids linked, directly or through others, by
  shared sequence. One community holds about 70% of the typed plasmids and
  spans several bacterial orders, so a shared community says little by itself.
- **Subcommunities** are the practical unit: plasmids a few rearrangements
  apart. Most are small (three in four hold a single plasmid; the largest
  holds about 1,800).
- **Hubs** are plasmids close to many plasmids that are otherwise unrelated to
  each other. pling sets them aside, so they have no community.
- PLSDB plasmids absent from the pling files have no assignment.

Where it shows: Viewer → Plasmid map (cluster card and "compare with members"),
Viewer → Compare (badges and homology tab), the `pling` CSV export and the
[`/api/pling`](api.md) endpoints. Run `python import_pling.py --force` when the
Zenodo record is updated.

## Harmonised resistance classes

The `amr` table mixes two vocabularies:

| | AMRFinderPlus | CARD |
|---|---|---|
| Class | `BETA-LACTAM`, `AMINOGLYCOSIDE/QUINOLONE` | `carbapenem; penam`, `aminoglycoside antibiotic` |
| Gene | `blaTEM-1`, `mph(A)` | `TEM-1`, `mphA` |

Counted as they are, one drug class appears as several bars. `amr_harmonize.py`
maps every raw class onto one vocabulary (for example penam, cephalosporin,
carbapenem and monobactam all become *Beta-lactam*), gives the two spellings of
a gene one key, and files each class under one of three categories:

- **Antimicrobial**: beta-lactam, aminoglycoside, tetracycline, …
- **Biocide**: quaternary ammonium compounds (QAC), disinfectants and antiseptics
- **Heavy metal**: mercury, copper, silver, arsenic, tellurium, …

The raw values stay untouched in the database; harmonisation is applied when
the charts are computed. Rows without a class (virulence and stress genes
reported by AMRFinderPlus) are left out of the resistance charts.

## Keeping up with NCBI

`sync_ncbi.py` asks NCBI for the complete plasmids released or modified since
its last successful run and inserts the ones PlasmidNet does not hold into
`ncbi_extra`.

```bash
python sync_ncbi.py              # since the last run (first run: 30 days)
python sync_ncbi.py --days 90    # fixed look-back
python sync_ncbi.py --dry-run    # report without writing
```

- A RefSeq record and the INSDC record it was made from (`NZ_CP000001.1` and
  `CP000001.1`) are the same plasmid and are counted once.
- Each run re-reads the three days before the previous run, because NCBI
  indexes some records late.
- Each run is one short transaction, safe while the dashboard is serving, and
  is recorded in `sync_log` (time, first day searched, records found, records
  added, status).
- The banner of the dashboard reads the totals and the date of the last sync
  on every page load. The charts are computed when the app starts; restart the
  service to bring them up to date.
- New plasmids arrive with NCBI metadata only (accession, length, topology,
  organism, dates). Typing and resistance genes need the annotation pipeline.

In production a systemd timer runs the sync every 6 hours; see
[Deployment](deployment.md#sync-with-ncbi).

## Updating to a new PLSDB release

1. Run `python build_db.py` (downloads the new tables into `data/raw/`)
2. Run `python ncbi_harvest.py` and `python build_db.py` again
3. Run `python import_pling.py --force`
4. Delete `data/correlations_cache.json` so that the correlations are recomputed

## Size

- SQLite file: about 500 MB with the NCBI plasmids and the PGAP annotations
- The app holds its pre-computed charts in memory; a server with 4 GB of RAM is
  enough
