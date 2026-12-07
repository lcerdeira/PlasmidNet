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
| `biosample_location` | Sample locations: coordinates, country and host category ([details](#sample-locations)) |
| `ncbi_extra` | NCBI plasmids that are not in PLSDB (metadata only) |
| `pling` | pling community and subcommunity per PLSDB plasmid |
| `sync_log` | One row per run of the NCBI sync |
| `ncbi_redundant` | NCBI records that are a plasmid already listed: the RefSeq/INSDC copy of another record, or the same sequence as a PLSDB plasmid (optional, see below) |
| `curation` | Outcome of the curation pipeline per record (optional, see below) |
| `seq_platform` | Sequencing platform, assembly method and coverage per record (optional, see below) |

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
- The plasmids PlasmidNet takes from NCBI are not in the pling files either:
  the clusters were computed for PLSDB only. The dashboard says so wherever
  pling is shown.

Where it shows: Analytics → pling Plasmid Clusters (coverage, a bubble chart of
the subcommunities, the largest subcommunities by host genus, and a table), Viewer → Plasmid map (cluster card
and "compare with members"), Viewer → Compare (badges and homology tab), the
`pling` CSV export and the [`/api/pling`](api.md) endpoints. Run
`python import_pling.py --force` when the Zenodo record is updated.

## Sample locations

`biosample_location` holds one row per BioSample that PLSDB could place on
the map:

| Column | Content |
|--------|---------|
| `BIOSAMPLE_UID` | BioSample, as in `nuccore` |
| `lat`, `lng` | Coordinates given by PLSDB |
| `location_raw` | Location text given by PLSDB (`LOCATION_name`), unchanged |
| `country` | Country or territory read from `location_raw`; empty when the text names none |
| `ecosystem` | Ecosystem tags given by PLSDB |
| `host_category` | Human, Animal, Soil, Water, Food, Environment or Other |

`location_raw` comes in two shapes, and the country sits at opposite ends:

| Shape | Example | Country |
|---|---|---|
| INSDC style | `China,changchun` · `Switzerland,Kanton Zug` · `USA` | first element |
| Geocoded address | `은계보로, Yusan-ri, Icheon-si, 17391, South Korea` | last element |

`countries.py` holds the list of country names (the INSDC country list, with
the short forms USA, South Korea, Russia, Vietnam and Czechia) and their
variants ("United States", "Viet Nam", "Korea", "Czech Republic", …). The
first element is taken when it is a country, otherwise the last element when
that is one. When neither is, `country` stays empty; nothing is guessed from
the coordinates.

- A territory that INSDC lists on its own (Hong Kong, Puerto Rico, Greenland,
  Svalbard, Reunion, …) is kept as such when the text names it as the country.
  A street address in Hong Kong ends in "Hong Kong, China" and counts as
  China.
- Oceans and seas are not countries; neither is a country that no longer
  exists and has more than one successor (Czechoslovakia).
- A row without a country keeps its coordinates: the plasmid is on the global
  map and in the `geography` CSV export, and is left out of the charts by
  country.

`build_db.py` applies this when it loads `biosample.csv`. A database built
before it did stores streets, buildings and hospitals as countries ("NH38",
"Guggenheim Pavilion"); `fix_country.py` recomputes the column in place:

```bash
python fix_country.py            # report: before and after, texts without a country
python fix_country.py --apply    # write, then restart the app
python fix_country.py --restore data/country_before_fix.csv   # undo
```

Only `country` is written. The report lists every text that names no country
and every text whose two ends name different countries ("USA,Georgia"), so
that both can be read after a new PLSDB release.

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
  on every page load. The tabs are built again when the database changes, so
  what a tab reads while it is built (the Sequencing Platform chart, the pling
  coverage) follows at once. The heavy charts are computed when the app
  starts; restart the service to bring them up to date.
- A new record is compared with the records already held by its accession,
  not by its sequence. A plasmid that NCBI lists again under an unrelated
  accession is found when the [curation pipeline](#curation-pipeline) is run
  again and its duplicates are imported.
- A run that could not read every record NCBI announced is logged as failed
  and the next run covers the same days again.
- New plasmids arrive with NCBI metadata only (accession, length, topology,
  organism, dates). Typing and resistance genes need the annotation pipeline.
- Topology is the value NCBI records, and is empty when NCBI has none (some
  records from before 2000). A database harvested with an earlier version of
  `ncbi_harvest.py` holds "linear" for nearly every NCBI record;
  `python sync_ncbi.py --refresh-topology` reads the values again (about 20
  minutes).

A systemd timer can run the sync every 6 hours; see
[Deployment](deployment.md#sync-with-ncbi).

## One plasmid, two accessions

RefSeq re-issues INSDC (GenBank/ENA/DDBJ) records under its own accessions:
`CP031107.1` becomes `NZ_CP031107.1`, and older records get an `NC_` number.
Both copies answer a search for "complete plasmid" at NCBI, and PLSDB keeps
mostly the RefSeq copy. Counting accessions therefore counts many plasmids
twice.

PlasmidNet treats the two copies as one plasmid:

- `ncbi_harvest.py` and `sync_ncbi.py` skip a record whose `NZ_` twin (or INSDC
  original) is already held.
- `import_curation.py --overlap` flags the copies that are already in
  `ncbi_extra`, including the `NC_` records, which can only be matched through
  the twin that PLSDB itself declares. Flagged records are listed in
  `ncbi_redundant` with the record they duplicate. Nothing is deleted; they
  are left out of the totals and of the CSV export, and the banner says how
  many records are not counted.
- The Viewer accepts either accession: opening `CP031107.1` shows the typing,
  resistance and pling data PLSDB holds for `NZ_CP031107.1`.
- `import_curation.py --duplicates` adds what the accessions cannot show: the
  NCBI records that carry a sequence already counted under an unrelated
  accession. They come from step 07 of the curation pipeline below, which
  compares the sequences: identical, or the same circular molecule written
  from another start position or on the other strand. Two kinds are flagged
  (`twin_set` in `ncbi_redundant`):
  - `plsdb_sequence`: the sequence of a PLSDB plasmid. In the Viewer such a
    record opens as an NCBI record with a note naming the PLSDB plasmid it
    equals; the PLSDB typing is not shown for it, because host and sample
    belong to the other record.
  - `ncbi_sequence`: the sequence of another NCBI record. One record is kept
    per sequence: the RefSeq one, then the highest version, which is the rule
    of the pipeline. The others open in the Viewer with a note naming it.

  With both imports no sequence is counted twice between PLSDB and NCBI, or
  within the NCBI records. PLSDB itself is counted as it is published, and it
  does list the same sequence under several records, mostly the same plasmid
  found in different isolates (the figures are in `curation/README.md`).

```bash
W=/tmp/plasmidnet_cur
python curation/01_download_plsdb.py --out-dir $W/01_plsdb --skip-fasta    # PLSDB record table, 17 MB
python curation/00_accession_overlap_from_db.py --out-dir $W/00_db \
    --plsdb-nuccore-csv $W/01_plsdb/nuccore.csv
python import_curation.py --overlap $W/00_db/db_records.tsv
# after the curation pipeline has run (WORK is its work directory):
python import_curation.py --duplicates WORK/07_containment/ncbi_vs_plsdb.tsv
python import_curation.py --clear      # back to the raw counts
```

`--overlap` rebuilds the table, so give `--duplicates` again (or both in
one command) whenever it is run.

Step 00 reads the database only (no sequences) and writes a report next to
its output; the report of the run on the current database is kept in
`curation/reports/accession_overlap_report.md`. The pairs it finds are claims
based on accession strings. For a small share of them (fewer than 1 in 300)
the INSDC record held is not the version the RefSeq record was made from;
`ncbi_redundant.same_version` marks those, and only the sequences can tell
whether they still match. That is one of the things the pipeline
below checks.

## Curation pipeline

Matching accessions cannot find the same sequence deposited twice under
unrelated accessions, a plasmid contained in a longer record, or records that
are not complete plasmids at all. The `curation/` folder holds a pipeline that
works on the sequences themselves and is meant for a cluster or a large
machine (about 50 GB of disk):

| Step | What it does |
|------|--------------|
| 00 | Accession-level overlap between PLSDB and the NCBI set (above) |
| 01 | Download the PLSDB sequences and record table from Figshare |
| 02 | NCBI metadata of every record (title, topology, completeness, status, assembly data), without the sequences |
| 03 | Download the FASTA of the NCBI set |
| 04 | Match RefSeq/INSDC twins and versions across the two sets, using the metadata |
| 05 | One sequence store, with a fingerprint of each sequence that does not depend on strand or on where a circular sequence starts |
| 06 | Group duplicates: the same sequence, its reverse complement, or a rotation of either. Exact matches only, so near-identical plasmids stay separate |
| 07 | Report whether each PLSDB plasmid is found in the NCBI set, by accession and by sequence |
| 08 | Sequencing platform of each record, from the assembly data in its GenBank record |
| 09 | Quality filters taken from the PLSDB and pATLAS papers (title terms for genes and partial records, completeness, bacteria or archaea, length range) and records suppressed or replaced at the source |
| 10 | The curated, non-redundant collection: FASTA, one table with the outcome and reason for every record, and a summary |

By default one record is kept per duplicate group, the PLSDB one when there is
one, and the quality filters remove only records that are not in PLSDB (PLSDB
records already passed its own curation). Both choices are options of the
pipeline; `curation/README.md` lists every filter with its source.

`curation/run_all.sh` runs the steps on any machine and `curation/slurm/` holds
job scripts to adapt to a cluster. Every step can be restarted. The whole
pipeline takes under three hours and about 26 GB of disk on a laptop, nearly
all of it the two downloads; the reports of the last full run are in
`curation/reports/`. The result is loaded with:

```bash
python import_curation.py --curated WORK/10_final/curated_records.tsv
```

which fills the `curation` table (kept or removed, the reason, the
representative of a duplicate group, the sequencing platform). NCBI records
the pipeline removed are then left out of the NCBI total in the same way as
the flagged copies. PLSDB records are always counted as PLSDB publishes them,
whatever the pipeline says about them.

## Sequencing platform

Step 08 of the pipeline reads the platform from the assembly data of each
GenBank record (the *Sequencing Technology*, *Assembly Method* and *Genome
Coverage* lines of its structured comment). It needs the metadata of step 02
but no sequences, so it can be loaded before the rest of the pipeline has run:

```bash
cd curation
WORKDIR=/scratch/plasmidnet_curation ./run_all.sh 00 02 08    # about 1.5 h, 0.2 GB
cd ..
python import_curation.py --platform /scratch/plasmidnet_curation/08_platform/platform.tsv
```

The free text of the submitter is kept as it is and also filed under one
category: Illumina, PacBio, Oxford Nanopore, Sanger, 454, Ion Torrent, *hybrid*
(two or more platforms), *other* (a platform outside those six, or text that
names none) or *unknown* (the record does not say: nearly every record
deposited before 2011, about one in ten since 2015). `platform_raw_values.tsv`,
next to `platform.tsv`, lists every distinct text with the category it
received; the rules, which allow for the misspellings found in the records, are
in `curation/curlib.py` and tested by `curation/tests/test_platform.py`.

Where it shows: the Sequencing Platform chart of the Overview tab, the
"Sequencing & assembly" block of Viewer → Plasmid map, the `sequencing` field
of [`/api/plasmid`](api.md) and the Sequencing Platform CSV export. A plasmid
added by the NCBI sync after the import is listed as "not read" until the
steps are run again, and so is a record NCBI no longer returns (withdrawn or
suppressed since it was collected).

## Updating to a new PLSDB release

1. Run `python build_db.py` (downloads the new tables into `data/raw/`)
2. Run `python ncbi_harvest.py` and `python build_db.py` again
3. Run `python import_pling.py --force`
4. Delete `data/correlations_cache.json` so that the correlations are recomputed

## Size

- SQLite file: about 500 MB with the NCBI plasmids and the PGAP annotations
- The app holds its pre-computed charts in memory; a server with 4 GB of RAM is
  enough
