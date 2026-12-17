[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19478464.svg)](https://doi.org/10.5281/zenodo.19478464)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-blue.svg)](https://www.python.org/)
![PlasmidNet](assets/logo.png)

Interactive dashboard for exploring complete plasmids from [PLSDB 2025](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/) and [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/), each plasmid counted once and served from a local SQLite database.

The same plasmid often reaches the two sources more than once: as a RefSeq record and its INSDC original, or under an unrelated accession with the same sequence. Those copies are flagged, left out of the totals, the charts and the exports, and still open in the Viewer with a note naming the record counted in their place. See [What's New](https://plasmidnet.readthedocs.io/en/latest/whatsnew.html).

**Live**: [plasmidnet.org](https://plasmidnet.org) · **Documentation**: [plasmidnet.readthedocs.io](https://plasmidnet.readthedocs.io/en/latest/)

## Features

| Tab | What it shows |
|-----|---------------|
| **Overview** | Topology, data source, host kingdom, plasmid length, GC content and sequencing platform |
| **Taxonomy** | Top host genera; click a genus or search a species for its plasmids, their length and GC distributions |
| **AMR** | Resistance genes with harmonised classes (AMRFinderPlus + CARD), in separate charts for antimicrobials, biocides/QAC and heavy metals |
| **Inc/MOB/IS** | Replicon types, predicted mobility, relaxase and MPF types, IS and transposon families |
| **Correlations** | Resistance vs Inc group and mobility, heavy metals, phage, pMLST, virulence, toxin–antitoxin, QAC |
| **Geography** | Global map with one dot per sampling location, sized by the number of plasmids; country comparison, temporal spread, host and source |
| **Analytics** | UMAP, pling plasmid clusters (PLSDB plasmids only: bubble chart, host genera, table), matched comparisons, rarefaction, XGBoost + SHAP, temporal trends, integrons, co-mobilization, blaKPC context |
| **API** | Explorer for the REST API |
| **Viewer** | Plasmid map, comparison and sequence analysis (below) |

### Viewer

- **Plasmid map**: circular and linear maps of any NCBI accession or of an uploaded GenBank file, genes coloured by function, table of all CDS, typing, and the [pling](https://doi.org/10.5281/zenodo.23336685) community of the plasmid.
- **Compare (BLASTn)**: all-vs-all BLASTn of 2 to 10 plasmids (accessions, FASTA or GenBank). Linear Easyfig-style view with automatic orientation and origin rotation, circular BRIG-style view, homology matrix with clustering, alignment and CDS tables, FASTA/GenBank downloads.
- **Sequence analysis**: restriction sites, cryptic promoters, vector signatures, IS elements and signs of engineering.

## Quick start

```bash
pip install -r requirements.txt
python build_db.py       # downloads the PLSDB tables from Figshare, builds data/plsdb.db
python import_pling.py   # adds the pling clusters
python app.py            # http://localhost:8050
```

The comparison needs NCBI BLAST+ (`blastn`) on the `PATH`: `brew install blast` or `apt install ncbi-blast+`.

## Data

| Source | Use |
|--------|-----|
| [PLSDB 2025](https://doi.org/10.6084/m9.figshare.27252609.v2) (version 2024_05_31_v2) | Curated plasmids with typing, resistance genes, taxonomy, locations |
| [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/) | Complete plasmids beyond PLSDB (`ncbi_harvest.py`, `sync_ncbi.py`); GenBank records for the Viewer |
| [pling PLSDB clusters](https://doi.org/10.5281/zenodo.23336685) (Frolova, Roberts & Iqbal) | Community and subcommunity of each PLSDB plasmid |

`sync_ncbi.py` adds the plasmids NCBI released since its last run; a RefSeq record and its INSDC original count once. It is run by hand, or from the systemd timer in [`deploy/`](deploy/README.md) where that is wanted. A record it adds is compared by accession only, so a sequence already listed under an unrelated accession is found when the `curation/` pipeline is run again. See [Database](https://plasmidnet.readthedocs.io/en/latest/database.html).

## Deployment

PlasmidNet runs as a gunicorn service behind nginx on one Linux host. The systemd units (app, and a timer for the NCBI sync) and the steps are in [`deploy/`](deploy/README.md).

## Repository

| Path | Content |
|------|---------|
| `app.py` | Dash application: layout, figures, callbacks |
| `db.py`, `api.py` | Database queries and the REST API |
| `plasmid_compare.py` | BLASTn comparison, similarity, clustering, circular plot |
| `amr_harmonize.py` | Harmonisation of resistance classes and gene symbols |
| `seq_analysis.py` | Sequence analysis |
| `build_db.py`, `ncbi_harvest.py`, `sync_ncbi.py` | Building and updating the database |
| `import_pling.py`, `import_curation.py`, `import_mobsuite_results.py` | Loading the pling clusters, the curation results and the typing of the NCBI plasmids |
| `countries.py`, `fix_country.py` | Country names and the repair of the column in a database already built |
| `data_loader.py` | GenBank records fetched from NCBI for the Viewer |
| `curation/` | Offline pipeline: sequences, de-duplication, quality filters |
| `deploy/` | systemd units and deployment notes |
| `docs/` | Documentation (Read the Docs) |

## Tech stack

[Dash](https://dash.plotly.com/) + [Plotly](https://plotly.com/), SQLite, [pyCirclize](https://github.com/moshi4/pyCirclize), NCBI BLAST+, SciPy, scikit-learn, XGBoost, gunicorn.
