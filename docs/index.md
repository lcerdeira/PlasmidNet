# PlasmidNet Documentation

**PlasmidNet** is an interactive dashboard for exploring complete plasmids from [PLSDB 2025](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/) and [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/), each plasmid counted once. It covers antimicrobial resistance, plasmid mobility, [pling plasmid clusters](pling.md), geographic distribution, plasmid comparison and sequence analysis.

New in this version: duplicates between and within the sources are no longer counted, pling clusters, a Viewer with plasmid map, comparison and sequence analysis, harmonised resistance classes, the sequencing platform of each plasmid, and faster pages. See [What's New](whatsnew.md).

**Live Dashboard**: [plasmidnet.org](https://plasmidnet.org/)

**Source Code**: [github.com/lcerdeira/plasmidnet](https://github.com/lcerdeira/plasmidnet)

## Quick Start

```bash
pip install -r requirements.txt
python build_db.py    # downloads PLSDB data from Figshare, builds SQLite DB
python app.py         # open http://localhost:8050
```

## Contents

```{toctree}
:maxdepth: 2

whatsnew
features
api
seq-analysis
compare
analytics
pling
database
deployment
```
