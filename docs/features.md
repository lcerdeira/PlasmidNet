# Dashboard Features

PlasmidNet has nine tabs. The totals in the banner are read from the database
each time the page loads, so they follow the [NCBI sync](database.md#keeping-up-with-ncbi)
without a restart.

## Overview

Banner with the number of plasmids, split by source (PLSDB and the additional
NCBI plasmids) and, once the sync has run, the date of the last sync. A
collapsible "About PlasmidNet" section gives the project motivation.

Charts, one under the other:

- Topology (circular / linear) and data source (RefSeq / INSDC)
- Host kingdom
- Plasmid length distribution
- GC content distribution
- Sequencing platform (Illumina, PacBio, Oxford Nanopore, hybrid, …), once the
  platforms have been [imported](database.md#sequencing-platform)

## Taxonomy

Top 20 host genera, with a search by genus or species.

Clicking a genus bar, or searching, opens a detail panel for that taxon: the
number of plasmids and two charts built from those plasmids only, **plasmid
length** and **GC content**, in the same form as on the Overview tab.

A name that exists is matched exactly, so "Bacillus" counts the genus
*Bacillus* and not *Lactobacillus* or *Paenibacillus*, and the number equals
the bar of the chart. Any other text is matched as a part of the name ("Esch").

## AMR

Resistance annotations come from two sources with different vocabularies
(AMRFinderPlus classes in upper case, CARD ontology terms in lower case).
PlasmidNet harmonises them before counting (see
[Harmonised resistance classes](database.md#harmonised-resistance-classes)):
gene symbols that differ only in case or punctuation are merged, and each class
is mapped to one name.

Four charts, stacked:

1. **Antimicrobial resistance genes by drug class**
2. **Individual antimicrobial resistance gene frequency** (top genes, coloured
   by class)
3. **Biocide and QAC resistance genes**
4. **Heavy metal resistance genes** (mercury, copper, silver, arsenic,
   tellurium, …)

Antimicrobials, biocides and heavy metals are kept in separate charts because
they answer different questions and their counts are not comparable.

## Inc/MOB/IS

### Incompatibility groups and mobility
- Top 20 replicon types
- Predicted mobility: conjugative, mobilizable, non-mobilizable
- Relaxase types (MOBF, MOBP, MOBQ, MOBH, MOBC, MOBV)
- MPF types (MPF_F, MPF_T, MPF_I)

### IS elements and transposon families
- Most frequent IS families (IS26, IS3, IS5, IS110, Tn3, …)
- IS families by mobility type
- IS families by Inc group (heat map)

## Correlations

Computed over the PLSDB plasmids, which carry full typing:

1. **AMR drug class vs Inc groups and mobility**
2. **Heavy metal resistance** (mercury, arsenic, copper, silver, tellurium)
3. **Phage and mobile elements**
4. **pMLST distribution**
5. **Virulence factors**
6. **Toxin–antitoxin systems** (from PGAP annotations)
7. **QAC resistance**

## Geography

1. **Global plasmid map** by mobility: one dot for each sampling location and
   mobility class, larger where more plasmids come from. Records that name
   only a country share one point in that country. Hovering a dot gives the
   place, the number of plasmids and their most frequent replicons (for a
   single plasmid, its accession).
2. **Country comparison**: mobility and Inc distribution in the countries with
   the most plasmids
3. **Temporal spread animations**: all plasmids, a chosen Inc group or a
   mobility type, one dot per country
4. **Plasmid host and source**: human, animal, soil, water, food, environment,
   with heat maps of Inc groups and AMR by host

The country is read from the location text of the sample, which names it
either first ("China,changchun") or last (a street address ending in
"South Korea"); see [the location table](database.md#sample-locations). A few
locations name no country: an ocean, a bay, a research station. Their plasmids
are on the map and in the number of geolocated plasmids given under the
title, and are left out of the country comparison and of the animations. The
number of countries and territories under the title is counted from the data.

## Analytics

See [Analytics](analytics.md): UMAP clustering, [pling plasmid clusters](pling.md)
(PLSDB plasmids only), matched comparison, rarefaction,
XGBoost + SHAP, temporal trends, Simpson's paradox detector, AMR co-occurrence,
integrons and gene cassettes, co-mobilization, retro-mobilization routes,
blaKPC transposon context.

## API

Interactive explorer of the [REST API](api.md): choose an endpoint, type a
query, read the JSON.

## Viewer

The last tab holds three tools.

### Plasmid map

Enter an NCBI accession **or upload a GenBank file** (`.gb`, `.gbk`, `.gbff`).
Uploaded files are read in memory and are not stored.

- **Circular** and **Linear** maps of the same plasmid. Genes are coloured by
  function: antimicrobial resistance, mobility / conjugation, toxin–antitoxin,
  virulence, biocide (QAC), heavy metal, other CDS. The linear map adds a GC
  track and a range slider.
- PLSDB annotations with coordinates (AMRFinderPlus / CARD hits, MOB-suite
  markers) on their own ring or row, coloured by harmonised category.
- Typing (replicon, relaxase, MPF, predicted mobility, host range) for plasmids
  in the database.
- **Sequencing & assembly**: platform, the sequencing technology as the
  submitter wrote it, assembly method and coverage.
- **[pling](pling.md) cluster**: community and subcommunity of the plasmid, the
  other members of its subcommunity and a button that sends them to the
  comparison.
- **All CDS**: every CDS of the plasmid in a sortable, filterable table that
  exports to CSV.

### Compare (BLASTn)

All-vs-all BLASTn of 2 to 10 plasmids with a linear (Easyfig-style) view, a
circular (BRIG-style) view, a homology matrix with clustering, the alignment
table, the CDS table and downloads. See [Plasmid Comparison](compare.md).

### Sequence analysis

Scan a sequence (accession, FASTA or GenBank upload, or pasted text) for
restriction sites, cryptic promoters, vector signatures, IS elements and signs
of engineering. See [Sequence Analysis](seq-analysis.md).

## Export

Under the tabs, any table of the database (plasmids, typing, resistance genes,
pling clusters, …) can be downloaded as CSV.
