# What's New

The changes of the December 2026 version of the dashboard, with a link to the
page that describes each one.

## Every plasmid is counted once

PlasmidNet combines PLSDB with plasmids taken from NCBI, and the same plasmid
often reaches it more than once. The banner now gives the number of distinct
plasmids, split by source, and says how many NCBI records are not counted.

**Not counted** (all of them NCBI records; nothing is deleted, see below):

| An NCBI record that is | Which record stays |
|---|---|
| the RefSeq or INSDC copy of a PLSDB plasmid (`NZ_CP000001.1` and `CP000001.1` are one plasmid) | the PLSDB one |
| the same sequence as a PLSDB plasmid, under an unrelated accession | the PLSDB one |
| the RefSeq or INSDC copy of another NCBI record | the RefSeq one |
| the same sequence as another NCBI record | RefSeq first, then the highest version, then alphabetical order |

"The same sequence" is an exact comparison made for circular molecules: the
sequence is identical, its reverse complement, the same circle written from
another start position, or both. There is no identity threshold: one different
base makes two plasmids.

**Still counted:**

- Records of PLSDB that share their sequence with another PLSDB record, mostly
  one plasmid found in several isolates. PLSDB is shown as it is published.
- Plasmids that are nearly identical, or one contained in the other.
- Records that fail the quality filters of the
  [curation pipeline](database.md#curation-pipeline). The pipeline reports
  them; the dashboard does not apply them.

A record that is not counted is left out of the totals, the charts and the CSV
export, but it still opens in the Viewer, with a note naming the record that
is counted in its place. The Viewer also accepts either accession of a pair:
`CP031107.1` opens the data held for `NZ_CP031107.1`.

Records added later by the [NCBI sync](database.md#keeping-up-with-ncbi) are
checked by accession only. A new record with the sequence of a plasmid already
listed is found when the curation pipeline is run again.

The same rule now applies to what is counted *about* a plasmid. The
resistance annotations of a record set aside as a copy describe a plasmid
already listed, so the charts that read them counted it twice. The AMR tab,
the harmonised vocabulary behind it, the class 1 integron counts, the gene
co-occurrence heatmap, the blaKPC section and the totals of `GET /api/stats`
now count each plasmid once. The figures in those charts are therefore lower
than in earlier versions, and the ones in the pages here that quote a count
were read again.

Details: [One plasmid, two accessions](database.md#one-plasmid-two-accessions).

## pling plasmid clusters

The published [pling](pling.md) clustering of PLSDB is part of the dashboard:
a card in the Viewer with the community and subcommunity of a plasmid and the
other members of its group, one click to compare them, the group of each
plasmid in a comparison, three API endpoints, and a section of the Analytics
tab with a coverage bar, a bubble chart of the subcommunities, the largest
subcommunities by host genus and a table. The clusters exist for PLSDB
plasmids only, and the dashboard says so wherever they are shown.

Details: [pling Plasmid Clusters](pling.md).

## Viewer: three tools in one tab

- **Plasmid map**: circular and linear maps of an accession or an uploaded
  GenBank file, with typing, sequencing and assembly, the pling cluster and a
  table of every CDS.
- **Compare (BLASTn)**: 2 to 10 plasmids aligned all against all, as a linear
  view, a circular view, a homology matrix with clustering and tables.
- **Sequence analysis**: restriction sites, promoters, vector signatures, IS
  elements and signs of engineering.

Details: [Dashboard Features](features.md#viewer),
[Plasmid Comparison](compare.md), [Sequence Analysis](seq-analysis.md).

## Harmonised resistance classes

Drug classes and gene symbols written in several ways are brought to one
spelling, so a class is one bar and not several. Metals and biocides are kept
apart from antimicrobials.

Details: [Harmonised resistance classes](database.md#harmonised-resistance-classes).

## Sequencing platform

Each plasmid shows the platform it was sequenced on, the technology as the
submitter wrote it, the assembly method and the coverage, and the Overview has
a chart of the platforms.

Details: [Sequencing platform](database.md#sequencing-platform).

## Topology read from NCBI

The plasmids taken from NCBI carry the topology NCBI records for them, where
an earlier harvest held "linear" for nearly all of them.

## Sync with NCBI

`sync_ncbi.py` adds the complete plasmids that NCBI released or changed since
its last run, and can run from a systemd timer.

Details: [Keeping up with NCBI](database.md#keeping-up-with-ncbi).

## Curation pipeline

The `curation/` folder holds the pipeline that compares PLSDB with the NCBI
set on the sequences, finds the duplicates used above, reads the sequencing
platforms and applies the quality filters of the pATLAS and PLSDB papers.

Details: [Curation pipeline](database.md#curation-pipeline).

## Geography: one dot per location

The global map draws one dot for each sampling location and mobility class,
sized by the number of plasmids, in place of one dot per plasmid. Thousands of
plasmids share the coordinates of a country or a city and were drawn on top of
each other; the number of plasmids at a place is now visible and the hover text
gives the place, the count and the most frequent replicons.

Details: [Dashboard Features](features.md#geography).

## The country of a sample read correctly

The location of a sample is written in two ways, and the country sits at
opposite ends: `China,changchun` begins with it, a geocoded address ends with
it. The country used to be taken from the front in both cases, so streets,
buildings and hospitals were stored as countries, and the charts by country
showed them. The country is now read from whichever end names one, against the
INSDC list of country names; a location that names none leaves the field
empty and nothing is guessed from the coordinates. A plasmid without a country
keeps its coordinates and stays on the map.

Details: [Sample locations](database.md#sample-locations). A database built
before this needs `fix_country.py --apply` once.

## Faster pages

- The tabs are built when the app starts and kept until the database changes,
  where they were built again on every visit.
- The global map and the UMAP charts send far less data.
- nginx compresses what it sends, and the logo is a small file.

Details: [Deployment](deployment.md#nginx).

## No visitor logs

The site keeps no record of who visits it: gunicorn writes no access log and
nginx is set not to write one.

Details: [Deployment](deployment.md#production-one-linux-host-with-systemd).
