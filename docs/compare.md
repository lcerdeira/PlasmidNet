# Plasmid Comparison

**Viewer → Compare (BLASTn)** aligns 2 to 10 plasmids, every plasmid against
every other, and shows the result as a linear comparison, a circular ring plot
and a clustered homology matrix.

## How to use

1. Enter accessions, one per line:
   ```
   MH595534
   MH595533
   NC_011102.1
   ```
2. And/or upload FASTA or GenBank files (drag and drop, several at once).
   A multi-record file contributes one plasmid per record.
3. Click **Compare**.

Options under the button:

| Option | Effect |
|--------|--------|
| Order tracks by similarity / keep the order entered | Similar plasmids are placed next to each other (default), or the tracks follow your list. |
| Rotate circular plasmids to a common start | In the linear view, each circular plasmid is drawn from the base that lines it up with the plasmid above. |
| Uploaded FASTA files are complete circular plasmids | FASTA does not record topology. Tick this to let FASTA uploads be rotated too; leave it off for contigs. |

The first thing in the result is the BLAST status: how many alignments were
found between how many plasmid pairs, that BLASTn found nothing, or that BLAST+
is not installed on the server.

## Result tabs

### Linear

Easyfig-style figure. One track per plasmid; arrows are genes, coloured by
function (antimicrobial resistance, mobility, toxin–antitoxin, virulence,
biocide, heavy metal, other). Ribbons join the BLASTn matches of neighbouring
tracks: grey for matches on the same strand, orange for inverted ones, darker
with higher identity (≥99, 95–99, 90–95, 80–90, <80%).

Two automatic adjustments keep related plasmids readable, and both are listed
above the figure and next to the plasmid name:

- **Reverse complement.** A plasmid whose matches to the track above are mostly
  inverted is shown reverse-complemented.
- **Origin rotation.** Circular plasmids are deposited from an arbitrary first
  base. Each one is drawn from the base that puts most of its aligned sequence
  directly under its match on the track above. Linear plasmids are never
  rotated.

Hover text always gives positions in the original (deposited) sequence. Drag to
zoom, double-click to reset; the camera button saves an SVG.

### Circular

BRIG-style ring plot drawn with [pyCirclize](https://github.com/moshi4/pyCirclize).
The circle is the reference plasmid (genes on the outside, GC content below).
Each inner ring is one of the other plasmids and is filled where that plasmid
aligns to the reference, darker with higher identity. Choose another reference
from the drop-down; the plot is redrawn without re-running BLAST.

### Homology & clustering

- **Similarity** of two plasmids = share of both that aligns (aligned bases of
  both over their summed length) × identity of the aligned regions. Each
  position counts once, with its best match, so repeats such as IS copies do
  not lower the identity of two plasmids that are otherwise the same.
- A heat map of all pairs with an average-linkage dendrogram.
- Plasmids joined at ≥80% similarity share a cluster label (C1, C2, …).
- A table of every pair: similarity, identity, share of each plasmid aligned,
  number of alignments.
- For plasmids that are in PLSDB, their [pling](database.md#pling-communities)
  community and subcommunity.

### Alignments

The 200 longest BLASTn alignments (identity, length, coordinates, strand,
e-value, bit score). Sortable, filterable, exportable as CSV.

### CDS

Every CDS of every plasmid in one table (plasmid, gene, product, category,
start, end, strand, length). FASTA uploads have no annotation.

### Download

Each plasmid as FASTA or as GenBank with its CDS.

## From a pling subcommunity

Opening a PLSDB plasmid in **Viewer → Plasmid map** shows its pling community.
The button *Compare with members of this subcommunity* sends the plasmid and up
to nine other members, those closest to it in length, to this page.

## Method

```
blastn -task blastn -query all.fasta -subject all.fasta -evalue 1e-10 -max_hsps 500
```

One all-vs-all run; self-hits are discarded. The total input is limited to
6 Mb and the run to 7 minutes.

## Requirements

BLASTn (NCBI BLAST+) must be on the server's `PATH`, or its location given in
the `BLASTN_PATH` environment variable. Without it the page still shows the
genes of each plasmid, with a notice that no alignment could be computed.

- macOS: `brew install blast`
- Debian/Ubuntu: `apt install ncbi-blast+`
- Amazon Linux 2023: see `deploy/README.md` (NCBI binary tarball)
