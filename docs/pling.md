# pling Plasmid Clusters

[pling](https://github.com/iqbal-lab-org/pling) groups plasmids by the number
of rearrangements and indels that separate them (DCJ-Indel distance). Two
plasmids of one group have nearly the same structure, which follows plasmid
evolution more closely than sequence identity alone. PlasmidNet shows the
clustering of PLSDB that the authors of pling published:

> Frolova D, Roberts L, Iqbal Z. *pling PLSDB clusters*. Zenodo.
> [doi:10.5281/zenodo.23336685](https://doi.org/10.5281/zenodo.23336685) (CC-BY-4.0)

This page brings together everything PlasmidNet does with it. The details of
each part are on the pages linked below.

## Scope: PLSDB plasmids only

The clusters were computed for PLSDB. **The plasmids PlasmidNet takes from
NCBI were not clustered**, so they have no pling assignment and appear in none
of the pling charts, tables or exports. The dashboard says so wherever pling is
shown, and the first card of the Analytics section shows how many plasmids
that leaves out.

PlasmidNet reads the published assignments. It does not run pling, so a plasmid
added from NCBI stays without a cluster until the authors publish a new
clustering that includes it.

## What an assignment means

| Term | Meaning |
|------|---------|
| **Community** | Plasmids linked, directly or through other plasmids, by shared sequence. Communities are broad: one of them holds most of the clustered plasmids and spans several bacterial orders, so sharing a community says little by itself. |
| **Subcommunity** | Plasmids a few rearrangements apart, within one community. This is the practical unit, and the one the dashboard uses. Most subcommunities are small; three in four hold a single plasmid. |
| **Hub** | A plasmid close to many plasmids that are otherwise unrelated to each other. pling sets hubs aside, so a hub has no community. |
| **No assignment** | A PLSDB plasmid absent from the pling files, or any plasmid taken from NCBI. |

A subcommunity is written `community/subcommunity`, for example `0/6169`.
The current numbers of clustered plasmids, hubs, communities and
subcommunities are returned by
[`/api/pling/stats`](https://plasmidnet.org/api/pling/stats).

## Where pling appears in the dashboard

### Analytics → pling Plasmid Clusters

Four views of the subcommunities, described in
[Statistical Analytics](analytics.md#pling-plasmid-clusters):

1. **What pling covers**: two bars on one scale, PLSDB split into plasmids in
   a subcommunity, hubs and plasmids without an assignment, and NCBI shown as
   not clustered.
2. **Subcommunities at a glance**: a bubble chart with one bubble per
   subcommunity of 20 or more plasmids. Area is the number of plasmids,
   position is the median length and the share of plasmids with an
   antimicrobial resistance gene, colour is the predominant mobility class.
3. **Largest subcommunities and their hosts**: the 25 largest as ranked bars,
   split by host genus. A bar of several colours is a plasmid found across
   genera.
4. **Table** of every subcommunity with 20 or more plasmids, sortable,
   filterable and exportable as CSV.

### Viewer → Plasmid map

Opening a PLSDB plasmid shows a **pling cluster** card: its community and
subcommunity, the size of both, and the other members of the subcommunity.
The button *Compare with members of this subcommunity* sends the plasmid and
up to nine other members, those closest to it in length, to the comparison.
See [Dashboard Features](features.md#viewer).

### Viewer → Compare (BLASTn)

Each plasmid of a comparison that is in PLSDB carries its
`community/subcommunity`, so it is visible at once whether the plasmids being
aligned belong to one group. See
[Plasmid Comparison](compare.md#from-a-pling-subcommunity).

### Export and API

- **Export** (under the tabs): the `pling` table as CSV.
- **REST API**, documented in [REST API](api.md):

```bash
# community and subcommunity of one plasmid, with the size of both
curl https://plasmidnet.org/api/pling/NZ_CP031107.1

# the plasmids of one subcommunity
curl "https://plasmidnet.org/api/pling?community=0&subcommunity=6169"

# summary of the clustering and the DOI of the source
curl https://plasmidnet.org/api/pling/stats
```

`/api/plasmid/<accession>` also returns the assignment in its `pling` field,
which is `null` for a plasmid without one.

## Why a plasmid has no cluster

The pling card of the Viewer says which of these applies:

- The plasmid comes from NCBI and not from PLSDB (see the scope above). The
  same holds for an uploaded file whose accession is not in PLSDB.
- It is a hub. The API returns `"is_hub": 1` for it.
- It is a PLSDB plasmid that the pling files do not list.

## Loading and updating the clusters

```bash
python import_pling.py            # downloads two files (3 MB) and builds the table
python import_pling.py --force    # again, after the Zenodo record is updated
```

The table and its columns are described in
[Database](database.md#pling-communities).
