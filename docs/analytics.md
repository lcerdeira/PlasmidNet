# Statistical Analytics

The Analytics tab provides confound decomposition to answer: **are regional differences in plasmid mobility biological or sampling bias?**

## pling Plasmid Clusters

**Question**: Which groups of structurally similar plasmids are the most common, what kind of plasmids are they, and in which hosts are they found?

**Scope**: [pling](database.md#pling-communities) clusters exist for PLSDB plasmids only. The plasmids PlasmidNet takes from NCBI were not clustered and are not part of this section; the first card says how many they are.

**What pling covers**: two bars on one scale. The PLSDB bar is split into plasmids in a subcommunity, hub plasmids (which pling sets aside) and plasmids without an assignment; the NCBI bar is grey throughout.

**Subcommunities at a glance**: a bubble chart with one bubble for every subcommunity of 20 or more plasmids. The area of a bubble is its number of plasmids. Its position gives the median length of the plasmids (horizontal, log scale) and the share of them that carry an antimicrobial resistance gene (vertical). Its colour is the mobility class most of them have: conjugative, mobilizable or non-mobilizable. The largest groups are named by their most frequent replicon, each replicon once and only where the name has room; pointing at a bubble gives its community/subcommunity, replicon, number of plasmids, species and number of host genera. Read it as a map: long, conjugative plasmids that nearly always carry resistance genes sit at the top right, small mobilizable plasmids with few resistance genes at the bottom left.

**Largest subcommunities and their hosts**: the 25 largest subcommunities as ranked bars, each named `community/subcommunity` with its most frequent replicon and split by host genus. The seven genera with the most clustered plasmids have a colour each, the others share a grey. A bar of several colours is a plasmid found across genera. Hovering a bar shows the most frequent species, replicon and mobility class with their share, the share of plasmids with an antimicrobial resistance gene (metals and biocides are not counted) and the median length.

**Table**: the figures behind both charts for every subcommunity with 20 or more plasmids, sortable, filterable and exportable as CSV. The members of a subcommunity are listed in the Viewer and by [`/api/pling`](api.md).

## 1. Matched Comparison

**Question**: Do mobility differences persist when comparing the same species across countries?

**Method**: Heatmap of conjugative % for each (species, country) pair. Green = more conjugative, red = less.

**Key finding**: *Escherichia* in China is 53% conjugative vs 35% in Germany — the effect persists within the same species, suggesting a real biological or sampling-context difference.

## 2. Rarefaction Analysis

**Question**: Are mobility differences artifacts of sample size?

**Method**: Each country subsampled to equal n (50 to 2000), bootstrapped 50 times. Error bars show standard deviation.

**Interpretation**: If curves for different countries converge at the same value → differences are noise. If they stabilize at different values → differences are real.

## 3. XGBoost + SHAP

**Question**: What features best predict mobility?

**Method**: XGBoost classifier trained on the geolocated plasmids whose location names a country. Features: country, genus, host source, year, length, GC%, Inc groups.

**Results**: about 82% accuracy (the chart gives the current figure). SHAP values show feature importance.

If "Country" ranks high after controlling for species, host source, and year → regional differences are independent.

## 4. Temporal Trends

**Question**: Are AMR genes and Inc groups increasing or declining over time?

**Method**: Line charts showing % prevalence per year (2010-2024), normalized by total plasmids submitted that year.

## 5. Simpson's Paradox Detector

**Question**: Does the overall mobility trend for an Inc group reverse when stratified by species?

**Method**: For each Inc group with >50 plasmids, compare overall conjugative % to per-species conjugative %. Flag cases with >20 percentage point divergence.

**Finding**: No true paradoxes detected — regional mobility differences are consistent across species.

## 6. AMR Co-occurrence Network

**Question**: Which resistance genes travel together?

**Method**: Heatmap of pairwise gene co-occurrence on the same plasmid (minimum 100 co-occurrences), counted on the plasmids the platform counts. Reveals multi-drug resistance cassettes.

**Finding**: the strongest pair is qacEdelta1 + sul1, the 3' conserved segment of class 1 integrons, followed by the aminoglycoside-sulfonamide block aph(3'')-Ib + aph(6)-Id + sul2.

## 7. Integron & Gene Cassette Analysis

**Question**: What gene cassettes are carried by class 1 integrons?

**Method**: Identify plasmids with qacEdelta1 + sul1 (class 1 integron 3' conserved segment). Map all genes within 5 kb of qacEdelta1.

**Finding**: the heading of the section gives the number of plasmids carrying a class 1 integron, counted live. Top cassettes: sul1, aadA2, dfrA12, arr-3, aac(6')-Ib-cr5, aadA5. Of those with replicon typing, 74% are conjugative.

## 8. Co-mobilization Analysis

**Question**: Which mobilizable plasmids are likely co-transferred with conjugative plasmids?

**Findings**:
- **45%** of mobilizable plasmids share a host with a conjugative plasmid
- IncFII conjugative plasmids most frequently carry ColRNAI mobilizable plasmids
- ML predictor (77% accuracy) identifies relaxase type as the strongest predictor of co-mobilization

### Relaxase x T4SS Compatibility

Heatmap of observed co-location vs literature-known compatibility:
- MOBF → MPF_F (known)
- MOBP → MPF_T, MPF_F (known)
- MOBC → MPF_F (885 co-occurrences, **not in standard rules** — potential novel pathway)

## 9. Retro-mobilization & HGT Routes

**Question**: How can non-mobilizable plasmids spread horizontally?

**Method**: For each of the 28,816 non-mobilizable plasmids, check whether they share a bacterial host (same BioSample) with conjugative or mobilizable plasmids, and assess alternative transfer routes.

**Key findings**:
- **Retro-mobilization**: 9,555 (33%) share a host with a conjugative plasmid — the conjugative T4SS can pull non-mobilizable DNA back into the donor cell (reverse transfer)
- **Mobilizable relay**: 10,736 (37%) have a mobilizable partner that could relay transfer
- **Transduction**: 8,585 (30%) are small enough (<10 kb) to fit in phage capsids
- **AMR at risk**: 2,226 non-mobilizable plasmids carry AMR genes AND have a conjugative partner — direct retro-mobilization risk for resistance dissemination

**Conjugative partners**: IncFIB/FII, IncL/M, IncI-gamma/K1, IncN are the most frequent "helper" plasmids co-existing with non-mobilizable ones.

## 10. blaKPC Transposon Context

**Question**: What genetic elements carry blaKPC, and are NTEKPC elements true transposons?

**Method**: Map the genes within 5 kb of blaKPC on every plasmid that carries it, and cross-reference with Inc groups and mobility. The heading of the section gives the number of such plasmids, counted live.

**Key findings**:
- TEM beta-lactamases are the most frequent genes near blaKPC, then blaCTX-M-65 — part of the NTEKPC-IId structure
- of the KPC plasmids with replicon typing, 59% are conjugative (self-transmissible)
- IncFII leads, then IncU, IncFIA and IncR
- NTEKPC elements share structural features with classical transposons (IRs, TSDs, IS element associations), supporting their classification as true transposons

## 11. Integron ML & Transposon-AMR Correlations

**Question**: What predicts integron carriage? Which IS families co-occur with which resistance classes?

**Method**: Random Forest predicting class 1 integron carriage. IS family x AMR drug class co-occurrence heatmap from PGAP + AMR data.

**Findings**: Plasmid length, Inc group, and genus are the strongest predictors of integron carriage. IS26 co-occurs most strongly with aminoglycoside and beta-lactam resistance.
