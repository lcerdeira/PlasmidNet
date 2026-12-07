# PlasmidNet curation pipeline

Builds one curated, non-redundant plasmid collection from the two sources PlasmidNet uses:

* **PLSDB set** - PLSDB 2025, release `2024_05_31_v2` (72,556 records; Figshare DOI
  [10.6084/m9.figshare.27252609.v2](https://doi.org/10.6084/m9.figshare.27252609.v2));
* **NCBI set** - the plasmids added from NCBI Nucleotide by `ncbi_harvest.py` (table `ncbi_extra`,
  109,865 records; `data/ncbi_accessions.txt` lists 109,806 of them).

It answers five questions: is PLSDB contained in the NCBI set, judged on the FASTA; which PLSDB
plasmids are duplicated in the NCBI set (the duplicates are removed); what is the curated,
non-redundant FASTA of PLSDB + NCBI; which sequencing platform produced each plasmid; and which
records fail the quality filters of the pATLAS and PLSDB papers, each filter with its source.

Everything here is new code in `curation/`. Nothing else in the repository is read-write: the
database is opened read-only and all outputs go to a work directory that must be outside the
repository (`run_all.sh` and the test runner refuse a work directory inside it).

**Status: run in full on 2026-12-06 (182,421 records) and checked independently; see "Full run".
The rules it applies by default are choices, listed under "Assumptions and decisions that can
be changed".**

## Quick start

```bash
cd curation
# 1. installation check: ~1 min, ~25 MB of downloads, 21 assertions
bash tests/run_subset_test.sh /scratch/somewhere/curation_test

# 2. the real thing (about 26 GB of disk, under 3 h, restartable at any point)
export WORKDIR=/scratch/somewhere/plasmidnet_curation
./run_all.sh download     # steps 01-03, needs outbound HTTPS
./run_all.sh compute      # steps 04-10, no network
# results: $WORKDIR/10_final/{curated_plasmids.fasta, curated_records.tsv, curation_summary.md}
```

Requirements: Python >= 3.9 and numpy. Nothing else (pandas is not used; no BLAST, Mash or seqkit).
Without numpy the pipeline still works, with a pure-Python fingerprint that is about 8x slower
(same duplicate groups; tested). Optional environment variables: `NCBI_API_KEY`, `NCBI_EMAIL`
(sent to NCBI as the `email` parameter if set), `NCBI_TOOL` (client name, default
`curation_pipeline`). No e-mail address or key is stored in any file.

## Steps

Every step is a separate script, restartable, and prints what it did. `WORK` is the work directory.

| step | script | needs network | input | output (in `WORK/`) |
|---|---|---|---|---|
| 00 | `00_accession_overlap_from_db.py` | no (the 18 MB PLSDB `nuccore.csv` improves it) | `data/plsdb.db` (read-only) | `00_db/accession_pairs.tsv`, `db_records.tsv`, `plsdb_accessions.txt`, `ncbi_accessions.txt`, report |
| 01 | `01_download_plsdb.py` | Figshare | - | `01_plsdb/sequences.fasta.bz2`, `nuccore.csv`, `nucc_identical.csv`, `plsdb_accessions.txt` |
| 02 | `02_fetch_ncbi_metadata.py` | NCBI | both accession lists | `02_metadata/metadata.tsv` |
| 03 | `03_download_ncbi_fasta.py` | NCBI | NCBI accession list | `03_ncbi_fasta/batch_*.fa.gz`, `manifest.tsv` |
| 04 | `04_reconcile_accessions.py` | no | lists, metadata, `nuccore.csv` | `04_reconcile/accession_pairs.tsv`, `accession_status.tsv`, report |
| 05 | `05_build_sequence_store.py` | no | all FASTA | `05_store/sequences.fa`, `index.tsv` (fingerprints) |
| 06 | `06_dedup_sequences.py` | no | store, metadata | `06_dedup/dup_groups.tsv`, `subsequence_hits.tsv` |
| 07 | `07_containment_report.py` | no | store, 04, 06 | `07_containment/containment_report.md`, `plsdb_in_ncbi.tsv`, `ncbi_vs_plsdb.tsv` |
| 08 | `08_sequencing_platform.py` | no | metadata | `08_platform/platform.tsv`, `platform_raw_values.tsv` |
| 09 | `09_quality_filters.py` | no | store, metadata, 06, `nuccore.csv` | `09_qc/qc.tsv`, `qc_filter_counts.tsv` |
| 10 | `10_finalize.py` | no | 05-09 | `10_final/curated_plasmids.fasta`, `curated_records.tsv`, `curation_summary.md` |

`curlib.py` holds the shared code (FASTA parsing, fingerprints, E-utilities client, rules).

### 00 - accession overlap from the database (already run)

FASTA-free comparison of `nuccore` and `ncbi_extra`. The result is in
[`reports/accession_overlap_report.md`](reports/accession_overlap_report.md). The database does
not store PLSDB's `NUCCORE_DuplicatedEntry`, so the script needs PLSDB's `nuccore.csv` (18 MB,
`01_download_plsdb.py --skip-fasta`) to match `NC_` records to their INSDC source; without it
3,485 of the redundant NCBI-set records are missed (51,254 instead of 54,739) and the script
says so. By default the report is written to the output directory, not into the repository.
Main numbers:

* no accession.version is in both tables, and no accession occurs with different versions across
  the tables (the harvest skipped exactly those);
* but **54,739 of the 109,865 NCBI-set records (49.8%) are the INSDC/RefSeq twin of a PLSDB
  record** (e.g. PLSDB holds `NZ_CP157109.1`, the NCBI set holds `CP157109.1`); 54,581 of them are
  the exact version PLSDB names as the source;
* a further 19,768 NCBI-set INSDC records have their own RefSeq twin inside the NCBI set;
* **35,358 NCBI-set records (32.2%) remain** after both kinds of accession-level redundancy;
* seen from PLSDB: 54,744 of 72,556 records (75.5%) have a twin in the NCBI set.

These are claims of identity based on accession strings. Steps 05-07 test them on the sequences.

### 01 - PLSDB FASTA

The file was located through the Figshare API and verified without downloading it:
`sequences.fasta.bz2`, file id 49859772, 2,055,633,972 bytes, MD5
`11e4e64f972e61f3183fd0af26163f2a`, `https://ndownloader.figshare.com/files/49859772` (HEAD
answers 302 with the file name; a 1-byte range request on the redirect target confirms the size).
The script resumes interrupted downloads with HTTP Range requests and checks size and MD5.
`--check-only` repeats the verification; `--skip-fasta` fetches only the two small CSV files.

### 02 - metadata without sequences

Two E-utilities calls per batch of 200 accessions: `esummary` (version 2.0) for title, length,
topology, completeness, `genome` tag, record status, `replacedby`, BioSample and - for RefSeq
records - the INSDC source (`assemblyacc`); and `efetch rettype=gb` restricted to base 1
(`seq_start=1&seq_stop=1`), which returns the GenBank header only (about 4 kB per record) with the
lineage, the "REFSEQ INFORMATION" comment and the structured comment holding *Sequencing
Technology*, *Assembly Method* and *Genome Coverage*.

Accessions NCBI does not know are recorded as `not_found`; accessions whose request failed
after all retries as `fetch_failed`. `--retry-failed` fetches both kinds again (`run_all.sh` does
one such pass). Step 09 warns when records lack metadata.

### 03 - FASTA of the NCBI set

`efetch rettype=fasta` by POST in batches of 100 accessions (and at most 40 Mbp per batch), gzip
transfer encoding. Rate limit 3 requests/s without a key, 10/s with `NCBI_API_KEY`, enforced with
a 10% margin. Exponential backoff on 429/5xx/network errors; a rejected batch is split in halves
down to single accessions. Every record is validated (requested accession, IUPAC alphabet, length
equal to the length NCBI reports). Finished batches are recorded in a manifest; a re-run skips
them, drops rows whose file is missing and removes unfinished files. `--retry-failed` retries
failures; `--shard i/n` splits the list for parallel downloads (use only with an API key).

### 04 - accession-level reconciliation

Finds identical accession.version in both sets, the same accession with different versions, and
RefSeq/INSDC twins from four kinds of evidence: `NZ_` prefix arithmetic, the GenBank comment
"The reference sequence is identical to X", the esummary field `assemblyacc`, and PLSDB's
`NUCCORE_DuplicatedEntry`. The last three are what resolves `NC_` records, whose accession does
not contain the INSDC accession. Twins whose versions do not correspond (`NZ_X.1` next to `X.2`)
are reported separately because their sequences can differ. Records NCBI marks as replaced or
suppressed are listed.

### 05 and 06 - duplicates, correct for circular molecules

Two records are duplicates when one sequence is **identical** to the other, its **reverse
complement**, a **rotation** (same circle opened at another position) or a **rotation of the
reverse complement**. Nothing looser: no identity threshold, no Mash distance; one substitution
or one missing base makes two records distinct. Comparison is case-insensitive; `N` and other
IUPAC letters are compared literally.

How it scales (no all-against-all comparison):

1. Step 05 computes, once per sequence and in linear time, a fingerprint that is invariant under
   rotation and strand (`circ_key`): the canonical 21-mers of the circular sequence are hashed
   (numpy, 63-bit), the positions of the smallest hash are the only candidate start points, the
   lexicographically smallest candidate rotation over both strands is the canonical form, and
   its SHA-256 is the key. Repeats that produce very many candidates fall back to the next
   smallest hash and finally to a least-rotation algorithm, so the result never depends on the
   shortcut. `--method booth` uses the pure-Python least-rotation algorithm throughout.
2. Step 06 groups records by `circ_key` and then **verifies every member exactly** against the
   group's seed by searching it, and its reverse complement, in the doubled seed sequence. A
   record that fails verification is split off and reported (none is expected; none occurred).

Only sequences in groups of two or more are read again, so the cost is one pass over the data
plus one pass over the duplicated part.

Rotations and topology: by default a rotation match is merged whatever the topology annotation
says (`--rotation-policy merge`), because an exact rotation of equal length is the same circular
molecule; the case is noted in `rotation_topology_note`. `--rotation-policy circular-only` merges
rotations only between records annotated circular (identical and reverse-complement matches are
always merged).

### Which record of a duplicate group is kept

Ranking, applied in step 10 among the members that passed the quality filters
(`--priority`, default `plsdb,refseq,version,accession`):

1. a record that is in PLSDB before a record only in the NCBI set;
2. RefSeq before INSDC;
3. higher accession version before lower;
4. alphabetical accession (makes the result deterministic).

So PLSDB accessions stay stable and the NCBI copy is the one removed. The alternative "RefSeq first, then PLSDB" is `PRIORITY=refseq,plsdb,version,accession`;
the two differ only where an NCBI-set RefSeq record duplicates a PLSDB INSDC record (449 such
twin pairs at accession level). Other available criteria: `circular`, `has_platform`, `oldest`,
`newest`.

Two more rules avoid keeping the same plasmid twice when the sequences are *not* identical:

* **Superseded versions** (filter `superseded_version_present`): a record NCBI reports as
  `replaced` is removed when the replacing record, or its RefSeq/INSDC twin, is in the collection
  and survives the filters. This also removes PLSDB records (PLSDB's snapshot is from 2024-05-31
  and some of its records have since been replaced).
* **Sub-sequences of the same sample** (filter `same_sample_subsequence`, PLSDB 2021 rule): see
  the filter table.

### 07 - is PLSDB contained in the NCBI set?

For every PLSDB record: present in the NCBI set by accession (twin or version), by sequence
(identical, reverse complement, rotation), both, or neither; and the mirror table for the NCBI
set. The cross-tabulation exposes twins whose sequences differ and identical molecules under
unrelated accessions.

### 08 - sequencing platform

Taken from the record's own GenBank structured comment (`Genome-Assembly-Data` or
`Assembly-Data`). The three raw strings are kept verbatim. *Sequencing Technology* is normalised
to `Illumina`, `PacBio`, `Oxford Nanopore`, `hybrid`, `Sanger`, `454`, `Ion Torrent`, `other`,
`unknown`:

* empty, "unknown", "NA" and similar -> `unknown`;
* exactly one platform family recognised -> that family; families outside the six named ones
  (MGI/BGI DNBSEQ, SOLiD, Element, Ultima, Helicos) -> `other`;
* two or more distinct families -> `hybrid` (column `platform_families` says which, column
  `platform_read_class` says short / long / sanger);
* text with no recognisable platform -> `other`.

Common misspellings are covered ("Ilumina", "Illimina", "MiniION"). `platform_raw_values.tsv`
lists every distinct raw string with its classification, for review. In a random sample of 400
NCBI-set records 359 (90%) carried a sequencing technology; records created before 2012 almost
never do, and that cannot be recovered from the nucleotide record.

### 09 - quality filters

See the next section. Each filter is switched with `--disable id1,id2` / `--enable id`. Every
removal is recorded with the filter id and a detail string; filters that triggered without being
enforced are recorded too.

### 10 - final files

* `curated_plasmids.fasta` (`--gzip` for `.gz`): the kept records, header `>accession title`.
* `curated_records.tsv`: one row for **every** input accession with `accession`, `source_set`
  (plsdb / ncbi / plsdb+ncbi), `source_db` (RefSeq / INSDC), `status` (kept / removed),
  `reason_category` (kept_unique, kept_representative, removed_duplicate, removed_qc,
  no_sequence), `reason`, `dup_group`, `dup_group_size`, `representative`,
  `relation_to_representative`, `length`, `gc_content`, `topology`, `platform_category`,
  `platform_families`, `seq_tech_raw`, `assembly_method_raw`, `genome_coverage_raw`,
  `accession_twin`, `ncbi_status`, `qc_flags`, `qc_not_enforced`, `title`.
* `curation_summary.md`: counts.

## Quality filters and where they come from

The papers were read in full text (PubMed Central). According to PubMed, the sources are:

* **pATLAS** - Jesus et al. 2019, *Nucleic Acids Research* - [DOI](https://doi.org/10.1093/nar/gky1073)
* **PLSDB** - Galata et al. 2019, *Nucleic Acids Research* - [DOI](https://doi.org/10.1093/nar/gky1050)
* **PLSDB 2021** - Schmartz et al. 2022, *Nucleic Acids Research* - [DOI](https://doi.org/10.1093/nar/gkab1111)
* **PLSDB 2025** - Molano et al. 2025, *Nucleic Acids Research* - [DOI](https://doi.org/10.1093/nar/gkae1095)
* **Orlek et al. 2017**, the curation PLSDB builds on - *Plasmid* 91:42-52
  [DOI](https://doi.org/10.1016/j.plasmid.2017.03.002) (Supplementary Methods S1) and *Data in
  Brief* [DOI](https://doi.org/10.1016/j.dib.2017.04.024)

| filter id | default | rule as implemented | source | verified in the paper? |
|---|---|---|---|---|
| `title_orlek_exclusion` | on | title matches the Orlek exclusion regex (below) | Orlek 2017 Suppl. Methods S1; adopted by Galata 2019 and Molano 2025 | yes, regex copied verbatim; the regex flags are not stated - case-insensitive matching is our assumption |
| `title_plsdb_query_terms` | on | title contains one of the `NOT ...[TITL]` terms of the PLSDB 2025 Entrez query (below) | Molano 2025 | yes, query copied verbatim; our word-based matching only approximates Entrez title indexing |
| `title_patlas_origin_cds` | on | the string `origin` occurs exactly once in the title, or `cds` exactly once (case-insensitive) | Jesus 2019 | yes (the paper removes entries with a single 'origin' or a single 'cds' in the header and keeps those with several 'cds') |
| `title_patlas_no_plasmid_keyword` | on | title does not contain `plasmid` (case-insensitive) | Jesus 2019 | yes |
| `completeness_tag` | on | NCBI completeness tag present and not `complete` | Galata 2019 (empty tags are ignored there too) | yes |
| `no_completeness_evidence` | on | no completeness tag **and** title lacks `complete sequence/genome/plasmid` | our combination of the Orlek inclusion regex and the tag; Orlek sent such records to manual inspection | rule is ours |
| `genome_tag_not_plasmid` | on | NCBI `genome` tag is not `plasmid` | Galata 2019 (plasmid location tag); Molano 2025 (`plasmid[FILT]`) | yes; that esummary `genome` equals that filter is our assumption |
| `biomol_not_genomic` | on | NCBI biomol is not `genomic` | Molano 2025 (`biomol_genomic[PROP]`) | yes |
| `taxonomy_domain` | on | lineage is not Bacteria or Archaea (`--allowed-domains`) | Galata 2019 (bacteria); Molano 2025 (bacteria or archaea) | yes |
| `length_range` | on | length < 1,000 bp or > 4,000,000 bp (`--min-length`, `--max-length`) | Molano 2025 (suppressed if < 1 kb or > 4 Mb) | yes for 2025. Schmartz 2022 mentions a minimum size **without giving the value: not verified** |
| `same_sample_subsequence` | on | exact sub-sequence (either strand) of a longer plasmid with the same BioSample or the same title; the match may span the linearisation point of a circular container | Schmartz 2022 | yes; they used exact-match blastn, we use exact string search |
| `plsdb_suppressed` | on | PLSDB's own `STATUS = suppressed` (196 records) | PLSDB release file `nuccore.csv`; Molano 2025 counts 72,360 = 72,556 - 196 | yes (data) |
| `superseded_version_present` | on | NCBI status `replaced` and the replacing record or its twin is kept | PlasmidNet addition | not from a paper |
| `ncbi_status_not_live` | on | NCBI status suppressed / withdrawn / dead | PlasmidNet addition | not from a paper |
| `length_differs_from_ncbi`, `non_iupac_characters` | on | integrity checks | - | - |
| `external_blacklist` | on | accession listed in `--blacklist FILE` | hook for rules that need other tools | - |
| `no_metadata` | on | no NCBI metadata for the record (unknown to NCBI, or step 02 failed for it) - a record that could not be checked is not added | PlasmidNet addition | not from a paper |
| `ambiguous_bases` | off | more than 1% non-ACGT (`--max-ambiguous-fraction`) | PlasmidNet addition | not from a paper |

Informational flags that never remove anything: `gc_outlier`, `length_outlier` (the IQR rule
PLSDB 2025 used to pick candidates for manual inspection), `topology_linear`,
`refseq_derived_from_insdc`, `title_without_completeness_phrase`,
`subsequence_of_other_version`, `superseded_newer_version_absent`, `taxonomy_unknown`.

Orlek exclusion regex (verbatim):

```
contig|\sgene(?!tic|ral|rat|ric)|integron|transposon|scaffold|insertion sequence|insertion element|phage|operon|partial sequence|partial plasmid|region|fragment|locus|complete (?!sequence|genome|plasmid|\.|,)|(?<!complete sequence, )whole genome shotgun|artificial|synthetic|vector
```

Inclusion regex (verbatim): `complete(?= sequence| genome| plasmid)`.

PLSDB 2025 Entrez query (verbatim): `biomol_genomic[PROP] AND plasmid[FILT] AND (bacteria[FILT]
OR archaea[FILT]) NOT complete cds[TITL] NOT gene[TITL] NOT genes[TITL] NOT contig[TITL] NOT
scaffold[TITL] NOT whole genome map[TITL] NOT partial sequence[TITL] NOT (partial[TITL] AND
plasmid[TITL]) NOT locus[TITL] NOT region[TITL] NOT fragment[TITL] NOT integron[TITL] NOT
transposon[TITL] NOT insertion sequence[TITL] NOT insertion element[TITL] NOT phage[TITL] NOT
operon[TITL]`

Consistency check: the exclusion regex and the query terms hit 0 of the 72,556 PLSDB titles, as
they should, and 3,523 / 3,067 of the NCBI-set titles.

### Scope: which records the filters remove

By default (`--enforce-on ncbi`) the filters remove **only records that are not in PLSDB**. PLSDB
records already passed PLSDB's own pipeline, including steps that cannot be reproduced here; a
filter that triggers on a PLSDB record is reported in `qc_not_enforced`. Exceptions that do
remove PLSDB records: `plsdb_suppressed`, `superseded_version_present`, the integrity checks and
the blacklist. `--enforce-on all` treats both sets alike.

`same_sample_subsequence` and `superseded_version_present` remove a record because another
record represents the plasmid better, so they are enforced only when that other record (or an
identical one) survives; otherwise they are reported as `...(reference_removed)`.

### Rules from the papers that are NOT implemented

* **rMLST chromosome screen** (Galata 2019: more than 5 unique ribosomal protein loci at 100%
  identity and coverage, then megablast against chromosomes, excluded at >= 99% identity and
  >= 80% query coverage; kept in Molano 2025). Needs the rMLST scheme and BLAST. Supply the
  result through `--blacklist`. The blacklist is per accession; list every member of a
  duplicate group.
* **Assembly-level tags** (Galata 2019: assembly status "Complete Genome"; Molano 2025: latest,
  non-anomalous assemblies). Needs one Assembly lookup per record.
* **Manual inspection** steps (Orlek 2017, Molano 2025 outliers) - only flagged here.
* **No typing and no genes** (Molano 2025 suppression) - needs annotation; for PLSDB records it
  is already part of PLSDB's `STATUS`.
* **Crowd curation** of pATLAS.
* Thresholds that exist only in the PLSDB or pATLAS source code were not consulted; only what
  the papers state is used.

How PLSDB itself removes duplicates, for comparison: Galata 2019 groups records at Mash distance
0 and then compares the sequences; Molano 2025 uses `seqkit rmdup --by-seq` (exact sequence
match); both prefer the RefSeq record. How a rotated copy of the same circular sequence is
treated was not found in either paper (not verified beyond the article text). In the tests
below, rotated duplicates between distinct real records did occur, and the PLSDB subset itself
contained one (`NZ_CP118754.1` and `NZ_CP118754.2`).

## Running

### Any Linux or macOS machine

`run_all.sh` takes step numbers or the groups `all`, `download` (01-03), `compute` (04-10). Its
header lists the environment variables. Examples:

```bash
WORKDIR=/scratch/x ./run_all.sh download
WORKDIR=/scratch/x THREADS=8 ./run_all.sh compute
WORKDIR=/scratch/x QC_ARGS="--enforce-on all" ./run_all.sh 09 10        # change a policy, redo the end
WORKDIR=/scratch/x PRIORITY=refseq,plsdb,version,accession ./run_all.sh 06 07 09 10
```

The NCBI accession list: `data/ncbi_accessions.txt` is 59 accessions shorter than the
`ncbi_extra` table. Step 00 exports the full list from the database to
`WORK/00_db/ncbi_accessions.txt`, and `run_all.sh` uses that file when it exists. On a machine
without the database (it is not in git), copy that file and point `NCBI_ACCESSIONS` to it, or
accept the shorter list.

### SLURM

`slurm/00_subset_test.sbatch`, `slurm/01_download.sbatch`, `slurm/02_compute.sbatch` are thin
wrappers around the same commands. **Every value containing `CHANGEME` is a placeholder**
(partition, account, time, memory, log directory, scratch path, Python module); the scripts stop
with a message until the scratch path is edited. They assume no particular cluster and were
never submitted. Download jobs need a node with outbound HTTPS. Submit from `curation/`:

```bash
sbatch slurm/01_download.sbatch
sbatch --dependency=afterok:<jobid> slurm/02_compute.sbatch
```

## Full run

Run of 2026-12-06 on a laptop (Apple M2, 8 cores, 16 GB, home connection, no NCBI API key), with
the default rules and `FINAL_ARGS=--gzip`. The reports are in [`reports/`](reports/):
`curation_summary.md`, `containment_report.md`, `accession_reconciliation.md` and
`platform_raw_values.tsv` (every distinct "Sequencing Technology" text and its category).

| | records | NCBI set | PLSDB |
|---|---|---|---|
| input | 182,421 | 109,865 | 72,556 |
| **kept (curated, non-redundant)** | **87,932** | 25,008 | 62,924 |
| removed: exact duplicate of a kept record | 89,981 | 80,586 | 9,395 |
| removed: quality filter | 4,479 | 4,242 | 237 |
| no sequence (withdrawn at NCBI) | 29 | 29 | 0 |

* Duplicates: 71,283 identical, 9,575 rotations, 9,050 rotated reverse complements and 73
  reverse complements of the record kept. The 9,395 PLSDB records are exact duplicates of
  another PLSDB record.
* PLSDB is **not** contained in the NCBI set: 56,706 of its 72,556 records (78.2%) have an exact
  counterpart there, 15,797 have none. Seen from the other side, 61,082 NCBI-set records
  duplicate a PLSDB record (6,345 of them under an unrelated accession) and 48,707 have no
  counterpart in PLSDB, of which 37,416 are duplicated inside the NCBI set itself.
* The 237 PLSDB records removed by a filter are the ones PLSDB itself lists as suppressed (196)
  and versions replaced by a newer record that is present (41).
* Sequencing platform of the kept records: hybrid 43.9%, PacBio 19.7%, Oxford Nanopore 16.4%,
  not stated 11.2%, Illumina 7.2%, all others below 1% each.

What the dashboard uses of this: the duplicates that involve the NCBI set, and nothing else
(no quality filter, and PLSDB is counted as published). 61,129 NCBI-set records are a PLSDB
plasmid again - 54,784 as its RefSeq/INSDC twin and 6,345 with the same sequence under an
unrelated accession (1,630 identical, 3,682 rotations, 1,024 rotated reverse complements,
9 reverse complements). Of the NCBI records that are left, 3,035 repeat the sequence of
another one; one record is kept per sequence (RefSeq, then the highest version). The import
files 4,195 records under this heading: those 3,035 and the 1,160 INSDC copies of the RefSeq
records among them, which were not counted before either. They are loaded with

```bash
python import_curation.py --overlap WORK/00_db/db_records.tsv \
    --duplicates WORK/07_containment/ncbi_vs_plsdb.tsv
```

which leaves 28,373 NCBI records counted next to the 72,556 of PLSDB, no two of them with
the same sequence and none with the sequence of a PLSDB record. PLSDB itself holds 9,401
records whose sequence is that of another PLSDB record, mostly one plasmid found in several
isolates; these are counted, as PLSDB publishes them. The whole result
(`--curated WORK/10_final/curated_records.tsv`) would also set aside those and the records
removed by the quality filters.

Checked afterwards with separate code (brute force, its own FASTA reader): 824 removed
duplicates sampled across the four relations all have the relation recorded; all 82,679 pairs
of kept records of equal length up to 400 kb were compared and none is a rotation or reverse
complement of the other; 600 records of the store equal the downloaded files; the curated FASTA
holds exactly the 87,932 kept records (9,684,550,194 bp) and 3,000 of them equal the store.

Measured disk and time:

| step | disk | time | note |
|---|---|---|---|
| 00 overlap from the database | 0.04 GB | 7 s | |
| 01 PLSDB download | 1.9 GB | 30 s | 74 MB/s from Figshare |
| 02 metadata | 0.14 GB | 77 min | 39 accessions/s, 88 MB on the wire; 30 records not returned |
| 03 NCBI FASTA | 3.3 GB | 66 min | 2.7 Mbp/s; 29 records not returned |
| 04 reconciliation, 08 platform | 0.05 GB | 8 s | |
| 05 store | 17 GB | 8 min | 39 Mbp/s with 4 processes |
| 06 dedup | < 0.1 GB | 3 min | exact verification at 470 Mbp/s, then the sub-sequence check |
| 07 containment, 09 filters | < 0.1 GB | 10 s | |
| 10 final | 3.1 GB with `--gzip` | 3.5 min | about 10 GB without |
| **total** | **about 26 GB; provide 35 GB** | **about 2 h 40 min** | downloads 2 h 25 min, the rest 15 min |

The store (17 GB) is only needed to run steps 06 to 10 again; it can be deleted and rebuilt
with `./run_all.sh 05`. Memory was not measured in the full run (peak 0.6 GB in the subset test;
the laptop has 16 GB). An API key does not make a single download stream faster; it permits
parallel shards in step 03.

## Testing

`tests/test_canonical.py` (no network): the fingerprint against brute force; invariance under
rotation and reverse complement for 21 kinds of sequence (N runs, IUPAC letters, homopolymers,
tandem repeats, dimers, inverted repeats, palindromes); the fallback paths; 9 kinds of nearly
identical but distinct molecules that must not merge; numpy and pure-Python methods giving the
same groups.

`tests/test_platform.py` (no network): the sequencing-platform rules on 40 texts taken from real
records - single platforms, combinations, the misspellings met in the full metadata ("IIIumina",
"nanopre", "MinlON", "454FLX"), platforms outside the main list, text that names no platform -
and the coverage parser.

`tests/run_subset_test.sh WORKDIR` (network): the whole pipeline on 114 PLSDB + 160 NCBI-set
accessions (16.3 Mbp, lists in `tests/subset/`, chosen by `tests/make_test_subset.py` to cover
`NZ_` and `NC_` twins in both directions, version drift, PLSDB-suppressed records, every title
filter term, eukaryotic and synthetic constructs, megaplasmids) plus 36 synthetic records made by
`tests/make_synthetic.py` from six real sequences. `tests/check_subset_results.py` then asserts:

* 6/6 rotations, 6/6 reverse complements and 6/6 rotated reverse complements land in the
  duplicate group of their origin, with exactly that relation, and are removed in favour of the
  real record;
* 3/3 each of single-substitution, single-deletion, internal-inversion, block-swap and dimer
  variants stay separate and are kept;
* a fragment spanning the linearisation point is removed when it shares the BioSample, kept
  with another BioSample, and kept when the container is annotated linear;
* the duplicate groups equal those of an independent pure-Python implementation;
* the curated FASTA holds exactly the kept records, byte-identical to the downloads, and no two
  kept sequences are rotations or reverse complements of each other;
* one record kept per duplicate group, the PLSDB record whenever there is one (67/67);
* with `--rotation-policy circular-only`, rotations of the linear-annotated origin stay separate;
* records replaced at NCBI are removed exactly when the newer version is retained (6 cases).

Result on 2026-12-06: 21/21 checks passed under Python 3.9.6 and 3.11.10; 310 input records,
158 kept, 92 removed as duplicates, 60 removed by filters. On the real records: 66/66 twins of
the declared version were sequence-identical; of 8 twins with another version, 4 were identical
and 4 differed; one pair of versions of the same accession turned out to be a rotation of each
other (`NZ_CP118754.1` / `.2`).

Also run: `run_all.sh all` on the real subset in a fresh directory; kill and resume of steps 02
and 03; HTTP Range resume and MD5 mismatch detection of step 01 on a small Figshare file; a
simulated transport failure in step 02 and its repair with `--retry-failed`; non-existent accessions (isolated by batch splitting, recorded as failed); step 05 on a
multi-stream bzip2 file with 60-column lines; the first megabyte of the real PLSDB file (51
records, identifiers match `nuccore.csv`); numpy unavailable; shards; `--enforce-on all`,
`--disable`, `--enable`, `--blacklist`, `--gzip`, alternative `--priority`.

Throughput measured on a random sample of 400 NCBI-set accessions (46.8 Mbp; Apple M2, no API
key): metadata 43 accessions/s; FASTA 3.0 Mbp/s (2.2-2.7 Mbp/s on the smaller runs); store and
fingerprints 31-34 Mbp/s. In that sample, three records were the rotated reverse complement of
another record with an unrelated accession (two of them demonstrably from another isolate:
`CP169484.1` / `NZ_CP171268.1` and `CP174259.1` / `CP147745.1`) - duplicates that neither
accession matching nor exact string comparison finds.

**Not tested:** the full 2 GB PLSDB download (only probed); anything at full scale; the SLURM
wrappers (syntax check only); parallel shards against NCBI rate limits; behaviour during NCBI
outages longer than the retry budget (six retries per request).

## Assumptions and decisions that can be changed

1. The NCBI set is the content of `ncbi_extra` (109,865), not the shorter tracked list.
2. The PLSDB set is all 72,556 records of `nuccore.csv`; the 196 that PLSDB suppressed are
   removed by `plsdb_suppressed`. The Figshare FASTA holds a sequence for all 72,556, the 196
   included; a record without a sequence would end up as `no_sequence`.
3. PLSDB sequences come from the PLSDB file, not from NCBI. In the test, where the 2 GB file was
   not downloaded, the PLSDB subset was fetched from NCBI instead (`PLSDB_SOURCE=eutils`).
4. Duplicates are exact only (identity, reverse complement, rotation). Near-identical plasmids
   are deliberately kept.
5. Rotations are merged whatever the topology annotation says (`--rotation-policy`).
6. Keep rule: PLSDB, then RefSeq, then version (`PRIORITY`).
7. Filters remove only non-PLSDB records (`--enforce-on`).
8. A PLSDB record that NCBI has replaced is dropped in favour of the newer version when that
   version is in the collection (`--disable superseded_version_present` keeps both).
9. The Orlek regex is applied case-insensitively.
10. Records with neither a completeness tag nor a "complete ..." title are removed
    (`no_completeness_evidence`) instead of being inspected by hand.
11. Bacteria and Archaea are allowed, as in PLSDB 2025.
12. Length limits 1 kb - 4 Mb, as in PLSDB 2025.
13. `hybrid` means two or more platform families of any kind (Illumina + 454 counts).
14. The platform comes from the nucleotide record only; SRA was not queried.
15. The sub-sequence rule looks only inside groups sharing a BioSample or an identical title,
    and skips groups of more than 200 distinct sequences (`--max-subseq-group`; skipped groups
    are logged).
16. `NC_` twins with different versions are not recognised as one accession family by the
    version rules (the `NC_` number differs from the INSDC accession).
17. `ncbi_extra.topology` is not used: databases harvested before `ncbi_harvest.py` read the
    topology from NCBI hold "linear" for almost every record (`sync_ncbi.py --refresh-topology`
    repairs them). Topology comes from NCBI in step 02.
18. Work directories, logs and downloads never go inside the repository.
