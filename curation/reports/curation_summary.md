# Curation summary

Generated 2026-12-06 08:17 by `curation/10_finalize.py` (pipeline 1.0.0). Representative rule: `plsdb,refseq,version,accession`.

## Result

|  | records | ncbi | plsdb |
|---|---|---|---|
| input records | 182,421 | 109,865 | 72,556 |
| **kept (curated, non-redundant)** | **87,932** | 25,008 | 62,924 |
| removed: duplicate sequence | 89,981 | 80,586 | 9,395 |
| removed: quality filter | 4,479 | 4,242 | 237 |
| removed: no sequence obtained | 29 | 29 | 0 |

Kept sequence: 9,684,550,194 bp in 87,932 records -> `curated_plasmids.fasta.gz`.

## Duplicates

65,897 duplicate groups contain 156,716 records; 89,981 records were removed as duplicates of a kept record.

| relation of the removed record to its representative | records |
|---|---|
| identical | 71,283 |
| reverse_complement | 73 |
| rotation | 9,575 |
| rotation_revcomp | 9,050 |

Representatives of duplicate groups by origin: 410 ncbi/INSDC, 16,332 ncbi/RefSeq, 988 plsdb/INSDC, 47,705 plsdb/RefSeq.

## Quality filters (records removed; a record can fail several)

| filter | all | ncbi | plsdb |
|---|---|---|---|
| title_orlek_exclusion | 3,523 | 3,523 | 0 |
| title_plsdb_query_terms | 3,067 | 3,067 | 0 |
| no_completeness_evidence | 2,396 | 2,396 | 0 |
| title_patlas_origin_cds | 2,124 | 2,124 | 0 |
| taxonomy_domain | 750 | 750 | 0 |
| genome_tag_not_plasmid | 337 | 337 | 0 |
| same_sample_subsequence | 204 | 204 | 0 |
| plsdb_suppressed | 196 | 0 | 196 |
| completeness_tag | 154 | 154 | 0 |
| ncbi_status_not_live | 65 | 65 | 0 |
| superseded_version_present | 43 | 2 | 41 |
| length_range | 28 | 28 | 0 |
| title_patlas_no_plasmid_keyword | 4 | 4 | 0 |

Triggered but not enforced (PLSDB records under `--enforce-on ncbi`, disabled filters, or dependent rules whose reference record was itself removed): 3,808 no_completeness_evidence(plsdb_record), 1,400 ncbi_status_not_live(plsdb_record), 171 same_sample_subsequence(plsdb_record), 163 length_range(plsdb_record), 119 ambiguous_bases(disabled), 16 title_patlas_no_plasmid_keyword(plsdb_record), 15 genome_tag_not_plasmid(plsdb_record), 1 biomol_not_genomic(plsdb_record).

## Sequencing platform

| platform category | kept records | share of kept | all input records |
|---|---|---|---|
| Illumina | 6,344 | 7.2% | 13,523 |
| PacBio | 17,329 | 19.7% | 33,966 |
| Oxford Nanopore | 14,443 | 16.4% | 28,813 |
| hybrid | 38,563 | 43.9% | 83,826 |
| Sanger | 413 | 0.5% | 1,253 |
| 454 | 506 | 0.6% | 978 |
| Ion Torrent | 112 | 0.1% | 207 |
| other | 330 | 0.4% | 716 |
| unknown | 9,892 | 11.2% | 19,139 |

## PLSDB contained in the NCBI set? (step 07)

| PLSDB records | count |
|---|---|
| present in the NCBI set by accession and sequence | 54,736 |
| twin/version present but sequence differs | 53 |
| present by sequence only | 1,970 |
| not contained | 15,797 |

## Files

* `curated_plasmids.fasta.gz` - 87,932 sequences
* `curated_records.tsv` - 182,421 rows (every input accession, kept or removed, with the reason)

