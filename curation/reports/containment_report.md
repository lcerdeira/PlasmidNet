# Containment report: PLSDB vs the NCBI set

Sequences available: 72,556 PLSDB records, 109,836 NCBI-set records (0 in both by accession.version).

**No sequence in the store** for 0 PLSDB and 29 NCBI-set accessions listed in step 04 (download failures or records dead at NCBI); they are not part of the tables below.

## Is PLSDB contained in the NCBI set?

| PLSDB record is present in the NCBI set ... | records | share |
|---|---|---|
| by accession (twin / version) **and** by sequence | 54,736 | 75.4% |
| by accession only (a twin exists, but no NCBI-set record has this sequence) | 53 | 0.1% |
| by sequence only (same molecule under an unrelated accession) | 1,970 | 2.7% |
| **not contained** (neither accession nor sequence) | 15,797 | 21.8% |
| total | 72,556 |  |

By sequence, 56,706 of 72,556 PLSDB records (78.2%) have at least one exact counterpart in the NCBI set: 55,299 identical, 7 reverse_complement, 1,177 rotation, 223 rotation_revcomp.

Accession-level relation of the PLSDB records that have one: 54,625 refseq_insdc_twin, 164 refseq_insdc_twin_other_version.
Does the accession-level partner carry the same sequence? no: 53, yes: 54,736.

Examples - twin present but sequence differs:

| PLSDB record | length | accession partner | relation |
|---|---|---|---|
| CP003352.1 | 56520 | NC_017032.2 | refseq_insdc_twin_other_version |
| CP003354.1 | 4119 | NC_017024.2 | refseq_insdc_twin_other_version |
| CP104933.1 | 84301 | NZ_CP104933.2 | refseq_insdc_twin_other_version |
| CP119184.1 | 256791 | NZ_CP119184.1 | refseq_insdc_twin |
| CP119185.1 | 238683 | NZ_CP119185.1 | refseq_insdc_twin |
| CP120602.1 | 65233 | NZ_CP120602.1 | refseq_insdc_twin |
| CP121753.1 | 9946 | NZ_CP121753.1 | refseq_insdc_twin |
| CP121754.1 | 12111 | NZ_CP121754.1 | refseq_insdc_twin |

Examples - same sequence under an unrelated accession:

| PLSDB record | length | NCBI-set record | relation |
|---|---|---|---|
| AB011548.2 | 3306 | CP012804.1 | identical |
| ADWM02000138.1 | 7242 | CM000956.2 | identical |
| ADWN02000004.1 | 7242 | CM000956.2 | identical |
| AE006471.2 | 93933 | CP074093.1 | identical |
| AP007214.1 | 3091 | CP045772.1 | rotation_revcomp |
| AP014955.1 | 3897 | AP046326.1 | rotation |
| AP018241.1 | 46852 | CP063791.1 | rotation |
| AP018243.1 | 39434 | CP063794.1 | rotation |

## The NCBI set seen from PLSDB

| NCBI-set record ... | records | share |
|---|---|---|
| duplicates a PLSDB record by accession and by sequence | 54,737 | 49.8% |
| is the twin/version of a PLSDB record but with a different sequence | 47 | 0.0% |
| duplicates a PLSDB record by sequence only | 6,345 | 5.8% |
| has no counterpart in PLSDB | 48,707 | 44.3% |
| ... of which duplicated inside the NCBI set itself | 37,416 | 34.1% |
| total | 109,836 |  |

Sequence relations of NCBI-set records to PLSDB: 56,363 identical, 10 reverse_complement, 3,684 rotation, 1,025 rotation_revcomp.

