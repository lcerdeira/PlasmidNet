# Accession-level reconciliation

PLSDB set: 72,556 accessions; NCBI set: 109,865 accessions; in both (identical accession.version): 0.

## RefSeq/INSDC twins

| pair type | pairs | declared version present | other version present | source version not stated | lengths differ (NCBI) | evidence |
|---|---|---|---|---|---|---|
| PLSDB RefSeq <-> NCBI-set INSDC | 54,295 | 54,144 | 151 | 0 | 38 | ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry: 3486; prefix: 111; prefix+ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry: 50698 |
| PLSDB INSDC <-> NCBI-set RefSeq | 494 | 481 | 13 | 0 | 12 | ncbi_refseq_comment+ncbi_assemblyacc: 45; prefix: 21; prefix+ncbi_refseq_comment+ncbi_assemblyacc: 428 |
| both in NCBI set | 20,131 | 20,103 | 20 | 8 | 5 | ncbi_assemblyacc: 11; ncbi_refseq_comment+ncbi_assemblyacc: 352; prefix: 45; prefix+ncbi_refseq_comment+ncbi_assemblyacc: 19723 |
| both in PLSDB set | 13 | 0 | 2 | 11 | 2 | ncbi_assemblyacc+plsdb_duplicated_entry: 11; prefix+ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry: 2 |

`NC_` records matched to their INSDC source: 3,896 pairs.

| RefSeq | set | INSDC | set | same version | evidence | len A | len B |
|---|---|---|---|---|---|---|---|
| NC_001889.1 | ncbi | AF000580.1 | ncbi | unknown | ncbi_assemblyacc | 14955 | 14955 |
| NC_002127.1 | plsdb | AB011548.2 | plsdb | unknown | ncbi_assemblyacc+plsdb_duplicated_entry | 3306 | 3306 |
| NC_002128.1 | plsdb | AB011549.2 | plsdb | unknown | ncbi_assemblyacc+plsdb_duplicated_entry | 92721 | 92721 |
| NC_003277.2 | plsdb | AE006471.2 | plsdb | unknown | ncbi_assemblyacc+plsdb_duplicated_entry | 93933 | 93933 |
| NC_004704.2 | plsdb | AE016829.2 | plsdb | unknown | ncbi_assemblyacc+plsdb_duplicated_entry | 37319 | 37319 |
| NC_000905.1 | ncbi | AF145236.1 | ncbi | yes | ncbi_refseq_comment+ncbi_assemblyacc | 6205 | 6205 |
| NC_000906.2 | plsdb | AF116286.2 | ncbi | yes | ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry | 8506 | 8506 |
| NC_000914.2 | plsdb | U00090.2 | ncbi | yes | ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry | 536165 | 536165 |
| NC_000923.1 | plsdb | AF003958.2 | ncbi | yes | ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry | 6076 | 6076 |
| NC_000937.1 | plsdb | AF177167.1 | ncbi | yes | ncbi_refseq_comment+ncbi_assemblyacc+plsdb_duplicated_entry | 9531 | 9531 |

## Same accession, different version

| sets of the two versions | pairs |
|---|---|
| plsdb / plsdb | 4 |

| lower version | set | higher version | set | len A | len B |
|---|---|---|---|---|---|
| NZ_CP100399.1 | plsdb | NZ_CP100399.2 | plsdb | 44579 | 35502 |
| NZ_CP118754.1 | plsdb | NZ_CP118754.2 | plsdb | 174118 | 174118 |
| NZ_CP119135.1 | plsdb | NZ_CP119135.2 | plsdb | 191382 | 191380 |
| NZ_CP128378.1 | plsdb | NZ_CP128378.2 | plsdb | 286732 | 286682 |

## Record status at NCBI (step 02)

| status | set | records |
|---|---|---|
| live | ncbi | 109,767 |
| live | plsdb | 71,051 |
| replaced | ncbi | 4 |
| replaced | plsdb | 105 |
| suppressed | ncbi | 65 |
| suppressed | plsdb | 1,399 |
| withdrawn | ncbi | 29 |
| withdrawn | plsdb | 1 |

Replaced records: 108; the replacing record is present in one of the sets for 4 of them, and only its RefSeq/INSDC twin for another 39 (step 09, filter `superseded_version_present`, removes the replaced record in both cases).

## Headline

| quantity | count |
|---|---|
| NCBI-set records that are the twin / another version of a PLSDB record | 54,784 |
| NCBI-set INSDC records whose RefSeq twin is also in the NCBI set | 20,129 |
| NCBI-set records with no accession-level relative | 34,952 |

Accession relationships are *claims* of identity. Steps 05-07 test them on the sequences.
