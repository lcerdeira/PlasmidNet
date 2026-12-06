#!/usr/bin/env bash
# End-to-end test of the curation pipeline on a small, deliberately awkward
# subset (about 275 real accessions + 36 synthetic records, < 30 MB download).
#
#   tests/run_subset_test.sh /path/to/empty/workdir
#
# The work directory must be OUTSIDE the repository.  Needs outbound HTTPS to
# Figshare and NCBI E-utilities.  Re-running continues where it stopped.
#
# Environment: PYTHON (default python3), THREADS (default 2),
#   SUBSET_FROM_DB=1  choose the subset afresh from the PlasmidNet database
#                     (PLASMIDNET_DB, default ../data/plsdb.db) instead of using
#                     the lists shipped in tests/subset/ (which were made that way
#                     on 2026-12-06 and need no database).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CUR="$(cd "$HERE/.." && pwd)"
W="${1:?usage: run_subset_test.sh WORKDIR}"
PY="${PYTHON:-python3}"
DB="${PLASMIDNET_DB:-$CUR/../data/plsdb.db}"
THREADS="${THREADS:-2}"
export PYTHONDONTWRITEBYTECODE=1
case "$W" in /*) ;; *) W="$PWD/$W" ;; esac
case "$W/" in
  "$(cd "$CUR/.." && pwd)"/*) echo "ERROR: the work directory must be outside the repository." >&2; exit 2 ;;
esac
mkdir -p "$W"

echo "== unit tests"
"$PY" "$HERE/test_canonical.py"

echo "== step 01 (small Figshare files only; the 2 GB FASTA is NOT downloaded in the test)"
"$PY" "$CUR/01_download_plsdb.py" --out-dir "$W/01_plsdb" --check-only
"$PY" "$CUR/01_download_plsdb.py" --out-dir "$W/01_plsdb" --skip-fasta

echo "== choose the subset"
if [ "${SUBSET_FROM_DB:-0}" = "1" ]; then
  "$PY" "$HERE/make_test_subset.py" --db "$DB" --plsdb-nuccore-csv "$W/01_plsdb/nuccore.csv" \
      --plsdb-identical-csv "$W/01_plsdb/nucc_identical.csv" --out-dir "$W/subset"
else
  mkdir -p "$W/subset"
  cp "$HERE/subset/plsdb_subset.txt" "$HERE/subset/ncbi_subset.txt" "$HERE/subset/subset_design.tsv" "$W/subset/"
  echo "using the shipped lists: $(wc -l < "$W/subset/plsdb_subset.txt") PLSDB + $(wc -l < "$W/subset/ncbi_subset.txt") NCBI-set accessions"
fi

echo "== step 02 metadata"
"$PY" "$CUR/02_fetch_ncbi_metadata.py" --accessions "$W/subset/plsdb_subset.txt" "$W/subset/ncbi_subset.txt" \
    --out "$W/02_metadata/metadata.tsv"

echo "== step 03 FASTA (NCBI subset; the PLSDB subset is fetched the same way as a stand-in for the Figshare file)"
"$PY" "$CUR/03_download_ncbi_fasta.py" --accessions "$W/subset/ncbi_subset.txt" --out-dir "$W/03_ncbi_fasta" \
    --metadata "$W/02_metadata/metadata.tsv" --batch-size 50
"$PY" "$CUR/03_download_ncbi_fasta.py" --accessions "$W/subset/plsdb_subset.txt" --out-dir "$W/01_plsdb/subset_fasta" \
    --metadata "$W/02_metadata/metadata.tsv" --batch-size 50

echo "== synthetic rotated / reverse-complemented / mutated records"
"$PY" "$CUR/05_build_sequence_store.py" --plsdb-fasta "$W/01_plsdb/subset_fasta" --ncbi-fasta "$W/03_ncbi_fasta" \
    --out-dir "$W/05_store_real" --threads 1
"$PY" "$HERE/make_synthetic.py" --store "$W/05_store_real" --metadata "$W/02_metadata/metadata.tsv" \
    --out-dir "$W/synthetic"
cat "$W/subset/ncbi_subset.txt" "$W/synthetic/synthetic_accessions.txt" > "$W/subset/ncbi_subset_with_synthetic.txt"
META="$W/synthetic/metadata_with_synthetic.tsv"

echo "== step 04"
"$PY" "$CUR/04_reconcile_accessions.py" --plsdb-accessions "$W/subset/plsdb_subset.txt" \
    --ncbi-accessions "$W/subset/ncbi_subset_with_synthetic.txt" --metadata "$META" \
    --plsdb-nuccore-csv "$W/01_plsdb/nuccore.csv" --out-dir "$W/04_reconcile"

echo "== step 05"
"$PY" "$CUR/05_build_sequence_store.py" --plsdb-fasta "$W/01_plsdb/subset_fasta" \
    --ncbi-fasta "$W/03_ncbi_fasta" "$W/synthetic/synthetic.fa" --out-dir "$W/05_store" --threads "$THREADS"

echo "== step 06 (default policy, and the strict rotation policy for comparison)"
"$PY" "$CUR/06_dedup_sequences.py" --store "$W/05_store" --metadata "$META" --out-dir "$W/06_dedup"
"$PY" "$CUR/06_dedup_sequences.py" --store "$W/05_store" --metadata "$META" --out-dir "$W/06_dedup_strict" \
    --rotation-policy circular-only --skip-subsequence-check

echo "== step 07"
"$PY" "$CUR/07_containment_report.py" --store "$W/05_store" --dup-groups "$W/06_dedup/dup_groups.tsv" \
    --accession-status "$W/04_reconcile/accession_status.tsv" --out-dir "$W/07_containment"

echo "== step 08"
"$PY" "$CUR/08_sequencing_platform.py" --metadata "$META" --out-dir "$W/08_platform"

echo "== step 09"
"$PY" "$CUR/09_quality_filters.py" --store "$W/05_store" --metadata "$META" \
    --subsequence-hits "$W/06_dedup/subsequence_hits.tsv" --plsdb-nuccore-csv "$W/01_plsdb/nuccore.csv" \
    --out-dir "$W/09_qc"

echo "== step 10"
"$PY" "$CUR/10_finalize.py" --store "$W/05_store" --dup-groups "$W/06_dedup/dup_groups.tsv" --qc "$W/09_qc/qc.tsv" \
    --platform "$W/08_platform/platform.tsv" --metadata "$META" \
    --accession-status "$W/04_reconcile/accession_status.tsv" \
    --containment-stats "$W/07_containment/containment_stats.json" --out-dir "$W/10_final"

echo "== assertions"
"$PY" "$HERE/check_subset_results.py" --store "$W/05_store" --design "$W/synthetic/synthetic_design.tsv" \
    --dup-groups "$W/06_dedup/dup_groups.tsv" --strict-dup-groups "$W/06_dedup_strict/dup_groups.tsv" \
    --records "$W/10_final/curated_records.tsv" --fasta "$W/10_final/curated_plasmids.fasta" \
    --accession-pairs "$W/04_reconcile/accession_pairs.tsv" \
    --plsdb-identical-csv "$W/01_plsdb/nucc_identical.csv" --report "$W/test_report.txt"
