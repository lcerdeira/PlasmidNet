#!/usr/bin/env bash
# PlasmidNet curation pipeline - run every step, or a selection, on any Linux/macOS machine.
#
#   WORKDIR=/path/with/50GB ./run_all.sh                 # all steps
#   WORKDIR=/path/with/50GB ./run_all.sh download        # steps 01 02 03 (need outbound HTTPS)
#   WORKDIR=/path/with/50GB ./run_all.sh compute         # steps 04 .. 10 (no network needed)
#   WORKDIR=/path/with/50GB ./run_all.sh 06 09 10        # any explicit selection
#
# Every step is restartable: re-running the same command continues where it stopped.
#
# Environment (all optional except WORKDIR)
#   WORKDIR            work directory, must be OUTSIDE the git repository (about 50 GB for the full run)
#   PYTHON             interpreter, default python3 (>= 3.9; numpy recommended, see README)
#   THREADS            processes for step 05, default 4
#   NCBI_API_KEY       NCBI API key: 10 requests/s instead of 3
#   NCBI_EMAIL         contact address sent to NCBI with each request (no address is stored in this repo)
#   PLASMIDNET_DB      SQLite database for step 00, default <repo>/data/plsdb.db (step 00 is skipped if absent)
#   NCBI_ACCESSIONS    accession list of the NCBI set; default: WORKDIR/00_db/ncbi_accessions.txt when step 00
#                      has run, otherwise <repo>/data/ncbi_accessions.txt
#   PLSDB_ACCESSIONS   accession list of the PLSDB set; default WORKDIR/01_plsdb/plsdb_accessions.txt (step 01)
#   PLSDB_SOURCE       figshare (default: the 2 GB sequences.fasta.bz2 of the PLSDB release) or
#                      eutils (fetch the PLSDB accessions from NCBI instead; meant for small tests)
#   PRIORITY           representative rule for duplicates, default plsdb,refseq,version,accession
#   DEDUP_ARGS         extra arguments for step 06, e.g. "--rotation-policy circular-only"
#   QC_ARGS            extra arguments for step 09, e.g. "--enforce-on all --disable title_patlas_origin_cds"
#   FINAL_ARGS         extra arguments for step 10, e.g. "--gzip"
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
: "${WORKDIR:?set WORKDIR to a directory outside the repository (about 50 GB free for the full run)}"
PY="${PYTHON:-python3}"
THREADS="${THREADS:-4}"
DB="${PLASMIDNET_DB:-$REPO/data/plsdb.db}"
PLSDB_SOURCE="${PLSDB_SOURCE:-figshare}"
PRIORITY="${PRIORITY:-plsdb,refseq,version,accession}"
DEDUP_ARGS="${DEDUP_ARGS:-}"
QC_ARGS="${QC_ARGS:-}"
FINAL_ARGS="${FINAL_ARGS:-}"
export PYTHONDONTWRITEBYTECODE=1      # keep the repository free of __pycache__

W="$WORKDIR"
case "$W" in /*) ;; *) W="$PWD/$W" ;; esac
case "$W/" in
  "$REPO"/*) echo "ERROR: WORKDIR ($W) is inside the repository ($REPO); choose a scratch directory." >&2; exit 2 ;;
esac
mkdir -p "$W"
W="$(cd "$W" && pwd)"

if [ "$#" -eq 0 ]; then set -- all; fi
STEPS=()
for a in "$@"; do
  case "$a" in
    all)      STEPS+=(00 01 02 03 04 05 06 07 08 09 10) ;;
    download) STEPS+=(01 02 03) ;;
    compute)  STEPS+=(04 05 06 07 08 09 10) ;;
    00|01|02|03|04|05|06|07|08|09|10) STEPS+=("$a") ;;
    *) echo "ERROR: unknown step '$a' (use 00..10, all, download or compute)" >&2; exit 2 ;;
  esac
done

say() { echo; echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
need() { [ -e "$1" ] || { echo "ERROR: $1 is missing - run step $2 first." >&2; exit 3; }; }

plsdb_acc() { echo "${PLSDB_ACCESSIONS:-$W/01_plsdb/plsdb_accessions.txt}"; }
ncbi_acc() {
  if [ -n "${NCBI_ACCESSIONS:-}" ]; then echo "$NCBI_ACCESSIONS"
  elif [ -s "$W/00_db/ncbi_accessions.txt" ]; then echo "$W/00_db/ncbi_accessions.txt"
  else echo "$REPO/data/ncbi_accessions.txt"; fi
}
plsdb_fasta() {
  if [ "$PLSDB_SOURCE" = "eutils" ]; then echo "$W/01_plsdb/eutils_fasta"; else echo "$W/01_plsdb/sequences.fasta.bz2"; fi
}
META="$W/02_metadata/metadata.tsv"

for s in "${STEPS[@]}"; do
  case "$s" in
  00)
    say "step 00 - accession-level overlap from the local database (no FASTA)"
    if [ -f "$DB" ]; then
      "$PY" "$HERE/01_download_plsdb.py" --out-dir "$W/01_plsdb" --skip-fasta
      "$PY" "$HERE/00_accession_overlap_from_db.py" --db "$DB" --ncbi-list "$REPO/data/ncbi_accessions.txt" \
          --plsdb-nuccore-csv "$W/01_plsdb/nuccore.csv" --out-dir "$W/00_db" \
          --report "$W/00_db/accession_overlap_report.md"
    else
      echo "database $DB not found - step 00 skipped (it is informative only; the other steps do not need it)"
    fi ;;
  01)
    say "step 01 - PLSDB release from Figshare (source: $PLSDB_SOURCE)"
    if [ "$PLSDB_SOURCE" = "eutils" ]; then
      "$PY" "$HERE/01_download_plsdb.py" --out-dir "$W/01_plsdb" --skip-fasta
    else
      "$PY" "$HERE/01_download_plsdb.py" --out-dir "$W/01_plsdb"
    fi ;;
  02)
    say "step 02 - NCBI metadata (esummary + GenBank header) for both sets"
    need "$(plsdb_acc)" 01; need "$(ncbi_acc)" 00
    echo "PLSDB accessions: $(plsdb_acc)"; echo "NCBI accessions:  $(ncbi_acc)"
    "$PY" "$HERE/02_fetch_ncbi_metadata.py" --accessions "$(plsdb_acc)" "$(ncbi_acc)" --out "$META"
    # one more pass over whatever failed (no-op when nothing failed)
    "$PY" "$HERE/02_fetch_ncbi_metadata.py" --accessions "$(plsdb_acc)" "$(ncbi_acc)" --out "$META" --retry-failed ;;
  03)
    say "step 03 - FASTA of the NCBI set from E-utilities"
    need "$(ncbi_acc)" 00
    [ -s "$META" ] || echo "note: $META not found - lengths will not be validated against NCBI"
    "$PY" "$HERE/03_download_ncbi_fasta.py" --accessions "$(ncbi_acc)" --out-dir "$W/03_ncbi_fasta" --metadata "$META"
    "$PY" "$HERE/03_download_ncbi_fasta.py" --accessions "$(ncbi_acc)" --out-dir "$W/03_ncbi_fasta" --metadata "$META" --retry-failed
    if [ "$PLSDB_SOURCE" = "eutils" ]; then
      need "$(plsdb_acc)" 01
      "$PY" "$HERE/03_download_ncbi_fasta.py" --accessions "$(plsdb_acc)" --out-dir "$W/01_plsdb/eutils_fasta" --metadata "$META"
      "$PY" "$HERE/03_download_ncbi_fasta.py" --accessions "$(plsdb_acc)" --out-dir "$W/01_plsdb/eutils_fasta" --metadata "$META" --retry-failed
    fi ;;
  04)
    say "step 04 - accession-level reconciliation"
    need "$(plsdb_acc)" 01; need "$(ncbi_acc)" 00; need "$META" 02
    "$PY" "$HERE/04_reconcile_accessions.py" --plsdb-accessions "$(plsdb_acc)" --ncbi-accessions "$(ncbi_acc)" \
        --metadata "$META" --plsdb-nuccore-csv "$W/01_plsdb/nuccore.csv" --out-dir "$W/04_reconcile" ;;
  05)
    say "step 05 - sequence store and rotation/strand-invariant fingerprints ($THREADS processes)"
    need "$(plsdb_fasta)" 01; need "$W/03_ncbi_fasta" 03
    "$PY" "$HERE/05_build_sequence_store.py" --plsdb-fasta "$(plsdb_fasta)" --ncbi-fasta "$W/03_ncbi_fasta" \
        --out-dir "$W/05_store" --threads "$THREADS" ;;
  06)
    say "step 06 - sequence-level de-duplication (priority: $PRIORITY)"
    need "$W/05_store/store.ok" 05; need "$META" 02
    # shellcheck disable=SC2086
    "$PY" "$HERE/06_dedup_sequences.py" --store "$W/05_store" --metadata "$META" --out-dir "$W/06_dedup" \
        --priority "$PRIORITY" $DEDUP_ARGS ;;
  07)
    say "step 07 - containment report: is PLSDB contained in the NCBI set?"
    need "$W/06_dedup/dup_groups.tsv" 06; need "$W/04_reconcile/accession_status.tsv" 04
    "$PY" "$HERE/07_containment_report.py" --store "$W/05_store" --dup-groups "$W/06_dedup/dup_groups.tsv" \
        --accession-status "$W/04_reconcile/accession_status.tsv" --out-dir "$W/07_containment" ;;
  08)
    say "step 08 - sequencing platform"
    need "$META" 02
    "$PY" "$HERE/08_sequencing_platform.py" --metadata "$META" --out-dir "$W/08_platform" ;;
  09)
    say "step 09 - quality filters"
    need "$W/05_store/store.ok" 05; need "$W/06_dedup/subsequence_hits.tsv" 06; need "$META" 02
    # shellcheck disable=SC2086
    "$PY" "$HERE/09_quality_filters.py" --store "$W/05_store" --metadata "$META" \
        --subsequence-hits "$W/06_dedup/subsequence_hits.tsv" --plsdb-nuccore-csv "$W/01_plsdb/nuccore.csv" \
        --out-dir "$W/09_qc" $QC_ARGS ;;
  10)
    say "step 10 - curated FASTA, per-accession table, summary"
    need "$W/06_dedup/dup_groups.tsv" 06; need "$W/09_qc/qc.tsv" 09; need "$W/08_platform/platform.tsv" 08
    # shellcheck disable=SC2086
    "$PY" "$HERE/10_finalize.py" --store "$W/05_store" --dup-groups "$W/06_dedup/dup_groups.tsv" \
        --qc "$W/09_qc/qc.tsv" --platform "$W/08_platform/platform.tsv" --metadata "$META" \
        --accession-status "$W/04_reconcile/accession_status.tsv" \
        --containment-stats "$W/07_containment/containment_stats.json" \
        --out-dir "$W/10_final" --priority "$PRIORITY" $FINAL_ARGS
    echo; echo "Results: $W/10_final/curation_summary.md, curated_records.tsv, curated_plasmids.fasta[.gz]" ;;
  esac
done
say "done: ${STEPS[*]}"
