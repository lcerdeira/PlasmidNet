#!/usr/bin/env bash
# PlasmidNet curation - installation check: the end-to-end test on ~275 real accessions plus
# synthetic rotated / reverse-complemented copies (about 1 minute, about 25 MB of downloads).
# Needs OUTBOUND HTTPS (Figshare and NCBI E-utilities), like the download job.
#
# EVERY value containing CHANGEME is a placeholder.  Nothing here assumes a particular cluster.
# Submit from the curation/ directory:   sbatch slurm/00_subset_test.sbatch
# Suggested values: 1 task, 2 CPUs, 4 GB memory, 00:20:00.
#
#SBATCH --job-name=plasmidnet_cur_test
#SBATCH --partition=CHANGEME_PARTITION_WITH_INTERNET
#SBATCH --account=CHANGEME_ACCOUNT
#SBATCH --time=CHANGEME_HH:MM:SS
#SBATCH --mem=CHANGEME_MEMORY
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=CHANGEME_EXISTING_LOG_DIR/%x_%j.log
set -euo pipefail

# ---- placeholders to edit ------------------------------------------------------------------
TEST_WORKDIR="CHANGEME_SCRATCH_PATH/plasmidnet_curation_test"   # about 150 MB, outside the repository
# module load CHANGEME_PYTHON_MODULE            # or: source CHANGEME_VENV/bin/activate (python >= 3.9 + numpy)
# ---------------------------------------------------------------------------------------------

CURATION_DIR="${CURATION_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
case "$TEST_WORKDIR" in *CHANGEME*) echo "ERROR: edit the CHANGEME placeholders in this file first." >&2; exit 2 ;; esac
[ -f "$CURATION_DIR/tests/run_subset_test.sh" ] || { echo "ERROR: submit from the curation/ directory (or set CURATION_DIR)." >&2; exit 2; }

THREADS="${SLURM_CPUS_PER_TASK:-2}" bash "$CURATION_DIR/tests/run_subset_test.sh" "$TEST_WORKDIR"
