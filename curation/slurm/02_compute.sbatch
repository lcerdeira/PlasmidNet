#!/usr/bin/env bash
# PlasmidNet curation - COMPUTE steps (04 reconcile, 05 fingerprints, 06 de-duplication,
# 07 containment report, 08 platform, 09 quality filters, 10 final FASTA + tables).
# No network access is needed.  Requires the output of slurm/01_download.sbatch in the same WORKDIR.
#
# EVERY value containing CHANGEME is a placeholder.  Nothing here assumes a particular cluster.
# Submit from the curation/ directory:   sbatch slurm/02_compute.sbatch
# To chain after the download job:       sbatch --dependency=afterok:<download job id> slurm/02_compute.sbatch
#
# Suggested values: 1 task, 8 CPUs, 16 GB memory, 4 h wall time (expected 1-2 h; see README,
# "Expected disk and time").  Only step 05 uses more than one CPU.
#
#SBATCH --job-name=plasmidnet_cur_compute
#SBATCH --partition=CHANGEME_PARTITION
#SBATCH --account=CHANGEME_ACCOUNT
#SBATCH --time=CHANGEME_HH:MM:SS
#SBATCH --mem=CHANGEME_MEMORY
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=CHANGEME_EXISTING_LOG_DIR/%x_%j.log
set -euo pipefail

# ---- placeholders to edit ------------------------------------------------------------------
export WORKDIR="CHANGEME_SCRATCH_PATH/plasmidnet_curation"   # same directory as the download job
# module load CHANGEME_PYTHON_MODULE            # or: source CHANGEME_VENV/bin/activate (python >= 3.9 + numpy)
# export NCBI_ACCESSIONS=CHANGEME/ncbi_accessions.txt   # must be the same list as in the download job
# Optional policy switches (defaults are described in the README):
# export PRIORITY="refseq,plsdb,version,accession"
# export DEDUP_ARGS="--rotation-policy circular-only"
# export QC_ARGS="--enforce-on all"
# export FINAL_ARGS="--gzip"
# ---------------------------------------------------------------------------------------------

export THREADS="${SLURM_CPUS_PER_TASK:-4}"
CURATION_DIR="${CURATION_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
case "$WORKDIR" in *CHANGEME*) echo "ERROR: edit the CHANGEME placeholders in this file first." >&2; exit 2 ;; esac
[ -x "$CURATION_DIR/run_all.sh" ] || { echo "ERROR: submit from the curation/ directory (or set CURATION_DIR)." >&2; exit 2; }

"$CURATION_DIR/run_all.sh" compute
