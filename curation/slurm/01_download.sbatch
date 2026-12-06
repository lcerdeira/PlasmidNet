#!/usr/bin/env bash
# PlasmidNet curation - DOWNLOAD steps (01 PLSDB from Figshare, 02 NCBI metadata, 03 NCBI FASTA).
#
# This job needs OUTBOUND HTTPS (api.figshare.com, ndownloader.figshare.com and the storage host it
# redirects to, eutils.ncbi.nlm.nih.gov).  On many clusters compute nodes have no internet access:
# use the partition / node type your site provides for data transfer, or run the same command
# interactively where that is permitted:   WORKDIR=... ./run_all.sh download
#
# EVERY value containing CHANGEME is a placeholder.  Nothing here assumes a particular cluster.
# Submit from the curation/ directory:   sbatch slurm/01_download.sbatch
#
# Suggested values: 1 task, 1 CPU, 4 GB memory, 12 h wall time (measured throughput points to
# 2-4 h without an NCBI API key; the job can be resubmitted and continues where it stopped).
#
#SBATCH --job-name=plasmidnet_cur_download
#SBATCH --partition=CHANGEME_PARTITION_WITH_INTERNET
#SBATCH --account=CHANGEME_ACCOUNT
#SBATCH --time=CHANGEME_HH:MM:SS
#SBATCH --mem=CHANGEME_MEMORY
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=CHANGEME_EXISTING_LOG_DIR/%x_%j.log
set -euo pipefail

# ---- placeholders to edit ------------------------------------------------------------------
export WORKDIR="CHANGEME_SCRATCH_PATH/plasmidnet_curation"   # about 50 GB, outside the repository
# module load CHANGEME_PYTHON_MODULE            # or: source CHANGEME_VENV/bin/activate (python >= 3.9 + numpy)
# export NCBI_API_KEY=...                       # optional; set it in your environment, never in this file
# export NCBI_EMAIL=...                         # optional; idem
# export NCBI_ACCESSIONS=CHANGEME/ncbi_accessions.txt   # optional; default <repo>/data/ncbi_accessions.txt
# ---------------------------------------------------------------------------------------------

CURATION_DIR="${CURATION_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
case "$WORKDIR" in *CHANGEME*) echo "ERROR: edit the CHANGEME placeholders in this file first." >&2; exit 2 ;; esac
[ -x "$CURATION_DIR/run_all.sh" ] || { echo "ERROR: submit from the curation/ directory (or set CURATION_DIR)." >&2; exit 2; }

"$CURATION_DIR/run_all.sh" download
