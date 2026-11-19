#!/usr/bin/env bash
# Run the prenatal-exposure CpG-cluster comethyl analysis.
#
# Uses EMSeq cytosine reports on quobyte and sample_info.csv from this folder.
# Does not download anything. Submit on a compute node; do not run the full
# cohort on a login node.
#
#   # one-time package install
#   bash /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/setup_env.sh
#
#   # analysis job (64G / 4 CPUs / 8h; soft-power needs headroom)
#   sbatch /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/run_prelim.sh
#
# Override the working tree when group storage is writable:
#   sbatch --export=ALL,COMETHYL_SCRATCH=/path/to/group/work run_prelim.sh
#
#SBATCH --job-name=comethyl-prelim
#SBATCH --account=publicgrp
#SBATCH --partition=high
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --output=/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/logs/%x-%j.out
#SBATCH --error=/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/logs/%x-%j.err

set -euo pipefail

# Slurm copies this batch script into /var/spool/slurmd/job*/slurm_script, so
# dirname("${BASH_SOURCE[0]}") is not the repo folder. Use the absolute path.
SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_OUT" "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/02_prelim/logs"

if [[ ! -f "$COMETHYL_SAMPLE_INFO" ]]; then
    echo "Missing sample table: $COMETHYL_SAMPLE_INFO" >&2
    echo "Run: Rscript $SCRIPT_DIR/load_sample_tables.R" >&2
    exit 1
fi
if [[ ! -d "$COMETHYL_DATA" ]]; then
    echo "Missing CpG report directory: $COMETHYL_DATA" >&2
    exit 1
fi
if [[ ! -d "$COMETHYL_LIB" ]] || ! ls "$COMETHYL_LIB"/comethyl >/dev/null 2>&1; then
    echo "comethyl is not installed in $COMETHYL_LIB" >&2
    echo "Run: bash $SCRIPT_DIR/setup_env.sh" >&2
    exit 1
fi

set +e
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2

export R_LIBS_USER="$COMETHYL_LIB"
export R_LIBS="$COMETHYL_LIB"
export XDG_CACHE_HOME="$COMETHYL_CACHE"
export TMPDIR="$COMETHYL_TMP"
export COMETHYL_CPUS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "job:         ${SLURM_JOB_ID:-local}"
echo "host:        $(hostname)"
echo "account:     ${SLURM_JOB_ACCOUNT:-local}"
echo "data:        $COMETHYL_DATA"
echo "sample_info: $COMETHYL_SAMPLE_INFO"
echo "results:     $COMETHYL_OUT"
echo "library:     $COMETHYL_LIB"
echo "genome:      $COMETHYL_GENOME"
echo "cpus:        $COMETHYL_CPUS"

Rscript --vanilla "$SCRIPT_DIR/run_cpg_cluster.R"

echo "Prelim run finished. Results: $COMETHYL_OUT"
