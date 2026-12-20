#!/usr/bin/env bash
# Sex-stratified consensus comethylation network.
#
# Males are the reference. Autosomes only. CpG filter cov=3, perSample=0.75.
# Reference regions: covMin=20 and methSD=0.10, then keep a region only when
# both sexes are complete and both have methylation SD >= 0.10.
# Network: Pearson, deepSplit=2, minModuleSize=100, mergeCutHeight=0.25.
# Module-trait correlations: bicor, exposure traits only.
#
# The pooled covMin=10 / methSD=0.05 network was killed at 256G during
# soft-power (~1.0M regions). This job uses the same memory request and is
# resumable: rerun the same sbatch command after a kill.
#
#   sbatch /home/yfzlin/prenatal_exposure_model-comethyl/03_consensus-module/run_consensus.sh
#
#SBATCH --job-name=comethyl-consensus
#SBATCH --account=publicgrp
#SBATCH --partition=low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=256G
#SBATCH --time=24:00:00
#SBATCH --output=/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/logs/%x-%j.out
#SBATCH --error=/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/logs/%x-%j.err

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/03_consensus-module"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_OUT" "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/03_consensus-module/logs" \
    "$COMETHYL_OUT/males" "$COMETHYL_OUT/females" "$COMETHYL_OUT/shared"

if [[ ! -f "$COMETHYL_SAMPLE_INFO" ]]; then
    echo "Missing sample table: $COMETHYL_SAMPLE_INFO" >&2
    exit 1
fi
if [[ ! -d "$COMETHYL_DATA" ]]; then
    echo "Missing CpG report directory: $COMETHYL_DATA" >&2
    exit 1
fi
if [[ ! -d "$COMETHYL_LIB" ]] || ! ls "$COMETHYL_LIB"/comethyl >/dev/null 2>&1; then
    echo "comethyl is not installed in $COMETHYL_LIB" >&2
    echo "Run: bash /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/setup_env.sh" >&2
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
export COMETHYL_REGION_COVMIN="${COMETHYL_REGION_COVMIN:-20}"
export COMETHYL_JOINT_METH_SD="${COMETHYL_JOINT_METH_SD:-0.10}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "job:         ${SLURM_JOB_ID:-local}"
echo "host:        $(hostname)"
echo "data:        $COMETHYL_DATA"
echo "sample_info: $COMETHYL_SAMPLE_INFO"
echo "results:     $COMETHYL_OUT"
echo "library:     $COMETHYL_LIB"
echo "genome:      $COMETHYL_GENOME"
echo "cpus:        $COMETHYL_CPUS"
echo "covMin:      $COMETHYL_REGION_COVMIN"
echo "joint SD:    $COMETHYL_JOINT_METH_SD"

Rscript --vanilla "$SCRIPT_DIR/run_consensus.R"

echo "Consensus run finished. Results: $COMETHYL_OUT"
