#!/usr/bin/env bash
# Mouse mm10 GREAT enrichment for a module-run folder.
#
# Pearson scenario A (default):
#   sbatch .../run_enrichment_scenarioA.sh
#
# Bicor scenario A:
#   sbatch --export=ALL,COMETHYL_ENRICH_RUN=run_minSize100_deepSplit1_bicor,COMETHYL_ENRICH_MODULES=turquoise,blue,brown \
#     .../run_enrichment_scenarioA.sh
#
#SBATCH --job-name=comethyl-enrichA
#SBATCH --account=publicgrp
#SBATCH --partition=low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/logs/%x-%j.out
#SBATCH --error=/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/logs/%x-%j.err

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

export COMETHYL_ENRICH_RUN="${COMETHYL_ENRICH_RUN:-run_minSize100_deepSplit1}"
export COMETHYL_ENRICH_MODULES="${COMETHYL_ENRICH_MODULES:-turquoise,blue}"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_OUT" "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/02_prelim/logs"

set +e
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2

export R_LIBS_USER="$COMETHYL_LIB"
export R_LIBS="$COMETHYL_LIB"
export XDG_CACHE_HOME="$COMETHYL_CACHE"
export TMPDIR="$COMETHYL_TMP"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "job:      ${SLURM_JOB_ID:-local}"
echo "host:     $(hostname)"
echo "genome:   $COMETHYL_GENOME"
echo "run:      $COMETHYL_ENRICH_RUN"
echo "modules:  $COMETHYL_ENRICH_MODULES"
echo "results:  $COMETHYL_OUT/$COMETHYL_ENRICH_RUN"
echo "library:  $COMETHYL_LIB"

Rscript --vanilla "$SCRIPT_DIR/run_enrichment_scenarioA.R"

echo "Enrichment finished."
