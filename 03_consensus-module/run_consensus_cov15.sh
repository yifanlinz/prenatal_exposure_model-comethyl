#!/usr/bin/env bash
# Looser consensus run: covMin=15, methylation SD >= 0.075 in both sexes.
# 512G so the larger region set can get through soft-power and the network.
#
# Results go to work/03_consensus-module/results_covMin15_sd075/{males,females,shared}.
# The finished covMin=20 / SD 0.10 network in results/ is left in place.
# CpG-level BSseq objects and the unfiltered male region table are reused
# from that run via symlink. Region filtering and everything after it are new.
#
# Significant modules (nominal bicor p < 0.05) get panel, dendrogram, and
# treatment dotplot PNGs for both sexes under shared/modules/. The report is
# shared/Module_Discovery.pdf. Enrichment is a separate job.
#
#   sbatch /home/yfzlin/prenatal_exposure_model-comethyl/03_consensus-module/run_consensus_cov15.sh
#
#SBATCH --job-name=comethyl-consensus-cov15
#SBATCH --account=publicgrp
#SBATCH --partition=low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=512G
#SBATCH --time=48:00:00
#SBATCH --output=/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/logs/%x-%j.out
#SBATCH --error=/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/logs/%x-%j.err

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/03_consensus-module"
export COMETHYL_CONSENSUS_OUT="/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/results_covMin15_sd075"
export COMETHYL_REGION_COVMIN=15
export COMETHYL_JOINT_METH_SD=0.075
export COMETHYL_SIG_MODULE_FIGURES=1
export COMETHYL_SIG_P=0.05
# Home is ~21 GB. WGCNA's temporary TOMs for this region count do not fit there.
export COMETHYL_TOM_DIR="/quobyte/hgjigrp/Yifan/comethyl_cov15_wgcna"

# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

PREVIOUS_OUT="/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/results"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_OUT" "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/03_consensus-module/logs" \
    "$COMETHYL_OUT/males" "$COMETHYL_OUT/females" "$COMETHYL_OUT/shared"

link_reuse() {
    local src="$1"
    local dest="$2"
    if [[ -e "$src" && ! -e "$dest" && ! -L "$dest" ]]; then
        ln -s "$src" "$dest"
        echo "reuse: $dest"
    fi
}

# Same CpG filter as the covMin=20 run. Do not link Filtered_Regions.txt or
# any methylation matrix built from that stricter region filter.
link_reuse "$PREVIOUS_OUT/males/Unfiltered_BSseq.rds" "$COMETHYL_OUT/males/Unfiltered_BSseq.rds"
link_reuse "$PREVIOUS_OUT/males/Filtered_BSseq.rds" "$COMETHYL_OUT/males/Filtered_BSseq.rds"
link_reuse "$PREVIOUS_OUT/males/Unfiltered_Regions.txt" "$COMETHYL_OUT/males/Unfiltered_Regions.txt"
link_reuse "$PREVIOUS_OUT/males/CpG_Totals.txt" "$COMETHYL_OUT/males/CpG_Totals.txt"
link_reuse "$PREVIOUS_OUT/males/Region_Totals.txt" "$COMETHYL_OUT/males/Region_Totals.txt"
link_reuse "$PREVIOUS_OUT/females/Unfiltered_BSseq.rds" "$COMETHYL_OUT/females/Unfiltered_BSseq.rds"
link_reuse "$PREVIOUS_OUT/females/Filtered_BSseq.rds" "$COMETHYL_OUT/females/Filtered_BSseq.rds"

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
echo "results:     $COMETHYL_OUT"
echo "covMin:      $COMETHYL_REGION_COVMIN"
echo "joint SD:    $COMETHYL_JOINT_METH_SD"
echo "memory:      ${SLURM_MEM_PER_NODE:-512G}"
echo "sig figures: $COMETHYL_SIG_MODULE_FIGURES (p < $COMETHYL_SIG_P)"
echo "tom dir:     $COMETHYL_TOM_DIR"

Rscript --vanilla "$SCRIPT_DIR/run_consensus.R"
python3 "$SCRIPT_DIR/make_module_discovery_pdf.py" "$COMETHYL_OUT"

echo "Consensus covMin=15 run finished. Results: $COMETHYL_OUT"
