#!/usr/bin/env bash
# Rebuild scenario A with pearson adjacency (updated pipeline: no-grey
# cross-module plots + per-module meth/ME panels + sample dendrograms).
#
# Restores Pearson Soft_Power from the prior pearson attempt folder, forces
# Modules rebuild, clears plot outputs, submits run_prelim.sh.
#
#   bash /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/rerun_pearson_scenarioA.sh

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

OUT="$COMETHYL_OUT"
PEAR="$OUT/run_minSize100_deepSplit1"
STALE="$OUT/_stale_softpower_pearson_20261116"
DRY_RUN="${DRY_RUN:-0}"

mkdir -p "$OUT" "${COMETHYL_SCRATCH}/02_prelim/logs"

# Prefer Soft_Power from pearson attempt folder, else stale archive
SP_SRC=""
if [[ -f "$PEAR/Soft_Power.rds" ]]; then
    SP_SRC="$PEAR/Soft_Power.rds"
elif [[ -f "$STALE/Soft_Power.rds" ]]; then
    SP_SRC="$STALE/Soft_Power.rds"
else
    echo "No Pearson Soft_Power.rds found under $PEAR or $STALE" >&2
    echo "Will recompute soft power during the job (slower)." >&2
fi

echo "results: $OUT"
echo "soft_power_src: ${SP_SRC:-RECOMPUTE}"

echo "[1/3] Stage Pearson Soft_Power; remove Modules to force rebuild"
rm -f "$OUT/Modules.rds" "$OUT/Modules.bed"
if [[ -n "$SP_SRC" ]]; then
    cp -f "$SP_SRC" "$OUT/Soft_Power.rds"
    for ext in pdf png; do
        src_dir=$(dirname "$SP_SRC")
        if [[ -f "$src_dir/Soft_Power_Plots.$ext" ]]; then
            cp -f "$src_dir/Soft_Power_Plots.$ext" "$OUT/Soft_Power_Plots.$ext"
        fi
    done
fi

echo "[2/3] Clear module/plot outputs in results root"
rm -f \
    "$OUT"/Region_Dendrograms.pdf \
    "$OUT"/Region_Dendrograms-*.png \
    "$OUT"/Module_*.pdf \
    "$OUT"/Module_*.png \
    "$OUT"/Module_*.txt \
    "$OUT"/Module_*.rds \
    "$OUT"/Sample_ME_*.pdf \
    "$OUT"/Sample_ME_*.png \
    "$OUT"/Sample_ME_*.rds \
    "$OUT"/Sample_Correlation_*.pdf \
    "$OUT"/Sample_Correlation_*.png \
    "$OUT"/ME_Trait_*.pdf \
    "$OUT"/ME_Trait_*.png \
    "$OUT"/ME_Trait_*.txt \
    "$OUT"/Top_ME_*.pdf \
    "$OUT"/Top_ME_*.png \
    "$OUT"/Trait_Dendrogram.pdf \
    "$OUT"/Trait_Dendrogram.png \
    "$OUT"/Trait_Dendrogram.rds \
    "$OUT"/Best_Treatment_Hits.txt \
    "$OUT"/PARAMS.txt \
    "$OUT"/RUN_NOTES.txt \
    "$OUT"/colData_used.csv \
    "$OUT"/trait_labels.csv \
    "$OUT"/sessionInfo.txt \
    "$OUT"/*_ME_*.pdf \
    "$OUT"/*_ME_*.png \
    "$OUT"/*_Module_Methylation_*.pdf \
    "$OUT"/*_Module_Methylation_*.png \
    "$OUT"/*_Module_Meth_ME_Panel.pdf \
    "$OUT"/*_Module_Meth_ME_Panel.png \
    "$OUT"/*_Sample_Dendrogram_by_Meth.pdf \
    "$OUT"/*_Sample_Dendrogram_by_Meth.png \
    "$OUT"/Rplots.pdf

echo "[3/3] Submit scenario A (pearson adjacency)"
if [[ "$DRY_RUN" == "1" ]]; then
    echo "DRY_RUN=1: not submitting"
    exit 0
fi

JOB=$(sbatch --parsable \
    --export=ALL,COMETHYL_COR_TYPE=pearson,COMETHYL_DEEP_SPLIT=1,COMETHYL_MIN_MODULE_SIZE=100,COMETHYL_MERGE_CUT_HEIGHT=0.25 \
    "$SCRIPT_DIR/run_prelim.sh")
echo "submitted job $JOB"
echo "logs: ${COMETHYL_SCRATCH}/02_prelim/logs/comethyl-prelim-${JOB}.{out,err}"
echo "After completion archive with:"
echo "  COMETHYL_ARCHIVE_DEST=run_minSize100_deepSplit1 COMETHYL_ARCHIVE_COR=pearson \\"
echo "    bash $SCRIPT_DIR/archive_module_run.sh"
squeue -j "$JOB" -o '%.18i %.9P %.20j %.2t %.10M %R' || true
