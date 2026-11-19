#!/usr/bin/env bash
# Archive module-run artifacts from results root into an attempt folder.
#
#   COMETHYL_ARCHIVE_DEST=run_minSize100_deepSplit1_bicor \
#   COMETHYL_ARCHIVE_COR=bicor \
#     bash archive_module_run.sh
#
#   COMETHYL_ARCHIVE_DEST=run_minSize100_deepSplit1 \
#   COMETHYL_ARCHIVE_COR=pearson \
#     bash archive_module_run.sh

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

OUT="$COMETHYL_OUT"
DEST_NAME="${COMETHYL_ARCHIVE_DEST:?Set COMETHYL_ARCHIVE_DEST (e.g. run_minSize100_deepSplit1)}"
COR_EXPECT="${COMETHYL_ARCHIVE_COR:?Set COMETHYL_ARCHIVE_COR to pearson or bicor}"
DEST="$OUT/$DEST_NAME"

if [[ ! -f "$OUT/Modules.rds" ]]; then
    echo "No Modules.rds in $OUT — nothing to archive." >&2
    exit 1
fi
if [[ ! -f "$OUT/PARAMS.txt" ]]; then
    echo "Missing $OUT/PARAMS.txt" >&2
    exit 1
fi
if ! grep -q "corType = ${COR_EXPECT}" "$OUT/PARAMS.txt"; then
    echo "PARAMS.txt does not contain 'corType = ${COR_EXPECT}'; aborting." >&2
    grep corType "$OUT/PARAMS.txt" || true
    exit 1
fi

mkdir -p "$DEST"
echo "Archiving ($COR_EXPECT) -> $DEST"

# Quote patterns so nullglob does not drop them at array-definition time;
# expand only under $OUT below.
MOVE_LIST=(
    "Modules.rds" "Modules.bed"
    "Soft_Power.rds" "Soft_Power_Plots.pdf" "Soft_Power_Plots.png"
    "PARAMS.txt" "RUN_NOTES.txt" "Best_Treatment_Hits.txt"
    "colData_used.csv" "trait_labels.csv" "sessionInfo.txt"
    "Region_Dendrograms.pdf" "Region_Dendrograms-*.png"
    "Module_ME_Dendrogram.pdf" "Module_ME_Dendrogram.png" "Module_ME_Dendrogram.rds"
    "Module_Correlation_Heatmap.pdf" "Module_Correlation_Heatmap.png" "Module_Correlation_Stats.txt"
    "Sample_ME_Dendrogram.pdf" "Sample_ME_Dendrogram.png" "Sample_ME_Dendrogram.rds"
    "Sample_ME_Heatmap.pdf" "Sample_ME_Heatmap.png"
    "Sample_Correlation_Heatmap.pdf" "Sample_Correlation_Heatmap.png"
    "ME_Trait_Correlation_Heatmap.pdf" "ME_Trait_Correlation_Heatmap.png" "ME_Trait_Correlation_Stats.txt"
    "Top_ME_Trait_Correlation_Heatmap.pdf" "Top_ME_Trait_Correlation_Heatmap.png"
    "Trait_Dendrogram.pdf" "Trait_Dendrogram.png" "Trait_Dendrogram.rds"
    "Rplots.pdf"
    "*_ME_*.pdf" "*_ME_*.png"
    "*_Module_Methylation_*.pdf" "*_Module_Methylation_*.png"
    "*_Module_Meth_ME_Panel.pdf" "*_Module_Meth_ME_Panel.png"
    "*_Sample_Dendrogram_by_Meth.pdf" "*_Sample_Dendrogram_by_Meth.png"
)

shopt -s nullglob
for pat in "${MOVE_LIST[@]}"; do
    for f in "$OUT"/$pat; do
        [[ -e "$f" ]] || continue
        base=$(basename "$f")
        [[ "$base" == "RUNS_INDEX.txt" ]] && continue
        mv -f "$f" "$DEST/"
        echo "  moved $base"
    done
done
shopt -u nullglob

if [[ -f "$OUT/Filtered_Regions.txt" && ! -f "$DEST/Filtered_Regions.txt" ]]; then
    cp -f "$OUT/Filtered_Regions.txt" "$DEST/"
    echo "  copied Filtered_Regions.txt"
fi

# Label first PARAMS line
if [[ -f "$DEST/PARAMS.txt" ]]; then
    sed -i "1s|^run:.*|run: ${DEST_NAME} (deepSplit=1, minModuleSize=100, mergeCutHeight=0.25, corType=${COR_EXPECT})|" \
        "$DEST/PARAMS.txt" || true
fi

echo "Done. Modules.rds -> $DEST/Modules.rds"
ls -lh "$DEST/Modules.rds" "$DEST/PARAMS.txt" "$DEST/Best_Treatment_Hits.txt"
ls "$DEST"/*_Module_Meth_ME_Panel.pdf 2>/dev/null | wc -l | awk '{print "Meth/ME panels:", $1}'
