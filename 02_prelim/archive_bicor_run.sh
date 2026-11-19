#!/usr/bin/env bash
# Wrapper: archive bicor attempt folder.
set -euo pipefail
SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
export COMETHYL_ARCHIVE_DEST="${COMETHYL_ARCHIVE_DEST:-run_minSize100_deepSplit1_bicor}"
export COMETHYL_ARCHIVE_COR="${COMETHYL_ARCHIVE_COR:-bicor}"
exec bash "$SCRIPT_DIR/archive_module_run.sh"
