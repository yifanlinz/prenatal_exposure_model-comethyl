#!/usr/bin/env bash
# Paths for the sex-stratified consensus comethyl run.
#
# Sources the prelim config for the shared library, scratch tree, CpG
# reports, and sample table, then points outputs at 03_consensus-module.

CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PRELIM_DIR="$(cd "$CONFIG_DIR/../02_prelim" && pwd)"

# shellcheck disable=SC1091
source "$PRELIM_DIR/config.sh"

# Prelimin config sets COMETHYL_OUT to 02_prelim/results. Always replace it.
# Override this run with COMETHYL_CONSENSUS_OUT, not COMETHYL_OUT.
export COMETHYL_SCRIPTS="$CONFIG_DIR"
export COMETHYL_PRELIM_SCRIPTS="$PRELIM_DIR"
export COMETHYL_OUT="${COMETHYL_CONSENSUS_OUT:-$COMETHYL_SCRATCH/03_consensus-module/results}"

# Sample table stays the prelim one (single source for this cohort).
export COMETHYL_SAMPLE_INFO="${COMETHYL_SAMPLE_INFO:-$PRELIM_DIR/sample_info.csv}"
