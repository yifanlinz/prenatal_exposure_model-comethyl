#!/usr/bin/env bash
# Shared paths for the prenatal-exposure comethyl prelim run.
#
# Sourced by setup_env.sh and run_prelim.sh. Override any variable in the
# environment before sourcing this file.
CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export COMETHYL_SCRIPTS="${COMETHYL_SCRIPTS:-$CONFIG_DIR}"

# Working tree for the R library, caches, temp files, and analysis outputs.
# Home is only ~20 GB; override this once a writable group path is available.
export COMETHYL_SCRATCH="${COMETHYL_SCRATCH:-/home/yfzlin/prenatal_exposure_model-comethyl/work}"

export COMETHYL_LIB="${COMETHYL_LIB:-$COMETHYL_SCRATCH/R_lib/4.4}"
export COMETHYL_CACHE="${COMETHYL_CACHE:-$COMETHYL_SCRATCH/cache}"
export COMETHYL_TMP="${COMETHYL_TMP:-$COMETHYL_SCRATCH/tmp}"
export COMETHYL_OUT="${COMETHYL_OUT:-$COMETHYL_SCRATCH/02_prelim/results}"

# Bismark CpG reports (read-only lab data on quobyte).
export COMETHYL_DATA="${COMETHYL_DATA:-/quobyte/hgjigrp/Yifan/EMSeq_cytosine_reports}"

# Combined sample table built by load_sample_tables.R.
export COMETHYL_SAMPLE_INFO="${COMETHYL_SAMPLE_INFO:-$CONFIG_DIR/sample_info.csv}"

# Mouse genome build used by annotateModule / enrichModule.
export COMETHYL_GENOME="${COMETHYL_GENOME:-mm10}"
