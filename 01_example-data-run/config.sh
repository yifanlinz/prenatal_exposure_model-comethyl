#!/usr/bin/env bash
# Shared paths for the comethyl example.
#
# Sourced by setup_env.sh and run_example.sh. Override any variable in the
# environment before sourcing this file.

# Directory containing these scripts (the git checkout on home).
CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export COMETHYL_SCRIPTS="${COMETHYL_SCRIPTS:-$CONFIG_DIR}"

# Home is a 20 GB quota and is nearly full. The R library, GEO downloads,
# and analysis outputs go to the datalab group filesystem, which this
# account can write under the 2026-201a directory.
export COMETHYL_SCRATCH="${COMETHYL_SCRATCH:-/home/ctbrown/scratch3/2026-201a/yfzlin/prenatal_exposure_model-comethyl}"

# User library for packages that are not already in the cluster R module.
# The R/4.4.2 module otherwise sets R_LIBS_USER under $HOME.
export COMETHYL_LIB="${COMETHYL_LIB:-$COMETHYL_SCRATCH/R_lib/4.4}"

# Bismark CpG reports and the sample table built from GEO.
export COMETHYL_DATA="${COMETHYL_DATA:-$COMETHYL_SCRATCH/01_example-data-run/data}"

# Vignette outputs (rds, txt, pdf, bed).
export COMETHYL_OUT="${COMETHYL_OUT:-$COMETHYL_SCRATCH/01_example-data-run/results}"

# Caches and temp files. AnnotationHub and BiocFileCache follow XDG_CACHE_HOME.
export COMETHYL_CACHE="${COMETHYL_CACHE:-$COMETHYL_SCRATCH/cache}"
export COMETHYL_TMP="${COMETHYL_TMP:-$COMETHYL_SCRATCH/tmp}"

# Example cohort from the CpG-cluster vignette: male discovery samples in
# GSE140730. The public series currently has 68 of these (35 TD, 33 ASD).
# The vignette text says 74; the authors' exact 49-column sample_info.xlsx
# is not in the GitHub repo or in the GEO characteristics.
export COMETHYL_SAMPLE_SET="${COMETHYL_SAMPLE_SET:-Discovery}"
export COMETHYL_SEX="${COMETHYL_SEX:-M}"

# Optional cap for a short test. Empty means every sample in the cohort.
export COMETHYL_MAX_SAMPLES="${COMETHYL_MAX_SAMPLES:-}"

# If set to an existing xlsx, the run uses it instead of the GEO-derived table.
# Row names must be prefixes of the CpG-report filenames. Values must be numeric.
export COMETHYL_SAMPLE_INFO="${COMETHYL_SAMPLE_INFO:-}"
