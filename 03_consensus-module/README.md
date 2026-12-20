# Consensus module analysis

Sex-stratified consensus comethylation network for the mouse lung EMSeq
cohort. Modules are comethylation structure shared by males and females.
Exposure associations are tested afterward, separately in each sex.

This does not reuse the pooled network in `02_prelim`. Regions are defined
on males, then a region is kept only when both sexes can support it.

## Choices

| Choice | Value |
| --- | --- |
| Reference | Males (11 samples). Females (9) are aligned to the male CpG set. |
| Chromosomes | `chr1`–`chr19`. chrX, chrY, and chrM are not read. |
| CpG filter | `cov = 3`, `perSample = 0.75`, within each sex (vignette defaults). |
| Reference regions | `covMin = 20`, `methSD = 0.10`. |
| Joint filter | `joint_sd_all`: complete in both sexes and SD ≥ 0.10 in both. |
| PC adjustment | Within each sex, `getPCs()` + `adjustRegionMeth()` (v1). Exposures are not protected. |
| Network | Pearson, signed. One power for both sexes, capped at 30. |
| Modules | `deepSplit = 2`, `minModuleSize = 100`, `mergeCutHeight = 0.25`, `maxBlockSize = 20000`. |
| Module–trait | Bicor. Traits are the exposure columns only. |
| Annotation | `mm10`, GO MF/BP/CC + Mouse Phenotype. Opt-in. |

`joint_sd_all` is the worked example in the consensus vignette. The male
SD prefilter equals that threshold, so regions that fail in males are
dropped before female methylation is calculated. `COMETHYL_JOINT_SD_MODE=any`
switches to “SD ≥ 0.10 in either sex” and sets the male prefilter to
`methSD = 0`.

Females have no HDM samples, so `Treatment_HDM` is dropped in the female
trait table. Males keep all four exposure contrasts. PBS is the reference
level.

## Run

```bash
mkdir -p /home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/logs
sbatch /home/yfzlin/prenatal_exposure_model-comethyl/03_consensus-module/run_consensus.sh
```

A looser filter, covMin 15 and SD ≥ 0.075 in both sexes, is a separate run.
It does not replace the covMin 20 results:

```bash
sbatch 03_consensus-module/run_consensus_cov15.sh
```

That job asks for 512G and 48 hours. Output is
`work/03_consensus-module/results_covMin15_sd075/{males,females,shared}`.
CpG objects are reused from `results/`. Modules with a nominal bicor
p < 0.05 get a methylation panel, a sample dendrogram, and a treatment
dotplot for both sexes in `shared/modules/`. `shared/Module_Discovery.pdf`
lists those pairs, including the other sex’s bicor and p, and shows the
figures. Enrichment for those modules is submitted after the network
finishes and is written to `shared/enrichment/`.

The covMin 20 job asks for 256G and 24 hours on `low`. covMin 10 / SD 0.05
left about 850,000 joint regions and was killed at 256G during soft-power.
`covMin = 20` / SD 0.10 matches the pooled run that finished (about 43,000
regions). The script resumes from the last saved file, so a filter change
requires removing `Filtered_Regions.txt` and the methylation matrices
built from it.

Outputs go to `work/03_consensus-module/results/`:

| Path | Contents |
| --- | --- |
| `males/` | Reference CpGs, regions, adjusted methylation, soft-power, ME–trait |
| `females/` | CpGs aligned to males, adjusted methylation, soft-power, ME–trait |
| `shared/` | Joint regions, consensus modules, exposure hits from both sexes |
| `PARAMS.txt` / `RUN_NOTES.txt` | Parameters and the run summary |

Gene annotation and enrichment for the shared module colors:

```bash
sbatch 03_consensus-module/run_annotate_modules.sh
```

That uses local `rGREAT::great()` on mm10 (GO from `org.Mm.eg.db`, plus
Mouse Phenotype). The default module list is the exposure-hit colors in
`shared/Best_Treatment_Hits_bySex.txt`. Set
`COMETHYL_ENRICH_MODULES=all` to annotate every non-grey module, or pass
colors separated by `|`. Outputs go to `shared/enrichment/`. A
comma-separated list is truncated by `sbatch --export`.
`comethyl::annotateModule()` is not used; it calls the GREAT web API.

## Where the results are

`03_consensus-module/results` is a symlink to Hive group storage and is not tracked in git:
`/quobyte/hgjigrp/Yifan/prenatal_exposure_model-comethyl_results/03_consensus-module/`
(readable by members of `hgjigrp`).
