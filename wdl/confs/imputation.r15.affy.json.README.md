# imputation.r15.affy.json

Inputs for the R15 axiom chip QC + imputation run (`wdl/qc_imputation.wdl`).

In R15 there was one new genotyping batch, and between R14 and R15 we reimproved PAR2 region QC and imputation.
To make it easier for any future releases, the full QC+imputation pipeline was run for R15 Affy data instead of complex patching of existing chip and imputed data.

The pipeline was first run with `qc_imputation.run_imputation` and `qc_imputation.merge_imputed_batches` set to false in `imputation.r15.affy.json` to only run QC.
Then both were set to true and the pipeline was rerun to include imputation. The workflow id is `6ec97a13-d1bf-472b-9d0a-12592f7b60f3` on cromwell-fg-4.

This lists what differs from the previous releases' confs,
`imputation.r12.affy.json` and `imputation.qc_only.r13.affy.json`.
All QC thresholds are the same as previously.

## Release-specific inputs

| input | R15 value | note |
|---|---|---|
| `vcf_loc` | `gs://r15-data/qc_imputation/inputs/affy/r15_affy_vcf_loc` | `same as previously + the new batch` |
| `exclude_samples_loc` | `gs://r15-data/qc_imputation/inputs/affy/r15_affy_exclude_samples_loc_sca` | `empty list for the new batch as no "basic QC" (a legacy QC step before this pipeline) was run for the new batch` |
| `ignore_panel_comparison_regions_loc` | `gs://r15-data/qc_imputation/inputs/affy/r15_ignore_panel_comparison_regions_affy_loc` | `empty list for the new batch` |
| `duplicate_samples` | `gs://r15-data/new_batch/finngen_R15_duplicate_list.txt` | `from data/sandbox team` |
| `exclude_denials` | `gs://r15-data/new_batch/finngen_R15_finngenid_exclusion_list.txt` | `from data/sandbox team` |
| `batch_qc.ssn_sex` | `gs://r15-data/new_batch/finngen_R15_individuals_and_gender.txt` | `from data/sandbox team` |
| `batch_qc.ignore_sexcheck_samples` | `gs://r12-data/qc_imputation/inputs/affy/finngen_R12_sca_no_XX_XY_Undetermined.tsv` | `Known sex chromosome variation samples to exclude from sex check; R12, R13 and R14 used the R11 list` |

## Reference panel

Due to a PAR2 region fix in the imputation panel, reference panel inputs changed:

| input | R12 | R13 | R15 |
|---|---|---|---|
| `panel_bed` | `sisu4.2/plink/sisu4.2.bed` | `fixed_PAR_X/plink/sisu4.2.v2.bed` | `fixed_PAR_X/plink/sisu4.2.v3.bed` |
| `post_imputation.ref_panel_freq` | `SISu_v4.2_all_chrs_format.frq` | `sisu4.2.v2.afreq2` | `sisu4.2.v3.afreq2` |
| `imputation.ref_panel_PAR` | not set | `Sisu4.2.chrX.v2.XPAR` | `Sisu4.2.chrX.v3.XPAR` |
| `imputation.ref_panel_nonPAR` | not set | `Sisu4.2.chrX.v2.nonXPAR` | `Sisu4.2.chrX.v2.nonXPAR` (same) |
| `ref_panel` | chr 1-23 | chr 1-23 (23 = `v2.X_MERGED`) | chr 1-22 only |

- v3 is the panel with the new PAR2.
- `ref_panel` now has no entry for 23 because chrX is imputed from
  `ref_panel_PAR` and `ref_panel_nonPAR`.

## Other changes

- `vcf_to_bed.exclude_probes` is set back
  (`gs://r12-data/chip_qc/exclude_probes_list.txt`); R13 didn't have it.
- `merge_in_chunks.docker` is `vcf-fusion:a9b934d`, as in R12 (R13 used `6bc567a` but it didn't work now, worth looking at).
