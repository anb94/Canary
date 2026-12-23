# Toy MaCH data and Canary smoke test

This directory contains a small, synthetic MaCH/minimac dosage dataset plus a
test runner and unit tests that exercise Canary's scripts and phenotype helper
functions. It is not a substitute for large real filesets.

The toy prefixes are bland demo labels: **TOYSET**, **DEMDAT**, **SIMSET**, and
**COMBSET**. They are not the name, acronym, or nickname of a real cohort,
biobank, or dbGaP study.

## What it covers

1. `convert-mac-module.sh` on **TOYSET**:
   - Two consent groups (`group_a`, `group_b`), autosomes 1–22 plus optional chrX (`-x`).
   - Cross-consent-group `.info` marker/allele consistency validation (and failure on mismatch).
   - Worst-case `Rsq` filtering across all consent groups (default `-r 0.8` and custom `-r 0.3`).
   - Hard-fail `.dose`/`.info` dimension QC.
   - `dose2plink` conversion and real `TOYSET_allchr.map` generation.
2. `correct-plinkfiles.sh` and `single-dataset-correct-plinkfiles.sh` on **TOYSET**:
   - Dosage-preserving PLINK 2 `.pgen/.pvar/.psam` output with native `CHROM`/`POS` and continuous `0..2` dosages (`0.05`, `0.25`, `0.85`, `1.15`, `1.85`) preserved with zero `NA`s.
   - Optional `-b` PLINK 1 hard-call export.
3. `combine-datasets-module.sh` on **DEMDAT** and **SIMSET** (merged as **COMBSET**):
   - Dosage-preserving merge via `plink2 --pmerge-list`.
   - Automatic alignment of swapped-allele shared variants (`1:150000` is `A/G` in `DEMDAT` and `G/A` in `SIMSET`).
   - Cross-dataset low-quality SNP exclusion (`1:200000` fails `Rsq < 0.8` in `DEMDAT` only and is excluded from both).
   - Isolation from leftover `*_snp-set.tsv` files in `-o` and rejection of duplicate sample IDs across datasets.
4. `test_phenotype_helpers.py`:
   - Unit tests for `Tutorial-for-Phenotype-File.py` (baseline BMI/WHR selection, multi-row form aggregation, control follow-up requirement, integer `sex`/`case`, exclusion of post-outcome colliders from GWAS covariates, dummy-encoded `race`, and `NA` missing coding).

## Commands

Run inside the Canary Singularity/Apptainer container (or on a host with `gawk`, `dose2plink`, `plink2`, and `python3` + `pandas`):

```bash
apptainer exec Canary.sif bash testdata/run_smoke_test.sh
```

Generated input lives in `testdata/dummy-mach/`. Script output and the text
report live in `testdata/work/` (gitignored).
