<p align="center">
    <img src="canarylogo.png" alt="Canary v2.0 logo">
</p>

# Canary v2.0

## Introduction

Canary is a bioinformatics tool originally published (v1.0) in BMC Bioinformatics (<https://link.springer.com/article/10.1186/s12859-022-04822-8>) that converts legacy MaCH and minimac dosage files (`.dose` and `.info`) into dosage-preserving PLINK 2 files (`.pgen`, `.pvar`, `.psam`), with optional PLINK 1 hard-call export. The container also includes software commonly used for GWAS.

> **What's new in v2.0:**
> - **Dosage-preserving PLINK 2 pipeline:** primary output is now `.pgen`/`.pvar`/`.psam` (preserving continuous `0–2` imputed dosages and merging cohorts via `plink2 --pmerge-list` with automatic swapped-allele alignment), with opt-in `-b` for legacy PLINK 1 `.bed`/`.bim`/`.fam` hard calls.
> - **Stronger input & QC checks:** validates `.info` markers and alleles across consent groups, flags SNPs failing `Rsq` (`-r`, default `0.8`) in any consent group or dataset, enforces `.dose`/`.info` dimensions, rejects duplicate sample IDs on merge, and adds optional chrX (`-x`) and palindromic SNP exclusion (`-P`).
> - **Modernized container & tutorial:** upgraded `canary-container.def` to **Ubuntu 24.04 LTS** with Apptainer support, and updated `Tutorial-for-Phenotype-File.py` with baseline BMI/WHR, collider-free GWAS covariates, dummy-encoded `race`, and `NA` missing coding.

> **When to use Canary:** Canary is built for researchers working with legacy MaCH/minimac `.mldose` + `.mlinfo` cohorts (such as dbGaP Women's Health Initiative [WHI] datasets), which PLINK 2 cannot read directly. If your imputed data is already in modern **VCF/BCF** or **BGEN** format (e.g., TOPMed, Michigan Imputation Server, UK Biobank), you can import and analyze it directly with PLINK 2 without Canary.

Phenotype files are prepared separately. A WHI Python walkthrough is included (`Tutorial-for-Phenotype-File.py`). The conversion scripts do not build the phenotype file.

### Software Installed in Canary

The Canary container comes with software essential for performing GWAS analyses installed, including:

- PLINK 1.9
- PLINK 2
- BCFtools
- SRA Toolkit
- GCTA 1.93.2beta (`gcta` on `PATH`, symlinked to `/gcta/gcta_1.93.2beta/gcta64`)
- Python 3, with pandas and NumPy
- R, with GWASTools (Bioconductor), tidyverse, and qqman

Users are recommended to familiarise themselves with terms of use of the above software before using.

## System Requirements

In order to use Canary you must have **Apptainer** (the Linux Foundation open-source successor to Singularity) or Singularity installed on your system. To install Apptainer, follow the installation guide at <https://apptainer.org/docs/admin/main/installation.html>. If your HPC still uses Singularity, substitute `singularity` for `apptainer` in all commands below.

Any operating system that has Apptainer (or Singularity) installed can run Canary. This is because Canary utilises container technology and therefore does not need any other software installed on the system as it is installed in the container. The Canary container uses Ubuntu 24.04 LTS.

A Linux machine is the most straightforward place to install Apptainer and build the container.

Building the container typically takes 5–15 minutes (most R/CRAN dependencies are installed from Ubuntu 24.04 binary packages) and occupies approximately 1GB of space.

Total time from installation of Apptainer, building the container and moving it to an HPC environment is approximately 30–60 minutes, depending on upload and download speeds.

## Phenotype File Preparation

`convert-mac-module.sh` does not read the phenotype file. `correct-plinkfiles.sh` and `combine-datasets-module.sh` read the phenotype file (`.pfam` / `*_pheno.tsv`), while covariate files (`*_covar.tsv`) should be passed directly to downstream PLINK 2 analysis commands (e.g. `plink2 --glm --covar`). Prepare the phenotype and covariate files before running the import/combine scripts. An overview of the phenotype file generation process can be seen in the image below:

<p align="center">
    <img height="600" src="canary-images/phenotype-file.png" alt="Phenotype file preparation overview">
</p>

Automated preparation of the phenotype file is not part of Canary. `Tutorial-for-Phenotype-File.py` is a WHI walkthrough. Copy it and edit the copy. It demonstrates key epidemiological safeguards: using baseline (enrollment) BMI/WHR rather than post-diagnosis averages, keeping post-outcome survival variables (`PAN_CAN_MONTHS_SURVIVED`, `DECEASED`) out of case-control GWAS covariates, dummy-encoding nominal `race`, writing `NA` for missing covariates, and requiring adjudicated follow-up before coding a subject as a control.

The import scripts look for a phenotype file beside the genotype files. For a prefix or folder named `GARNET`, those names are `GARNET_pheno.tsv` (and `GARNET_covar.tsv` for downstream GWAS). The tutorial writes those names and updates `GARNET_allchr.pfam` with integer sex and case status.

## Genotype File Preparation

The main function of Canary is to convert mldose and mlinfo MaCH files into dosage-preserving PLINK 2 files (`.pgen`, `.pvar`, `.psam`). This can be achieved using the scripts provided whilst using the Canary environment.

An overview of the modules available can be seen in the image below:

<p align="center">
    <img width="850" src="canary-images/canary-overview.png" alt="Canary pipeline overview">
</p>

Run the scripts in this order:

1. `convert-mac-module.sh`, once per dataset. This validates `.info` consistency across consent groups, concatenates `.dose` files, flags low-quality SNPs across all consent groups, checks file dimensions, and writes `.pdat`, `.pfam`, and `.map` files. It does not run PLINK.
2. Then one of the following:
   - `combine-datasets-module.sh` when you have two or more datasets from the same study. This imports each dataset with real chromosome/position coordinates and merges them in PLINK 2 `.pgen` format (`plink2 --pmerge-list`), preserving full `0..2` dosages.
   - `correct-plinkfiles.sh` when you have one dataset. This imports that dataset into PLINK 2 `.pgen` format with real chromosome and position coordinates.

`combine-datasets-module.sh` cannot be used for a single dataset. `correct-plinkfiles.sh` is not needed after the combine script, because the combine script already imports and merges the datasets. Both scripts accept an optional `-b` flag if you also need legacy PLINK 1 hard-called `.bed`/`.bim`/`.fam` files.

Each script stops at the first failed command. Run any script with `-h` to print its help.

## User Guide

Canary is an Apptainer (Singularity-compatible) container with the conversion scripts and GWAS tools inside it. To install and use it:

### Step 1: Install Apptainer

Install Apptainer (<https://apptainer.org/docs/admin/main/installation.html>) on your local machine before attempting to build the container. (If you already have Singularity installed, you can substitute `singularity` for `apptainer` in the commands below.)

Once installed, consult the Apptainer user guide at <https://apptainer.org/docs/user/main/> for detailed instructions.

NOTE: System Administrators can consult the Apptainer Admin guide at <https://apptainer.org/docs/admin/main/>.

### Step 2: Download Canary github repo

Download/clone the github repo to your local machine using the green 'Code' drop down menu at the top right of the Canary homepage.

or use the following command:

```bash
git clone https://github.com/anb94/Canary.git
```

### Step 3: Build the Canary container

Build the container with Apptainer. On Linux machines with unprivileged user namespaces enabled, `apptainer build` can often run without `sudo` (or with `--fakeroot`); otherwise build on a local machine with `sudo` (often unavailable on an HPC):

```bash
sudo apptainer build ~/Canary/Canary.sif ~/Canary/canary-container.def
```

The first path is where the container image is saved. The second path is `canary-container.def` from this repository. PLINK 1.9 and PLINK 2 are downloaded as the current build at the time you run this command.

> **Building behind a proxy or in mainland China:** The container build pulls `ubuntu:24.04` from Docker Hub and PLINK 1.9 / PLINK 2 binaries from `s3.amazonaws.com`, which may be blocked or unreliable without a proxy in mainland China. If you use an HTTP/HTTPS proxy, pass it through `sudo -E`:
>
> ```bash
> export http_proxy="http://your-proxy:port"
> export https_proxy="http://your-proxy:port"
> sudo -E apptainer build ~/Canary/Canary.sif ~/Canary/canary-container.def
> ```
>
> Alternatively, check the repository's [Releases](https://github.com/anb94/Canary/releases) page for a pre-built `Canary.sif` image, or build on a machine with open internet access and transfer `Canary.sif` via `scp`.

For help with this step or more detailed instructions, consult the Apptainer user guide at <https://apptainer.org/docs/user/main/>.

### Optional Step: Copying the container to HPC

If you wish to use this container on an HPC, copy the Canary folder and `Canary.sif` to the HPC using `scp`, for example:

```bash
scp -r ~/Canary HPC-username@10.10.0.2:/usr/Canary
```

How long this takes depends on the size of the image and the connection.

For help with this step you can read this article <https://linuxize.com/post/how-to-use-scp-command-to-securely-transfer-files/>.

Apptainer (or Singularity) must be installed on the HPC to run the image. If your HPC does not have it installed, contact your system administrator and share the Apptainer admin guide (<https://apptainer.org/docs/admin/main/>).

### Step 4: Using the Canary container

Once you have built (or downloaded) the container, start a shell inside it with:

```bash
apptainer shell ~/Canary/Canary.sif
```

Apptainer mounts your home directory by default, and R then looks there before the packages installed in the container. A host R library, such as `~/R/x86_64-pc-linux-gnu-library/`, can stop `GWASTools`, `tidyverse`, or `qqman` from loading. For R, start the container without that mount:

```bash
apptainer shell --no-home ~/Canary/Canary.sif
```

The conversion scripts do not use R, so they can run from a normal shell.

### Step 5: Using Canary's automated scripts

Once inside the container (step 4), you can run the script you desire to use.

Input dose files are named like `SHAREchr1aa.dose.c1`. A letter must come immediately after the chromosome number. Without it, a search for chromosome 1 also matches `chr10` through `chr19`. `aa` is African American and `ha` is Hispanic American. Info files from the first consent group are copied. They are expected to be the same across consent groups.

#### Module 1: Convert MaCH

`convert-mac-module.sh` validates `.info` marker/allele consistency across consent groups, concatenates `.dose` files, flags low-quality SNPs across all consent groups, checks `.dose`/`.info` dimensions, and writes PLINK dosage files (`.pdat`, `.pfam`, and `.map`). It does not run PLINK.

```bash
-c    Consent-group directory. Pass once per directory.
-n    Prefix for the output files.
-o    Output directory. A trailing slash is removed.
-r    Imputation Rsq cutoff for PREFIX_all_chr_lq_all_snps.txt (default: 0.8;
      e.g. -r 0.3 is common for dosage-based PLINK 2 GWAS).
-x    Include chromosome X in addition to autosomes 1-22.
-h    Print help.
```

Example:

```bash
~/Canary/convert-mac-module.sh -c ~/dbgap/WHI/SHARE/consentgroup1 -c ~/dbgap/WHI/SHARE/consentgroup2 -n SHARE -o ~/dbgap/WHI/SHARE
```

This writes `SHARE_chr1.dose` through `SHARE_chr22.dose` (plus `SHARE_chrX.dose` with `-x`), then `SHARE_allchr.pdat`, `SHARE_allchr.pfam`, and `SHARE_allchr.map`, in `~/dbgap/WHI/SHARE`. A second run deletes the previous chromosome dose files and resets `SHARE_qc-checklength.log` before concatenating again, so consent groups are not stacked twice.

#### Module 2: Combine datasets

`combine-datasets-module.sh` merges two or more datasets that are already harmonized, such as WHI sub-studies, into a dosage-preserving PLINK 2 fileset using `plink2 --pmerge-list`. It does not harmonize studies that were imputed separately. The folder name is the file prefix: a directory named `GARNET` must contain `GARNET_allchr.pdat`, `GARNET_allchr.pfam`, `GARNET_all_chr_lq_all_snps.txt`, and `GARNET_pheno.tsv` (plus `GARNET_allchr.map` from Module 1).

```bash
-d    Converted dataset directory. Pass once per dataset.
-o    Output directory for the merged files.
-n    Prefix for the merged output.
-P    Exclude strand-ambiguous palindromic (A/T and C/G) SNPs before merging.
-b    Also export legacy PLINK 1 hard-called files (PREFIX_merged_plink1.{bed,bim,fam}).
-t    PLINK 2 --hard-call-threshold used with -b (default: 0.1).
-h    Print this help.
```

Example:

```bash
~/Canary/combine-datasets-module.sh -d ~/dbgap/WHI/GARNET -d ~/dbgap/WHI/WHIMS -n WHI -o ~/processed_data/dbgap/WHI
```

The merged dosage-preserving PLINK 2 files are `WHI_merged_plink2.pgen`, `.pvar`, and `.psam` in `-o`. Before merging, the script rejects duplicate sample IDs across `-d` directories, intersects shared SNP IDs (allowing PLINK 2 to automatically align swapped `A1`/`A2` alleles and flip dosages), and excludes any SNP that failed the low-quality `Rsq` filter in any of the input datasets. Prefer the `.pgen` dosage files for GWAS; pass `-b` only if a legacy downstream tool requires PLINK 1 `.bed`/`.bim`/`.fam` hard calls.

#### Module 3: One dataset

`correct-plinkfiles.sh` is the single-dataset equivalent of Module 2. `-d` is the output directory from Module 1, and `-n` is the same prefix. For `-n SHARE`, that directory must contain:

- `SHARE_allchr.pdat`
- `SHARE_allchr.pfam`
- `SHARE_all_chr_lq_all_snps.txt`
- `SHARE_pheno.tsv`
- `SHARE_allchr.map` (written by Module 1; otherwise parsed from colon-delimited SNP IDs)

```bash
-d    Directory containing the converted dataset.
-n    Prefix passed to convert-mac-module.sh.
-b    Also export legacy PLINK 1 hard-called files (PREFIX_plink1.{bed,bim,fam}).
-t    PLINK 2 --hard-call-threshold used with -b (default: 0.1).
-h    Print help.
```

Example:

```bash
~/Canary/correct-plinkfiles.sh -d ~/dbgap/WHI/SHARE -n SHARE
```

The output PLINK 2 dosage files are `SHARE_plink2.pgen`, `.pvar`, and `.psam` (with native chromosome and position coordinates).

`single-dataset-correct-plinkfiles.sh` does the same PLINK 2 import without merging, naming files from each `-d` folder name rather than from `-n` (`-n` and `-o` apply only to the combined low-quality SNP summary list). Use `correct-plinkfiles.sh` unless you already named dataset directories to match those files.

#### Recommended Post-Conversion GWAS QC

Canary converts and merges dosage files, but **does not run downstream GWAS sample/variant QC**. Before running association tests, perform standard QC on the `.pgen` fileset inside the container, for example:

```bash
# 1. Verify or update sex (dose2plink defaults all samples to male=1 unless .pfam was updated)
plink2 --pfile WHI_merged_plink2 --update-sex sex_file.tsv --make-pgen --out WHI_sex

# 2. Variant & sample QC (MAF/MAC, HWE in controls, missingness)
plink2 --pfile WHI_sex --maf 0.01 --hwe 1e-6 --geno 0.02 --mind 0.02 --make-pgen --out WHI_qc

# 3. Remove duplicate / closely related individuals (2nd-degree cutoff)
plink2 --pfile WHI_qc --king-cutoff 0.0884 --make-pgen --out WHI_unrelated

# 4. Recompute PCs on LD-pruned variants in the merged cohort (recommended: 10-20 PCs)
plink2 --pfile WHI_unrelated --indep-pairwise 200 50 0.2 --out WHI_prune
plink2 --pfile WHI_unrelated --extract WHI_prune.prune.in --pca 10 approx --out WHI_pca

# 5. Run dosage-based GWAS (passing covariates and study/batch indicator via --covar)
plink2 --pfile WHI_unrelated --glm hide-covar --covar merged_covar_with_pcs.tsv --out WHI_gwas
```

### Smoke test (dummy MaCH files)

`testdata/` has a synthetic MaCH/minimac generator, an end-to-end smoke test runner, and Python unit tests for `Tutorial-for-Phenotype-File.py`. Run it inside the container:

```bash
apptainer exec ~/Canary/Canary.sif bash testdata/run_smoke_test.sh
```

See `testdata/README.md` for details.
