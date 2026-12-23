#!/bin/bash
# Exit on the first failed command, including a failure in the middle of a pipeline.
set -eo pipefail

#### 
# This script converts MaCH and minimac mlinfo and mldose imputed data into PLINK compatible files.

Help()
{
   # Display help
    printf "
    Concatenate MaCH/minimac .dose files across consent groups and convert them\n"
    printf "    to PLINK dosage files (.pdat, .pfam, and .map). This script does not run PLINK.\n\n"
    printf "Usage:\n\n"
    echo "convert-mac-module.sh -c DIR [-c DIR ...] -n PREFIX -o OUTDIR [-r RSQ] [-x]"
    echo ""
    echo "-c    Consent-group directory. Pass once per directory."
    echo "      Expected names look like SHAREchr1aa.dose.c1 and SHAREchr1aa.info."
    echo "      A letter must come immediately after the chromosome number, as in SHAREchr1aa."
    echo "      Without that letter, chromosome 1 also matches chr10 through chr19."
    echo "      aa is African American and ha is Hispanic American."
    echo "-n    Prefix for the output files, for example SHARE. Writes SHARE_chrN.dose,"
    echo "      SHARE_allchr.pdat, SHARE_allchr.pfam, and SHARE_allchr.map in the output directory."
    echo "-o    Output directory. A trailing slash is removed."
    echo "-r    Imputation Rsq cutoff for PREFIX_all_chr_lq_all_snps.txt (default: 0.8;"
    echo "      e.g. pass -r 0.3 for dosage-based PLINK 2 GWAS)."
    echo "-x    Include chromosome X in addition to autosomes 1-22."
    echo "-h    Print this help."
    echo ""
    echo "The script stops at the first failed command, validates that .info marker"
    echo "lists and alleles match across consent groups, enforces dose/info dimensions,"
    echo "and flags SNPs failing Rsq in any consent group."
    echo ""
}

rsq_cutoff="0.8"
include_chrx=0

# input arguments
while getopts ":c:n:o:r:xh" option;
do
   case $option in
        c)
            consent_groups+=("$OPTARG")
            ;;
        n)
            dataset="$OPTARG"
            ;;
        o)
            out_dir="$OPTARG"
            ;;
        r)
            rsq_cutoff="$OPTARG"
            ;;
        x)
            include_chrx=1
            ;;
        h)
            Help
            exit 0
            ;;
        \?)
            printf "\nInvalid option passed: -$OPTARG. See usage below.\n"
            Help
            exit 1
            ;;
        :)
            printf "\nOption -$OPTARG requires an argument. See usage below.\n"
            Help
            exit 1
            ;;
   esac
done

# display help on passing no arguments
if [ $OPTIND -eq 1 ];
then
    Help
    exit 1
fi

# check all args given
if [ ${#consent_groups[@]} -eq 0 ] || [ -z "${dataset}" ] || [ -z "${out_dir}" ]
then
    printf "Error: Missing argument(s). See usage below.\n"
    Help
    exit 1
fi

# validate rsq_cutoff is a number in [0, 1]
if ! gawk -v r="${rsq_cutoff}" 'BEGIN { if (r !~ /^[0-9]*\.?[0-9]+$/ || (r + 0) < 0 || (r + 0) > 1) exit 1 }'; then
    printf "Error: -r Rsq threshold must be a number between 0 and 1 (got: %s).\n" "${rsq_cutoff}" >&2
    exit 1
fi

# sense check given consent directories exist
for idx in "${!consent_groups[@]}"
do
    consent_groups[$idx]="${consent_groups[$idx]%/}"
    dir="${consent_groups[$idx]}"
    if [ ! -d "$dir" ]
    then
        printf "\n\" %s \" does not seem to be a valid directory, " "$dir"
        printf "please check the directories passed with -c\n\n"
        exit 1
    fi
done

out_dir="${out_dir%/}"

chroms=()
for ((c=1; c<=22; c++)); do
    chroms+=("$c")
done
if [ "${include_chrx}" -eq 1 ]; then
    chroms+=("X")
fi

# display a helpful message of inputs
printf "\nUsing specified arguments:\n"
printf "\nConsent directories:\n"

for dir in "${consent_groups[@]}"
do
    printf "\t %s\n" "$dir"
done

printf "\nName prefix: %s\n" "$dataset"
printf "Output directory: %s\n" "$out_dir"
printf "Rsq cutoff (-r): %s\n" "$rsq_cutoff"
printf "Include chrX (-x): %s\n" "$([ "${include_chrx}" -eq 1 ] && echo yes || echo no)"

d2p="${out_dir}"/"${dataset}"_d2p
mkdir -p "${d2p}"
printf "\nUsing intermediate dose2plink directory: %s\n\n" "$d2p"

shopt -s nullglob

# Helper: match chromosome files for autosomes (1-22) or X.
# [a-z] requires a letter immediately after the chromosome number so chr1 does
# not match chr10-chr19.
chr_dose_files() {
    local dir="$1"
    local chr="$2"
    local matches=()
    if [ "$chr" = "X" ]; then
        matches=("${dir}"/*chr[Xx][a-z]*.dose*)
    else
        matches=("${dir}"/*chr"${chr}"[a-z]*.dose*)
    fi
    if [ "${#matches[@]}" -gt 0 ]; then
        printf '%s\n' "${matches[@]}"
    fi
}

chr_info_files() {
    local dir="$1"
    local chr="$2"
    local matches=()
    if [ "$chr" = "X" ]; then
        matches=("${dir}"/*chr[Xx][a-z]*.info*)
    else
        matches=("${dir}"/*chr"${chr}"[a-z]*.info*)
    fi
    if [ "${#matches[@]}" -gt 0 ]; then
        printf '%s\n' "${matches[@]}"
    fi
}


# Prepare genotype data #


## Step 1: Validate .info files across consent groups and concatenate .dose files ##

for chr in "${chroms[@]}"; do
    rm -f "${out_dir}"/"${dataset}"_chr"${chr}".dose

    mapfile -t ref_infos < <(chr_info_files "${consent_groups[0]}" "${chr}")
    if [ "${#ref_infos[@]}" -ne 1 ]; then
        printf "Error: expected exactly 1 .info file for chromosome %s in %s (found %d).\n" \
            "${chr}" "${consent_groups[0]}" "${#ref_infos[@]}" >&2
        exit 1
    fi
    ref_info="${ref_infos[0]}"

    echo "Copying ${dataset} info file for chromosome ${chr}"
    cp "${ref_info}" "${out_dir}"/"${dataset}"_chr"${chr}".info

    # Verify every additional consent group has the exact same marker IDs, order,
    # and Al1/Al2 alleles before concatenating .dose rows.
    for ((g=1; g<${#consent_groups[@]}; g++)); do
        mapfile -t other_infos < <(chr_info_files "${consent_groups[$g]}" "${chr}")
        if [ "${#other_infos[@]}" -ne 1 ]; then
            printf "Error: expected exactly 1 .info file for chromosome %s in %s (found %d).\n" \
                "${chr}" "${consent_groups[$g]}" "${#other_infos[@]}" >&2
            exit 1
        fi
        other_info="${other_infos[0]}"
        if ! cmp -s <(gawk '{print $1,$2,$3}' "${ref_info}") <(gawk '{print $1,$2,$3}' "${other_info}"); then
            printf "Error: .info mismatch for chromosome %s between %s and %s (SNP IDs, marker order, or Al1/Al2 alleles differ).\n" \
                "${chr}" "${ref_info}" "${other_info}" >&2
            exit 1
        fi
    done

    for i in "${consent_groups[@]}"; do
        mapfile -t dose_matches < <(chr_dose_files "${i}" "${chr}")
        if [ "${#dose_matches[@]}" -eq 0 ]; then
            printf "Error: no .dose file found for chromosome %s in %s.\n" "${chr}" "${i}" >&2
            exit 1
        fi
        echo "Concatenating ${dataset} consent group ${i} for chromosome ${chr}"
        cat "${dose_matches[@]}" >> "${out_dir}"/"${dataset}"_chr"${chr}".dose
    done
done
echo "Completed Concatenating ${dataset} Consent Groups"


## Step 2: Identify low quality SNPs across all consent groups ##

# Flag a SNP if its imputation Rsq (column 7) falls below threshold in ANY consent group.
rm -f "${out_dir}"/"${dataset}"_all_chr_lq03_snps.txt \
      "${out_dir}"/"${dataset}"_all_chr_lq08_snps.txt \
      "${out_dir}"/"${dataset}"_all_chr_lq_all_snps.txt

for chr in "${chroms[@]}"; do
    echo "Generating low quality SNPs for ${dataset} chromosome ${chr}"
    chr_infos=()
    for i in "${consent_groups[@]}"; do
        mapfile -t g_infos < <(chr_info_files "${i}" "${chr}")
        chr_infos+=("${g_infos[0]}")
    done

    gawk 'FNR > 1 && ($7 + 0) < 0.3 { print $1 }' "${chr_infos[@]}" | sort -u > "${out_dir}"/"${dataset}"_chr"${chr}"_lq03_snps.txt
    gawk 'FNR > 1 && ($7 + 0) < 0.8 { print $1 }' "${chr_infos[@]}" | sort -u > "${out_dir}"/"${dataset}"_chr"${chr}"_lq08_snps.txt
    gawk -v thr="${rsq_cutoff}" 'FNR > 1 && ($7 + 0) < thr { print $1 }' "${chr_infos[@]}" | sort -u > "${out_dir}"/"${dataset}"_chr"${chr}"_lq_cutoff_snps.txt

    cat "${out_dir}"/"${dataset}"_chr"${chr}"_lq03_snps.txt >> "${out_dir}"/"${dataset}"_all_chr_lq03_snps.txt
    cat "${out_dir}"/"${dataset}"_chr"${chr}"_lq08_snps.txt >> "${out_dir}"/"${dataset}"_all_chr_lq08_snps.txt
    cat "${out_dir}"/"${dataset}"_chr"${chr}"_lq_cutoff_snps.txt >> "${out_dir}"/"${dataset}"_all_chr_lq_all_snps.txt
done
sort -u -o "${out_dir}"/"${dataset}"_all_chr_lq03_snps.txt "${out_dir}"/"${dataset}"_all_chr_lq03_snps.txt
sort -u -o "${out_dir}"/"${dataset}"_all_chr_lq08_snps.txt "${out_dir}"/"${dataset}"_all_chr_lq08_snps.txt
sort -u -o "${out_dir}"/"${dataset}"_all_chr_lq_all_snps.txt "${out_dir}"/"${dataset}"_all_chr_lq_all_snps.txt
echo "Completed collecting low quality SNPs (active cutoff Rsq < ${rsq_cutoff})"


## Step 3: Check input file dimensions (Quality control) ##

# For each chromosome, .info has (header + N SNPs) rows and every .dose row must have
# (FID->IID, MLDOSE, and N dosages) = info_rows + 1 columns.
rm -f "${out_dir}"/"${dataset}"_qc-checklength.log
for chr in "${chroms[@]}"; do
    echo "Checking dose and info dimensions for Chromosome ${chr}"
    info=$(gawk 'END{print NR}' "${out_dir}"/"${dataset}"_chr"${chr}".info)
    expected_dose_cols=$((info + 1))
    if ! gawk -v exp_nf="${expected_dose_cols}" -v chr="${chr}" '
        NF != exp_nf {
            printf "Error: Chromosome %s .dose row %d has %d columns, expected %d (info rows + 1).\n", chr, NR, NF, exp_nf > "/dev/stderr"
            exit 1
        }
        END {
            if (NR == 0) {
                printf "Error: Chromosome %s .dose file is empty.\n", chr > "/dev/stderr"
                exit 1
            }
        }
    ' "${out_dir}"/"${dataset}"_chr"${chr}".dose; then
        exit 1
    fi
    dose=$(gawk 'END{print NF}' "${out_dir}"/"${dataset}"_chr"${chr}".dose)
    echo "Chromosome '${chr}' info has '${info}' rows and dose has '${dose}' columns" >> "${out_dir}"/"${dataset}"_qc-checklength.log
done


## Step 4: Convert MaCH or minimac input files into PLINK compatible dosage files ##

# Use dose2plink to convert .dose and .info to .pdat and .pfam:
for chr in "${chroms[@]}"; do
    echo "Converting .info and .dose for Chromosome ${chr}"
    dose2plink -m 15000 --dose "${out_dir}"/"${dataset}"_chr"${chr}".dose --info "${out_dir}"/"${dataset}"_chr"${chr}".info -gz 0 --out "${d2p}"/"${dataset}"_chr"${chr}"
done

echo "Completed dose2plink conversion"


## Step 5: Combine chromosomes into a single .pdat, .pfam, and chromosome/position .map ##

rm -f "${out_dir}"/"${dataset}"_allchr.pdat "${out_dir}"/"${dataset}"_allchr.map
first_chr=1
for chr in "${chroms[@]}"; do
    echo "Combining ${dataset}_chr${chr}"
    if [ "${first_chr}" -eq 1 ]; then
        cat "${d2p}"/"${dataset}"_chr"${chr}".pdat > "${out_dir}"/"${dataset}"_allchr.pdat
        first_chr=0
    else
        tail -n +2 "${d2p}"/"${dataset}"_chr"${chr}".pdat >> "${out_dir}"/"${dataset}"_allchr.pdat
    fi

    # Build a real PLINK .map (CHR SNP 0 BP) using the known chromosome and
    # numeric position parsed from colon-delimited SNP IDs (chr:pos or chr:pos:ref:alt).
    gawk -v chr="${chr}" '
        NR > 1 {
            id = $1
            n = split(id, parts, ":")
            if (n >= 2 && parts[2] ~ /^[0-9]+$/) {
                pos = parts[2]
            } else {
                printf "Error: cannot parse numeric BP position from SNP ID \"%s\" on chromosome %s (expected chr:pos or chr:pos:ref:alt).\n", id, chr > "/dev/stderr"
                exit 1
            }
            print chr, id, 0, pos
        }
    ' "${d2p}"/"${dataset}"_chr"${chr}".pdat >> "${out_dir}"/"${dataset}"_allchr.map
done

cp "${d2p}"/"${dataset}"_chr"${chroms[0]}".pfam "${out_dir}"/"${dataset}"_allchr.pfam
cp "${d2p}"/"${dataset}"_chr"${chroms[0]}".pfam "${out_dir}"/"${dataset}"_allchr.tsv


# NOTE: The completed files are stored in out_dir rather than the d2p subfolder for convenience in later steps.
# The individual per-chromosome files in the d2p subfolder are no longer needed and can be deleted.
