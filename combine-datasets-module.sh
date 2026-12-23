#!/bin/bash
# Exit on the first failed command, including a failure in the middle of a pipeline.
set -eo pipefail

# This script merges two or more converted MaCH/minimac datasets from the same study
# (for example, WHI GARNET and WHIMS) into a single PLINK 1 fileset.

# Path of the *allchr.pdat input files (output directories from convert-mac-module.sh)

########################################################################

Help() {
   # Display help
    printf "
    Merge two or more converted datasets from the same study into one PLINK 1 fileset.\n"
    printf "    This does not harmonize datasets from different studies. One dataset is not\n"
    printf "    enough: use correct-plinkfiles.sh for that. The script stops at the first\n"
    printf "    failed command.\n\n"
    printf "Usage:\n\n"
    echo "combine-datasets-module.sh -d DIR -d DIR [-d DIR ...] -n PREFIX -o OUTDIR"
    echo ""
    echo "-d    Directory produced by convert-mac-module.sh. Pass once per dataset."
    echo "      The folder name is the file prefix. A folder named SHARE must contain"
    echo "      SHARE_allchr.pdat, SHARE_allchr.pfam, SHARE_pheno.tsv, and SHARE_covar.tsv."
    echo "-o    Output directory for the merged PLINK 1 files."
    echo "-n    Prefix for the merged output."
    echo "-h    Print this help."
    echo ""
}

# input arguments
while getopts ":d:o:n:h" option;
do
   case $option in
        d)
            datasets+=("$OPTARG")
            ;;
        o)
            out_dir="$OPTARG"
            ;;
        n)
            output_name="$OPTARG"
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
   esac
done

# display help on passing no arguments
if [ $OPTIND -eq 1 ];
then
    Help
    exit 1
fi

# check all args given
if [ ${#datasets[@]} -eq 0 ] || [ -z "${out_dir}" ] || [ -z "${output_name}" ]
then
    printf "Error: Missing argument(s). See usage below."
    Help
    exit 1
fi

if [ ${#datasets[@]} -lt 2 ]
then
    printf "Error: this script needs at least two -d directories. One was provided.\n"
    printf "Add the missing dataset. Use correct-plinkfiles.sh only when there is truly one dataset.\n"
    exit 1
fi

# sense check given dataset directories exist
for idx in "${!datasets[@]}"
do
    datasets[$idx]="${datasets[$idx]%/}"
    dir="${datasets[$idx]}"
    if [ ! -d "$dir" ]
    then
        printf "\n\" $dir \" does not seem to be a valid directory, "
        printf "please check the directories passed with -d\n\n"
        exit 1
    fi
done

out_dir="${out_dir%/}"
mkdir -p "${out_dir}"

# display a helpful message of inputs
printf "\nCombining directories (-d):\n"

for dir in "${datasets[@]}"
do
    printf "\n\t $dir"
done

printf "\n\nOutputting to (-o): ${out_dir}\n"
printf "\nOutput file prefix (-n): ${output_name}\n\n"


#### Define recursive_comm function used below to intersect sorted SNP-set files:
function recursive_comm {
    # Return lines common to all sorted files passed as arguments
    arr=( "$@" )

    if [ "${#arr[@]}" -eq 2 ]; then
        comm -12 "${arr[0]}" "${arr[1]}"
    else
        # get current file and drop from array
        currFile="${arr[0]}"
        arr=("${arr[@]:1}")

        comm -12 "$currFile" <(recursive_comm "${arr[@]}")
    fi
}


############### Pipeline Start ###############


# Generate the set of SNPs in each dataset #
snp_set_files=()
for i in "${datasets[@]}"; do
  echo "Generating SNP set for ${i}"
  # take name of folder as the name for each individual dataset
  dtst=$(basename "$i")
  # remove the first line as it contains header
  tail -n +2 "${i}"/"${dtst}"_allchr.pdat | gawk '{print $1,$2,$3}' | sort > "${out_dir}"/"${dtst}"_snp-set.tsv
  tail -n +2 "${i}"/"${dtst}"_allchr.pdat | gawk '{print $1,$2,$3}' | sort > "${i}"/"${dtst}"_snp-set.tsv
  snp_set_files+=("${out_dir}"/"${dtst}"_snp-set.tsv)

  echo "Finished generating SNP set for ${i}"
done
echo "Completed Generating SNP sets"

echo "Generating file of shared snps between the datasets"
# find all common snps between the current datasets
recursive_comm "${snp_set_files[@]}" > "${out_dir}"/"${output_name}"_sharedsnps.tsv


# Generate map file for each dataset #
for i in "${datasets[@]}"; do
  # take name of folder as the name for each individual dataset
  dtst=$(basename "$i")
  echo "Generating map file for ${dtst} in directory ${i}"
  # remove the first line as it contains header
  tail -n +2 "${i}"/"${dtst}"_allchr.pdat | gawk '{print 0,$1,0,0}' > "${i}"/"${dtst}".map
  echo "Finished generating map file for ${dtst}"
done
echo "Completed Generating map files for datasets"


# Collect low quality SNPs across all datasets so any SNP failing QC in any
# dataset is excluded consistently before merging
rm -rf "${out_dir}"/"${output_name}"_tempsnps.txt
for i in "${datasets[@]}"; do
  echo "Copying low quality snps for ${i} to ${out_dir}"
  cat "${i}"/*_all_chr_lq_all_snps.txt >> "${out_dir}"/"${output_name}"_tempsnps.txt
done
echo "Finished combining low quality SNPs"

# Deduplicate low quality SNPs across datasets and thresholds
sort -u "${out_dir}"/"${output_name}"_tempsnps.txt > "${out_dir}"/"${output_name}"_lq_all_snps.txt


for i in "${datasets[@]}"; do
  echo "Importing ${i} into plink2 format"
  # take name of folder as the name for each individual dataset
  dtst=$(basename "$i")
  plink2 --import-dosage "${i}"/"${dtst}"_allchr.pdat \
  --psam "${i}"/"${dtst}"_allchr.pfam \
  --map "${i}"/"${dtst}".map \
  --extract "${out_dir}"/"${output_name}"_sharedsnps.tsv \
  --exclude "${out_dir}"/"${output_name}"_lq_all_snps.txt \
  --pheno "${i}"/"${dtst}"_pheno.tsv \
  --covar "${i}"/"${dtst}"_covar.tsv \
  --make-pgen \
  --out "${i}"/"${dtst}"_plink2_temp1
  echo "Converting ${i} into plink1 format"
  plink2 --pfile "${i}"/"${dtst}"_plink2_temp1 \
  --make-bed \
  --out "${i}"/"${dtst}"_plink1_temp1
done


rm -rf "${out_dir}"/"${output_name}"_plink1.txt
for i in "${datasets[@]}"; do
  dtst=$(basename "$i")
  echo "${i}"/"${dtst}"_plink1_temp1 >> "${out_dir}"/"${output_name}"_plink1.txt
done


plink --merge-list "${out_dir}"/"${output_name}"_plink1.txt --make-bed --out "${out_dir}"/"${output_name}"_temp2


# Fill in chromosome and position on the merged PLINK 1 .bim from colon-delimited SNP IDs
gawk 'BEGIN{FS="\t"; OFS="\t"}{print $2}' "${out_dir}"/"${output_name}"_temp2.bim | gawk 'BEGIN{FS=":";OFS="\t"}{print $1,$2}' > "${out_dir}"/"${output_name}"_temp2_chrpos.bim

paste "${out_dir}"/"${output_name}"_temp2.bim "${out_dir}"/"${output_name}"_temp2_chrpos.bim > "${out_dir}"/"${output_name}"_temp2_w_chrpos.bim

gawk 'BEGIN{FS="\t";OFS="\t"}{print $7,$2,$3,$8,$5,$6}' "${out_dir}"/"${output_name}"_temp2_w_chrpos.bim > "${out_dir}"/"${output_name}"_temp2_updated.bim

echo "Copying other files in the set for plink compatibility..."
cp "${out_dir}"/"${output_name}"_temp2.bed "${out_dir}"/"${output_name}"_temp2_updated.bed
cp "${out_dir}"/"${output_name}"_temp2.fam "${out_dir}"/"${output_name}"_temp2_updated.fam
echo "Done"
