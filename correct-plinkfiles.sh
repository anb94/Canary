#!/bin/bash
# Exit on the first failed command, including a failure in the middle of a pipeline.
set -eo pipefail

########################################################################


Help()
{
   # Display help
    printf "
    Import one converted dataset into PLINK and fill in chromosome and position\n"
    printf "    on the PLINK 1 files. Use this when there is a single dataset.\n"
    printf "    Skip it after combine-datasets-module.sh, which does this itself.\n"
    printf "    The script stops at the first failed command.\n\n"
    printf "Usage:\n\n"
    echo "correct-plinkfiles.sh -d OUTDIR -n PREFIX"
    echo ""
    echo "-d    Directory that contains the convert-mac-module.sh output."
    echo "-n    Same prefix passed to convert-mac-module.sh. That directory must contain"
    echo "      PREFIX_allchr.pdat, PREFIX_allchr.pfam, PREFIX_all_chr_lq_all_snps.txt,"
    echo "      PREFIX_pheno.tsv, and PREFIX_covar.tsv."
    echo "-h    Print this help."
    echo ""
}

# input arguments
while getopts ":d:n:h" option;
do
   case $option in
        d)
            dataset_dir="$OPTARG"
            ;;
        n)
            dataset="$OPTARG"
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
if [ -z "${dataset_dir}" ] || [ -z "${dataset}" ]
then
    printf "Error: Missing argument(s). See usage below."
    Help
    exit 1
fi

if [ ! -d "$dataset_dir" ]
then
    printf "\n\" $dataset_dir \" does not seem to be a valid directory, "
    printf "please check the directory passed with -d\n\n"
    exit 1
fi

dataset_dir="${dataset_dir%/}"


# display a helpful message of inputs
printf "\nUsing specified arguments:\n"
printf "\nDataset directory:\n"

printf "\n $dataset_dir \n"

printf "\n\nName prefix: $dataset\n"


########################################################################


# One dataset has no second SNP list to intersect. Build the map from its own .pdat,
# then import that dosage file. Chromosome and position are filled in afterwards.
echo "Generating map file for ${dataset}"
tail -n +2 "${dataset_dir}"/"${dataset}"_allchr.pdat | gawk '{print 0,$1,0,0}' > "${dataset_dir}"/"${dataset}".map

echo "importing ${dataset} into plink2 format"
plink2 --import-dosage "${dataset_dir}"/"${dataset}"_allchr.pdat \
  --psam "${dataset_dir}"/"${dataset}"_allchr.pfam \
  --map "${dataset_dir}"/"${dataset}".map \
  --exclude "${dataset_dir}"/"${dataset}"_all_chr_lq_all_snps.txt \
  --pheno "${dataset_dir}"/"${dataset}"_pheno.tsv \
  --covar "${dataset_dir}"/"${dataset}"_covar.tsv \
  --make-pgen \
  --out "${dataset_dir}"/"${dataset}"_plink2_temp1

echo "converting ${dataset} into plink1 format"
plink2 --pfile "${dataset_dir}"/"${dataset}"_plink2_temp1 \
  --make-bed \
  --out "${dataset_dir}"/"${dataset}"_plink1_temp1


# Fill in chromosome and position on the PLINK 1 .bim from colon-delimited SNP IDs
gawk 'BEGIN{FS="\t"; OFS="\t"}{print $2}' "${dataset_dir}"/"${dataset}"_plink1_temp1.bim | gawk 'BEGIN{FS=":";OFS="\t"}{print $1,$2}' > "${dataset_dir}"/"${dataset}"_plink1_temp1_chrpos.bim

paste "${dataset_dir}"/"${dataset}"_plink1_temp1.bim "${dataset_dir}"/"${dataset}"_plink1_temp1_chrpos.bim > "${dataset_dir}"/"${dataset}"_plink1_temp1_w_chrpos.bim

gawk 'BEGIN{FS="\t";OFS="\t"}{print $7,$2,$3,$8,$5,$6}' "${dataset_dir}"/"${dataset}"_plink1_temp1_w_chrpos.bim > "${dataset_dir}"/"${dataset}"_plink1_temp1_updated.bim

echo "Copying other files in the set for plink compatibility..."
cp "${dataset_dir}"/"${dataset}"_plink1_temp1.bed "${dataset_dir}"/"${dataset}"_plink1_temp1_updated.bed
cp "${dataset_dir}"/"${dataset}"_plink1_temp1.fam "${dataset_dir}"/"${dataset}"_plink1_temp1_updated.fam
echo "Done"
