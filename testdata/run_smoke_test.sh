#!/usr/bin/env bash
# Smoke-test convert-mac-module.sh, correct-plinkfiles.sh,
# single-dataset-correct-plinkfiles.sh, combine-datasets-module.sh, and
# Tutorial-for-Phenotype-File.py helpers on synthetic MaCH data.
#
# Toy prefixes (TOYSET, DEMDAT, SIMSET, COMBSET) are bland demo labels,
# not real study names.
#
# Prerequisites on PATH: gawk, dose2plink, plink2, python3 (with pandas).
# Does not build the Singularity/Apptainer image.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TESTDIR="$(cd "$(dirname "$0")" && pwd)"
GEN="${TESTDIR}/dummy-mach"
WORK="${TESTDIR}/work"
REPORT="${WORK}/smoke-test-report.txt"
CONVERT="${ROOT}/convert-mac-module.sh"
CORRECT="${ROOT}/correct-plinkfiles.sh"
SINGLE="${ROOT}/single-dataset-correct-plinkfiles.sh"
COMBINE="${ROOT}/combine-datasets-module.sh"

PRIMARY=TOYSET
SECOND=DEMDAT
THIRD=SIMSET
MERGED=COMBSET

PASS=0
FAIL=0

log() {
  printf '%s\n' "$*" | tee -a "${REPORT}"
}

check() {
  local desc="$1"
  shift
  if "$@"; then
    log "PASS  ${desc}"
    PASS=$((PASS + 1))
    return 0
  else
    log "FAIL  ${desc}"
    FAIL=$((FAIL + 1))
    return 0
  fi
}

need_cmd() {
  if ! command -v "$1" >/dev/null 2>&1; then
    log "ERROR: '$1' is not on PATH. ${2:-}"
    exit 2
  fi
}

pvar_chr_pos_clean() {
  local pvar="$1"
  gawk 'BEGIN{FS="\t"; bad=0}
    /^#/ { next }
    $1 !~ /^([0-9]+|X)$/ { print "non-numeric/X chrom: " $0; bad=1 }
    $2 !~ /^[0-9]+$/ { print "non-numeric POS: " $0; bad=1 }
    $3 !~ /^([0-9]+|X):[0-9]+/ { print "ID is not chr:pos: " $0; bad=1 }
    END{ exit bad }' "${pvar}"
}

rm -rf "${WORK}"
mkdir -p "${WORK}"
: > "${REPORT}"

log "Canary dummy-data smoke test"
log "repo: ${ROOT}"
log "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
log "toy prefixes: ${PRIMARY} (convert+correct+chrX), ${SECOND}+${THIRD} (combine), ${MERGED} (merge output)"
log ""

need_cmd gawk "Canary scripts call gawk, not awk."
need_cmd dose2plink "compile from canary-container.def (anb94/plink-ng dose2plink.c, gcc -lz)."
need_cmd plink2 "used by correct-plinkfiles.sh, single-dataset-correct-plinkfiles.sh, and combine-datasets-module.sh."

log "tools:"
log "  gawk       $(gawk --version | head -1)"
log "  dose2plink $(dose2plink -h 2>&1 | head -1 || true)"
log "  plink2     $(plink2 --version 2>/dev/null | head -1)"
log ""

python3 "${TESTDIR}/generate_dummy_mach.py" -o "${GEN}"

check "generated tree has no leftover dirs from earlier branded drafts" \
  test ! -e "${GEN}/SHARE" -a ! -e "${GEN}/GARNET" -a ! -e "${GEN}/WHIMS" -a ! -e "${GEN}/WHI"
no_rs_ids_in_info() {
  ! grep -R --include='*.info' -q '^rs' "${GEN}"
}
check "generated .info files contain no rs SNP IDs" no_rs_ids_in_info

# --- Help exit codes ---
log ""
log "=== CLI help exit codes ==="
for s in "${CONVERT}" "${CORRECT}" "${SINGLE}" "${COMBINE}"; do
  bn=$(basename "$s")
  check "${bn} -h exits 0" bash -c "\"$s\" -h >/dev/null"
done

# --- convert-mac-module.sh (TOYSET, two groups, chr 1-22) ---
log ""
log "=== convert-mac-module.sh ${PRIMARY} ==="
mkdir -p "${WORK}/${PRIMARY}"
set +e
"${CONVERT}" \
  -c "${GEN}/${PRIMARY}/group_a" \
  -c "${GEN}/${PRIMARY}/group_b" \
  -n "${PRIMARY}" \
  -o "${WORK}/${PRIMARY}" \
  > "${WORK}/${PRIMARY}/convert.log" 2>&1
convert_rc=$?
set -e
check "convert-mac-module.sh exits 0 on ${PRIMARY} dummy data" test "${convert_rc}" -eq 0
if [[ "${convert_rc}" -ne 0 ]]; then
  tail -n 60 "${WORK}/${PRIMARY}/convert.log" | tee -a "${REPORT}"
fi

check "${PRIMARY}_chr1.dose through ${PRIMARY}_chr22.dose exist" \
  test -f "${WORK}/${PRIMARY}/${PRIMARY}_chr1.dose" -a -f "${WORK}/${PRIMARY}/${PRIMARY}_chr22.dose"
check "${PRIMARY}_allchr.pdat exists" test -f "${WORK}/${PRIMARY}/${PRIMARY}_allchr.pdat"
check "${PRIMARY}_allchr.pfam exists" test -f "${WORK}/${PRIMARY}/${PRIMARY}_allchr.pfam"
check "${PRIMARY}_allchr.map exists" test -f "${WORK}/${PRIMARY}/${PRIMARY}_allchr.map"

c1_n=$(wc -l < "${WORK}/${PRIMARY}/${PRIMARY}_chr1.dose")
c10_n=$(wc -l < "${WORK}/${PRIMARY}/${PRIMARY}_chr10.dose")
check "chr1 dose has 5 sample rows (not chr10 mixed in)" test "${c1_n}" -eq 5
check "chr10 dose has 5 sample rows" test "${c10_n}" -eq 5
check "QC log has 22 chromosome lines" \
  test "$(grep -c "^Chromosome" "${WORK}/${PRIMARY}/${PRIMARY}_qc-checklength.log")" -eq 22
check "QC log reports chr1 info 5 rows and dose 6 columns" \
  grep -q "Chromosome '1' info has '5' rows and dose has '6' columns" \
    "${WORK}/${PRIMARY}/${PRIMARY}_qc-checklength.log"

lq03=$(grep -c . "${WORK}/${PRIMARY}/${PRIMARY}_all_chr_lq03_snps.txt")
lq08=$(grep -c . "${WORK}/${PRIMARY}/${PRIMARY}_all_chr_lq08_snps.txt")
lqall=$(grep -c . "${WORK}/${PRIMARY}/${PRIMARY}_all_chr_lq_all_snps.txt")
check "lq03 list has 22 unique lines" test "${lq03}" -eq 22
check "lq08 list has 44 unique lines" test "${lq08}" -eq 44
check "combined LQ list at default -r 0.8 has 44 deduplicated lines" test "${lqall}" -eq 44

pdat_n=$(wc -l < "${WORK}/${PRIMARY}/${PRIMARY}_allchr.pdat")
map_n=$(wc -l < "${WORK}/${PRIMARY}/${PRIMARY}_allchr.map")
check "allchr.pdat has 89 lines (header + 88 SNPs)" test "${pdat_n}" -eq 89
check "allchr.map has 88 variant lines with real chr and pos" test "${map_n}" -eq 88
check "allchr.map has chr=1 pos=100001 for 1:100001" \
  grep -q '^1 1:100001 0 100001$' "${WORK}/${PRIMARY}/${PRIMARY}_allchr.map"

# --- convert-mac-module.sh with -x (chrX) and -r 0.3 ---
log ""
log "=== convert-mac-module.sh ${PRIMARY} (-x -r 0.3) ==="
mkdir -p "${WORK}/${PRIMARY}_X"
"${CONVERT}" \
  -c "${GEN}/${PRIMARY}/group_a" \
  -c "${GEN}/${PRIMARY}/group_b" \
  -n "${PRIMARY}" \
  -o "${WORK}/${PRIMARY}_X" \
  -r 0.3 \
  -x \
  > "${WORK}/${PRIMARY}_X/convert_x.log" 2>&1
check "convert-mac -x includes chrX in _allchr.map" \
  grep -q '^X X:100023 0 100023$' "${WORK}/${PRIMARY}_X/${PRIMARY}_allchr.map"
check "convert-mac -x -r 0.3 flags only Rsq<0.3 SNPs (23 variants across 22+X)" \
  test "$(grep -c . "${WORK}/${PRIMARY}_X/${PRIMARY}_all_chr_lq_all_snps.txt")" -eq 23

# --- Negative safety checks for convert-mac-module.sh ---
log ""
log "=== convert-mac-module.sh safety checks ==="
mkdir -p "${WORK}/BAD_INFO/group_a" "${WORK}/BAD_INFO/group_b" "${WORK}/BAD_INFO/out"
cp "${GEN}/${PRIMARY}/group_a/"* "${WORK}/BAD_INFO/group_a/"
cp "${GEN}/${PRIMARY}/group_b/"* "${WORK}/BAD_INFO/group_b/"
# Swap alleles in group_b chr1 info -> must fail loudly
sed -i 's/\tA\tG\t/\tG\tA\t/' "${WORK}/BAD_INFO/group_b/${PRIMARY}chr1x.info"
check "convert-mac rejects mismatched .info alleles across consent groups" \
  bash -c "! \"${CONVERT}\" -c \"${WORK}/BAD_INFO/group_a\" -c \"${WORK}/BAD_INFO/group_b\" -n BAD -o \"${WORK}/BAD_INFO/out\" >/dev/null 2>&1"

# Low Rsq in group_b ONLY -> must be flagged in lq_all_snps.txt
mkdir -p "${WORK}/GB_RSQ/group_a" "${WORK}/GB_RSQ/group_b" "${WORK}/GB_RSQ/out"
cp "${GEN}/${PRIMARY}/group_a/"* "${WORK}/GB_RSQ/group_a/"
cp "${GEN}/${PRIMARY}/group_b/"* "${WORK}/GB_RSQ/group_b/"
sed -i 's/^1:100001\tA\tG\t0.25\t0.25\t0.95\t0.95$/1:100001\tA\tG\t0.25\t0.25\t0.95\t0.20/' "${WORK}/GB_RSQ/group_b/${PRIMARY}chr1x.info"
"${CONVERT}" -c "${WORK}/GB_RSQ/group_a" -c "${WORK}/GB_RSQ/group_b" -n GBRSQ -o "${WORK}/GB_RSQ/out" >/dev/null 2>&1
check "convert-mac flags SNP with low Rsq in group_b only (worst-case across consent groups)" \
  grep -qx "1:100001" "${WORK}/GB_RSQ/out/GBRSQ_all_chr_lq_all_snps.txt"

# Truncated .dose column count -> must fail hard in Step 3
mkdir -p "${WORK}/BAD_DIM/group_a" "${WORK}/BAD_DIM/out"
cp "${GEN}/${PRIMARY}/group_a/"* "${WORK}/BAD_DIM/group_a/"
sed -i '1s/ [^ ]*$//' "${WORK}/BAD_DIM/group_a/${PRIMARY}chr1x.dose.a"
check "convert-mac fails hard on .dose/.info column count mismatch" \
  bash -c "! \"${CONVERT}\" -c \"${WORK}/BAD_DIM/group_a\" -n BADDIM -o \"${WORK}/BAD_DIM/out\" >/dev/null 2>&1"

# --- correct-plinkfiles.sh (single dataset, PLINK 2 dosages + opt-in -b) ---
log ""
log "=== correct-plinkfiles.sh ${PRIMARY} ==="
cp "${GEN}/${PRIMARY}/${PRIMARY}_pheno.tsv" "${WORK}/${PRIMARY}/"
cp "${GEN}/${PRIMARY}/${PRIMARY}_covar.tsv" "${WORK}/${PRIMARY}/"

"${CORRECT}" -d "${WORK}/${PRIMARY}" -n "${PRIMARY}" -b > "${WORK}/${PRIMARY}/correct.log" 2>&1
check "${PRIMARY}_plink2.pgen/.pvar/.psam exist" \
  test -f "${WORK}/${PRIMARY}/${PRIMARY}_plink2.pgen" \
    -a -f "${WORK}/${PRIMARY}/${PRIMARY}_plink2.pvar" \
    -a -f "${WORK}/${PRIMARY}/${PRIMARY}_plink2.psam"
check "${PRIMARY}_plink1.bed/.bim/.fam exist when -b is passed" \
  test -f "${WORK}/${PRIMARY}/${PRIMARY}_plink1.bed" \
    -a -f "${WORK}/${PRIMARY}/${PRIMARY}_plink1.bim" \
    -a -f "${WORK}/${PRIMARY}/${PRIMARY}_plink1.fam"

pvar="${WORK}/${PRIMARY}/${PRIMARY}_plink2.pvar"
check "plink2 pvar has 44 variants (LQ SNPs excluded)" \
  test "$(grep -cv '^#' "${pvar}")" -eq 44
check "plink2 pvar has native chr=1 pos=100001 for 1:100001" \
  grep -q $'^1\t100001\t1:100001\t' "${pvar}"
check "plink2 pvar has numeric chr and POS on every row" pvar_chr_pos_clean "${pvar}"

# Verify continuous dosages are preserved (0 NAs in exported dosages)
plink2 --pfile "${WORK}/${PRIMARY}/${PRIMARY}_plink2" --export A --out "${WORK}/${PRIMARY}/dosage_check" >/dev/null 2>&1
check "plink2 .pgen preserves all continuous dosages with zero NAs" \
  test "$(tail -n +2 "${WORK}/${PRIMARY}/dosage_check.raw" | grep -cw 'NA' || true)" -eq 0

# --- single-dataset-correct-plinkfiles.sh ---
log ""
log "=== single-dataset-correct-plinkfiles.sh ${PRIMARY} ==="
mkdir -p "${WORK}/SINGLE_OUT"
"${SINGLE}" -d "${WORK}/${PRIMARY}" -n SINGLE -o "${WORK}/SINGLE_OUT" > "${WORK}/SINGLE_OUT/single.log" 2>&1
check "single-dataset-correct-plinkfiles.sh exits 0 and writes 44 unique LQ SNPs" \
  test "$(wc -l < "${WORK}/SINGLE_OUT/SINGLE_lq_all_snps.txt")" -eq 44

# --- combine-datasets-module.sh (DEMDAT + SIMSET) ---
log ""
log "=== convert-mac + combine-datasets-module.sh ${SECOND}/${THIRD} ==="
mkdir -p "${WORK}/${SECOND}" "${WORK}/${THIRD}" "${WORK}/${MERGED}"
"${CONVERT}" -c "${GEN}/${SECOND}/group_a" -n "${SECOND}" -o "${WORK}/${SECOND}" > "${WORK}/${SECOND}/convert.log" 2>&1
"${CONVERT}" -c "${GEN}/${THIRD}/group_a" -n "${THIRD}" -o "${WORK}/${THIRD}" > "${WORK}/${THIRD}/convert.log" 2>&1
cp "${GEN}/${SECOND}/${SECOND}_pheno.tsv" "${GEN}/${SECOND}/${SECOND}_covar.tsv" "${WORK}/${SECOND}/"
cp "${GEN}/${THIRD}/${THIRD}_pheno.tsv" "${GEN}/${THIRD}/${THIRD}_covar.tsv" "${WORK}/${THIRD}/"

# Leftover SNP-set file in -o must be ignored
printf "9:999999\n" > "${WORK}/${MERGED}/OLDSET_snp-set.tsv"

"${COMBINE}" \
  -d "${WORK}/${SECOND}" \
  -d "${WORK}/${THIRD}" \
  -n "${MERGED}" \
  -o "${WORK}/${MERGED}" \
  -b \
  > "${WORK}/${MERGED}/combine.log" 2>&1

check "merged ${MERGED}_merged_plink2.{pgen,pvar,psam} exist" \
  test -f "${WORK}/${MERGED}/${MERGED}_merged_plink2.pgen" \
    -a -f "${WORK}/${MERGED}/${MERGED}_merged_plink2.pvar" \
    -a -f "${WORK}/${MERGED}/${MERGED}_merged_plink2.psam"
check "merged ${MERGED}_merged_plink1.{bed,bim,fam} exist when -b is passed" \
  test -f "${WORK}/${MERGED}/${MERGED}_merged_plink1.bed" \
    -a -f "${WORK}/${MERGED}/${MERGED}_merged_plink1.bim" \
    -a -f "${WORK}/${MERGED}/${MERGED}_merged_plink1.fam"

# 22 chr x 3 shared SNPs (100000 keep, 150000 swapped-allele keep, 200000 lq-in-DEMDAT-only)
check "shared SNP list has 66 rows (ignores leftover OLDSET_snp-set.tsv)" \
  test "$(wc -l < "${WORK}/${MERGED}/${MERGED}_sharedsnps.tsv")" -eq 66
# 22 chr x 2 unique LQ SNPs (shared 200000 + DEMDAT-only 610000)
check "combined LQ list (sort -u) has 44 unique SNPs" \
  test "$(wc -l < "${WORK}/${MERGED}/${MERGED}_lq_all_snps.txt")" -eq 44

merge_pvar="${WORK}/${MERGED}/${MERGED}_merged_plink2.pvar"
# 22 chr x 2 kept shared SNPs (100000 + swapped-allele 150000) = 44 variants
check "merged pvar has 44 variants (keeps swapped-allele 1:150000, excludes DEMDAT-only LQ 1:200000)" \
  test "$(grep -cv '^#' "${merge_pvar}")" -eq 44
check "merged pvar contains shared SNP 1:100000 with chr/pos filled" \
  grep -q $'^1\t100000\t1:100000\t' "${merge_pvar}"
check "merged pvar contains swapped-allele shared SNP 1:150000" \
  grep -q $'^1\t150000\t1:150000\t' "${merge_pvar}"
check "merged pvar excludes shared SNP 1:200000 failing QC in DEMDAT only" \
  test "$(grep -c $'\t1:200000\t' "${merge_pvar}" || true)" -eq 0
check "merged pvar excludes DEMDAT-only SNP 1:410000" \
  test "$(grep -c $'\t1:410000\t' "${merge_pvar}" || true)" -eq 0
check "merged pvar excludes SIMSET-only SNP 1:510000" \
  test "$(grep -c $'\t1:510000\t' "${merge_pvar}" || true)" -eq 0
check "merged pvar has clean numeric chr and POS on every row" pvar_chr_pos_clean "${merge_pvar}"

merge_psam="${WORK}/${MERGED}/${MERGED}_merged_plink2.psam"
check "merged psam has 5 samples (3 DEMDAT + 2 SIMSET)" \
  test "$(grep -cv '^#' "${merge_psam}")" -eq 5

# Verify merged .pgen preserves exact continuous dosages (zero NAs across all 5 samples x 44 variants)
plink2 --pfile "${WORK}/${MERGED}/${MERGED}_merged_plink2" --export A --out "${WORK}/${MERGED}/merged_dosages" >/dev/null 2>&1
check "merged .pgen preserves all continuous dosages with zero NAs" \
  test "$(tail -n +2 "${WORK}/${MERGED}/merged_dosages.raw" | grep -cw 'NA' || true)" -eq 0

# Duplicate sample ID across datasets must fail loudly before merging
mkdir -p "${WORK}/DUP_THIRD"
cp -r "${WORK}/${THIRD}/"* "${WORK}/DUP_THIRD/"
# Rename files to match DUP_THIRD folder name and inject duplicate sample DEMDAT01
for f in "${WORK}/DUP_THIRD/${THIRD}"*; do
  mv "$f" "${f/${THIRD}/DUP_THIRD}"
done
sed -i '1s/^SIMSET01\tSIMSET01/DEMDAT01\tDEMDAT01/' "${WORK}/DUP_THIRD/DUP_THIRD_allchr.pfam"
check "combine-datasets rejects duplicate sample IDs across datasets" \
  bash -c "! \"${COMBINE}\" -d \"${WORK}/${SECOND}\" -d \"${WORK}/DUP_THIRD\" -n DUPMERGE -o \"${WORK}/DUP_OUT\" >/dev/null 2>&1"

# --- Phenotype tutorial unit tests ---
log ""
log "=== Tutorial-for-Phenotype-File.py unit tests ==="
if python3 -c "import pandas" >/dev/null 2>&1; then
  check "Tutorial-for-Phenotype-File.py helper unit tests pass" \
    python3 "${TESTDIR}/test_phenotype_helpers.py"
else
  log "SKIP  pandas not installed on host (run inside Canary.sif for phenotype unit tests)"
fi

log ""
log "=== summary ==="
log "passed: ${PASS}"
log "failed: ${FAIL}"
log ""
log "artifacts: ${WORK}"
log "dummy input: ${GEN}"

if [[ "${FAIL}" -ne 0 ]]; then
  exit 1
fi
exit 0
