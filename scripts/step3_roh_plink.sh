#!/usr/bin/env bash
# Step 3: detect runs of homozygosity (ROH) with PLINK, one chromosome at a time.
# Usage:  bash step3_roh_plink.sh GBR        (reads data_GBR/GBR_chr*.vcf.gz from step 1)
# Test on a single chromosome first:  bash step3_roh_plink.sh GBR 22
set -euo pipefail
POP=$1; shift
CHRS=${*:-$(seq 1 22)}
OUT="roh_${POP}"; mkdir -p "$OUT"
for c in $CHRS; do
  vcf="data_${POP}/${POP}_chr${c}.vcf.gz"
  [ -s "$vcf" ] || { echo "chr${c}: VCF not found, skipping"; continue; }
  if [ -s "${OUT}/chr${c}.hom" ]; then echo "chr${c}: already done"; continue; fi
  echo "chr${c}: converting to PLINK format ..."
  plink --vcf "$vcf" --double-id --set-missing-var-ids '@:#' \
        --make-bed --out "${OUT}/chr${c}" > "${OUT}/chr${c}.convert.log" 2>&1
  echo "chr${c}: running ROH detection ..."
  plink --bfile "${OUT}/chr${c}" --homozyg \
        --homozyg-snp 50 --homozyg-kb 1000 --homozyg-density 50 --homozyg-gap 1000 \
        --homozyg-window-snp 50 --homozyg-window-het 1 --homozyg-window-missing 5 \
        --homozyg-window-threshold 0.05 \
        --out "${OUT}/chr${c}" > "${OUT}/chr${c}.roh.log" 2>&1
  echo "chr${c}: done ($(($(wc -l < "${OUT}/chr${c}.hom") - 1)) ROH blocks)"
done
# merge all chromosomes into one .hom file (header once)
first=$(ls "${OUT}"/chr*.hom | head -1)
head -1 "$first" > "${OUT}/all_${POP}.hom"
for f in "${OUT}"/chr*.hom; do tail -n +2 "$f" >> "${OUT}/all_${POP}.hom"; done
echo "merged: ${OUT}/all_${POP}.hom ($(($(wc -l < "${OUT}/all_${POP}.hom") - 1)) blocks)"
