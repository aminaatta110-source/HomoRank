#!/usr/bin/env bash
# Step 1: download genotypes for ONE population, chromosome by chromosome.
# Usage (test first):   bash step1_download.sh samples_GBR.txt GBR 22
# Usage (all chr):      bash step1_download.sh samples_GBR.txt GBR
set -euo pipefail
SAMPLES=$1; POP=$2; shift 2
CHRS=${*:-$(seq 1 22)}
BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
mkdir -p "data_${POP}"
for c in $CHRS; do
  out="data_${POP}/${POP}_chr${c}.vcf.gz"
  if [ -s "$out" ]; then echo "chr${c}: already done, skipping"; continue; fi
  echo "chr${c}: downloading ..."
  bcftools view -S "$SAMPLES" --force-samples -m2 -M2 -v snps \
    "${BASE}/1kGP_high_coverage_Illumina.chr${c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" \
    -Oz -o "$out"
  bcftools index -t "$out"
  echo "chr${c}: done ($(du -h "$out" | cut -f1))"
done
