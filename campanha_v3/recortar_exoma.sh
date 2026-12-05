#!/usr/bin/env bash
# Step 1 of the data preparation: per-sample exome VCFs from the public bucket.
#
# For each sample, downloads the hard-filtered VCF of the DRAGEN v4.4.7 reanalysis of the 1000 Genomes
# Project and restricts it to the capture regions (IDT xGen Exome Hyb Panel v2 padded by 50 bp).
#
# This script was written after the campaign. The original step ran in May 2026 on another computer and
# its script was not kept; the bcftools command below is the one recorded in the header of the VCFs used
# in the campaign (##bcftools_viewCommand, bcftools 1.23.1):
#     view -R Chamada-IDT_Exome_v2-p50.bed -O z -o <sample>.exome.vcf.gz <sample>.full.vcf.gz
# Checked on sample HG00096 (5 December 2026): the file downloaded from the bucket matched its md5sum, and
# the 49,379 records written by the bcftools command below were identical to those of the file used in
# the campaign. The download loop itself was not run end to end.
#
# Usage: bash recortar_exoma.sh <samples.txt> <output_dir> [bed]
#   samples.txt: one sample name per line (dados_v3_previa/populations.tsv, first column, lists the 3,202)
set -euo pipefail
AMOSTRAS=$1
SAIDA=$2
BED=${3:-$(dirname "$0")/regioes/Chamada-IDT_Exome_v2-p50.bed}
BUCKET=https://1000genomes-dragen-v4-4-7.s3.amazonaws.com
PREFIXO=data/individuals/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-11-r5.0-2
TMP=${TMPDIR:-/tmp}/recortar_exoma
mkdir -p "$SAIDA" "$TMP"

while read -r S; do
  [ -z "$S" ] && continue
  [ -s "$SAIDA/$S.exome.vcf.gz.tbi" ] && continue
  for EXT in vcf.gz vcf.gz.tbi; do
    curl -sS --fail --retry 5 --retry-all-errors -C - -o "$TMP/$S.full.$EXT" "$BUCKET/$PREFIXO/$S/$S.hard-filtered.$EXT"
  done
  bcftools view -R "$BED" -O z -o "$SAIDA/$S.exome.vcf.gz" "$TMP/$S.full.vcf.gz"
  bcftools index -t "$SAIDA/$S.exome.vcf.gz"
  rm -f "$TMP/$S.full.vcf.gz" "$TMP/$S.full.vcf.gz.tbi"
  echo "$S done"
done < "$AMOSTRAS"
