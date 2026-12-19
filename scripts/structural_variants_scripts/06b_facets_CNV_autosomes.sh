#!/bin/bash
#SBATCH --job-name=06b_facets_auto
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/facets_auto_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/facets_auto_%j.e

# FACETS again on autosomes only. In this male patient chrX has one copy in
# tumor and normal; FACETS calls it as an alteration (tcn 1, lcn 0, cf = purity)
# and it may anchor the purity estimate. Removing chrX/chrY tests that.

BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
COUNTS="$COURSE_DIR/facets/AD2881__AD2882.snp_pileup.gz"
FACETS_SIF="$COURSE_DIR/containers/facets-suite-dev.img"

SV_DIR="$BASE_DIR/output/structural_variants"
OUT_DIR="$SV_DIR/06b_facets_autosomes"
AUTO_COUNTS="$OUT_DIR/AD2881__AD2882.autosomes.snp_pileup.gz"
mkdir -p "$OUT_DIR"

# keep the header and every SNP not on X / Y (column 1 = chromosome)
zcat "$COUNTS" | awk -F',' 'NR==1 || $1 !~ /^(chr)?(X|Y|23|24)$/' | gzip > "$AUTO_COUNTS" || exit 1

cd "$SV_DIR"
apptainer exec --bind /data "$FACETS_SIF" run-facets-wrapper.R \
  --counts-file "$AUTO_COUNTS" \
  --sample-id AD2881__AD2882_autosomes \
  --directory 06b_facets_autosomes \
  --genome hg38 \
  --purity-cval 1000 \
  --cval 500 \
  --seed 100 \
  --everything \
  --verbose || exit 1

ls -lR "$OUT_DIR"
