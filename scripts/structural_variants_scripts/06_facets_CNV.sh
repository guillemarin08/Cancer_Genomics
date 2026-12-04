#!/bin/bash
#SBATCH --job-name=06_facets
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/facets_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/facets_%j.e

# Allele-specific copy number, tumor purity and ploidy with FACETS
# (facets-suite wrapper, course container), from the tumor-normal SNP pileup
# provided by the course (read counts at common SNPs in AD2881 and AD2882).
# FACETS combines the depth ratio tumor/normal (log2R) and the allele
# imbalance at heterozygous SNPs (logOR) to segment the genome.
# Two-pass mode: a coarse segmentation (purity cval) to fit purity and ploidy,
# then a finer one (cval) for the copy number calls ("hisens").
# --everything also writes QC, arm-level and gene-level results.

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
COUNTS="$COURSE_DIR/facets/AD2881__AD2882.snp_pileup.gz"

# Container
FACETS_SIF="$COURSE_DIR/containers/facets-suite-dev.img"

# Output definitions
SV_DIR="$BASE_DIR/output/structural_variants"
OUT_DIR="$SV_DIR/06_facets"
mkdir -p "$OUT_DIR"

# the wrapper writes to a path relative to the working directory
cd "$SV_DIR"

apptainer exec --bind /data "$FACETS_SIF" run-facets-wrapper.R \
  --counts-file "$COUNTS" \
  --sample-id AD2881__AD2882 \
  --directory 06_facets \
  --genome hg38 \
  --purity-cval 1000 \
  --cval 500 \
  --seed 100 \
  --everything \
  --verbose

ls -lR "$OUT_DIR"
