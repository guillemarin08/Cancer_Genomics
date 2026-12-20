#!/bin/bash
#SBATCH --job-name=07_clonality
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/clonality_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/clonality_%j.e

# Tumor heterogeneity / clonality of AD2881 (optional bonus step of the course).
#   1. export the FACETS segments (high-sensitivity run, autosomes; local copy
#      number used for the CCF)
#      from the .rds object, with R inside the facets-suite container
#   2. compute VAF and cancer cell fraction (CCF) of every somatic SNV of the
#      course VCF and cluster them (07_clonality_CCF.R, R module)

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
VCF="$COURSE_DIR/VEP/input/Panagiotis_Chouvardas_2026/AD2881.PASS.vcf.gz"
FACETS_DIR="$BASE_DIR/output/structural_variants/06b_facets_autosomes/AD2881__AD2882_autosomes"
FACETS_RDS="$FACETS_DIR/AD2881__AD2882_autosomes_hisens.rds"
FACETS_SUMMARY="$FACETS_DIR/AD2881__AD2882_autosomes.txt"
SCRIPT_DIR="$BASE_DIR/scripts/structural_variants_scripts"
FACETS_SIF="$COURSE_DIR/containers/facets-suite-dev.img"

# Output definitions
OUT_DIR="$BASE_DIR/output/structural_variants/07_clonality"
SEGS="$OUT_DIR/facets_hisens_segments.tsv"
mkdir -p "$OUT_DIR"

# Step 1: FACETS segments (chrom, start, end, cf.em, tcn.em, lcn.em, ...)
apptainer exec --bind /data "$FACETS_SIF" Rscript -e "
  x <- readRDS('$FACETS_RDS')
  s <- if (is.data.frame(x)) x else if (!is.null(x\$segs)) x\$segs else x\$cncf
  write.table(s, '$SEGS', sep = '\t', quote = FALSE, row.names = FALSE)
  cat('segments:', nrow(s), '\n'); print(head(s))" || exit 1

# Step 2: VAF, CCF and clustering
module load R/4.3.2-foss-2021a
Rscript -e 'lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  for (p in c("data.table", "ggplot2")) if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, lib = lib, repos = "https://cloud.r-project.org")'

Rscript "$SCRIPT_DIR/07_clonality_CCF.R" "$VCF" "$SEGS" "$FACETS_SUMMARY" "$OUT_DIR"
