#!/bin/bash
#SBATCH --job-name=04_compare_SV
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/compare_SV_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/compare_SV_%j.e

# Compare DELLY and Manta somatic SVs, add overlapped genes and known cancer
# genes, make summary plots and choose the regions plotted with wally
# (runs 04_compare_SV_callers.R).

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
SCRIPT_DIR="$BASE_DIR/scripts/structural_variants_scripts"
SV_DIR="$BASE_DIR/output/structural_variants"

# Output definitions
OUT_DIR="$SV_DIR/04_comparison"
mkdir -p "$OUT_DIR"

module load R/4.3.2-foss-2021a

# R packages needed by the R script; installed in the user library if missing
Rscript -e 'lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  for (p in c("data.table", "ggplot2")) if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, lib = lib, repos = "https://cloud.r-project.org")'

Rscript "$SCRIPT_DIR/04_compare_SV_callers.R" \
  "$SV_DIR/01_delly/AD2881_AD2882.delly.somatic.PASS.vcf.gz" \
  "$SV_DIR/02_manta/AD2881_AD2882.manta.somatic.PASS.vcf.gz" \
  "$SV_DIR/03_VEP/AD2881_AD2882.delly.somatic.PASS.vep.txt" \
  "$SV_DIR/03_VEP/AD2881_AD2882.manta.somatic.PASS.vep.txt" \
  "$SV_DIR/03_VEP/cancerGeneList.txt" \
  "$OUT_DIR"
