#!/bin/bash
#SBATCH --job-name=03_VEP_SV
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/VEP_SV_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/VEP_SV_%j.e

# Annotate the somatic PASS SVs of DELLY and Manta with the genes they overlap
# (Ensembl VEP 116, course container, offline cache). VEP reads SVTYPE and END
# from the VCF; one output line per overlapped transcript, so the genes hit
# by each SV can be collected in the next step. --max_sv_size is raised so
# that large deletions / duplications are annotated as well.

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
VEP_DIR="/data/courses/cancergenomics/2026/VEP"
SV_DIR="$BASE_DIR/output/structural_variants"

# Output definitions
OUT_DIR="$SV_DIR/03_VEP"
mkdir -p "$OUT_DIR"

for caller in delly manta; do
  if [ "$caller" = "delly" ]; then IN="$SV_DIR/01_delly/AD2881_AD2882.delly.somatic.PASS.vcf.gz"; fi
  if [ "$caller" = "manta" ]; then IN="$SV_DIR/02_manta/AD2881_AD2882.manta.somatic.PASS.vcf.gz"; fi

  apptainer exec \
    --bind /data \
    --bind "$VEP_DIR/vep_data:/vep_data" \
    "$VEP_DIR/vep.sif" \
    vep \
    --dir /vep_data --cache --offline \
    --assembly GRCh38 \
    --format vcf \
    --input_file "$IN" \
    --output_file "$OUT_DIR/AD2881_AD2882.${caller}.somatic.PASS.vep.txt" \
    --stats_file "$OUT_DIR/AD2881_AD2882.${caller}.somatic.PASS.vep_summary.html" \
    --symbol --biotype --canonical --variant_class \
    --max_sv_size 300000000 \
    --fork 4 \
    --force_overwrite
done

cp "$VEP_DIR/cancerGeneList.txt" "$OUT_DIR/"
