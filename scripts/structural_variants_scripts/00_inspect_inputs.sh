#!/bin/bash
#SBATCH --job-name=00_inspect_SV_inputs
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/inspect_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/inspect_%j.e

# Inspect the inputs of the structural variant / copy number part:
# BAM headers (sample names, chromosome naming, aligner), reference genome,
# and the commands available in the course containers.

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
TUMOR_BAM="$COURSE_DIR/bam/AD2881.recal.bam"
NORMAL_BAM="$COURSE_DIR/bam/AD2882.recal.bam"
REF_FA="$COURSE_DIR/references/Homo_sapiens_assembly38.fasta"
CONT="$COURSE_DIR/containers"

# Output definitions
OUT_DIR="$BASE_DIR/output/structural_variants/00_inspection"
mkdir -p "$OUT_DIR"

module load SAMtools/1.13-GCC-10.3.0

{
  echo "=== Tumor BAM: read groups and programs"
  samtools view -H "$TUMOR_BAM" | grep -E "^@RG|^@PG" | head -5
  echo "=== Normal BAM: read groups"
  samtools view -H "$NORMAL_BAM" | grep "^@RG"
  echo "=== BAM chromosome names (first 3) and number of contigs"
  samtools view -H "$TUMOR_BAM" | grep "^@SQ" | head -3
  samtools view -H "$TUMOR_BAM" | grep -c "^@SQ"
  echo "=== Reference chromosome names (first 3) and number of contigs"
  head -3 "$REF_FA.fai"
  wc -l < "$REF_FA.fai"
  echo "=== delly"
  apptainer exec "$CONT/delly.sif" delly 2>&1 | head -25
  apptainer exec "$CONT/delly.sif" delly filter 2>&1 | head -30
  echo "=== manta"
  apptainer exec "$CONT/manta_1.6.0.sif" bash -c 'which configManta.py; ls $(dirname $(which configManta.py))' 2>&1 | head
  echo "=== facets-suite"
  apptainer exec "$CONT/facets-suite-dev.img" bash -c 'which run-facets-wrapper.R; ls /usr/bin/*.R /usr/local/bin/*.R 2>/dev/null' 2>&1 | head
  apptainer exec "$CONT/facets-suite-dev.img" run-facets-wrapper.R --help 2>&1 | head -60
  echo "=== wally"
  apptainer exec "$CONT/wally.sif" wally 2>&1 | head -20
  apptainer exec "$CONT/wally.sif" wally region 2>&1 | head -40
} > "$OUT_DIR/inspection.txt" 2>&1
