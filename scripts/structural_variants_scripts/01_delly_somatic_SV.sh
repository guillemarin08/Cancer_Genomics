#!/bin/bash
#SBATCH --job-name=01_delly_somatic
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=6
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/delly_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/delly_%j.e

# Somatic structural variant calling with DELLY 2.8.2 (course container).
#   1. delly sr     : short-read SV discovery on tumor (AD2881) and normal (AD2882)
#                     together, using paired-end and split-read evidence
#   2. delly filter : somatic mode, keeps SVs supported in the tumor and absent
#                     from the matched normal; -p keeps only PASS sites
# Regions that are hard to map (centromeres, telomeres) are excluded with the
# exclude list provided by the DELLY authors, if it can be downloaded.

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
TUMOR_BAM="$COURSE_DIR/bam/AD2881.recal.bam"
NORMAL_BAM="$COURSE_DIR/bam/AD2882.recal.bam"
REF_FA="$COURSE_DIR/references/Homo_sapiens_assembly38.fasta"

# Containers
DELLY_SIF="$COURSE_DIR/containers/delly.sif"
BCFTOOLS_SIF="$BASE_DIR/containers/bcftools.img"

# Output definitions
OUT_DIR="$BASE_DIR/output/structural_variants/01_delly"
ALL_BCF="$OUT_DIR/AD2881_AD2882.delly.bcf"
SOMATIC_BCF="$OUT_DIR/AD2881_AD2882.delly.somatic.bcf"
SOMATIC_VCF="$OUT_DIR/AD2881_AD2882.delly.somatic.PASS.vcf.gz"
SAMPLES="$OUT_DIR/samples.tsv"
EXCL="$OUT_DIR/human.hg38.excl.tsv"

mkdir -p "$OUT_DIR"

DELLY="apptainer exec --bind /data $DELLY_SIF delly"
BCFTOOLS="apptainer exec --bind /data $BCFTOOLS_SIF bcftools"

# Step 0: exclude list (optional, the run continues without it)
if [ ! -s "$EXCL" ]; then
  for branch in main master; do
    curl -sSfL "https://raw.githubusercontent.com/dellytools/delly/$branch/excludeTemplates/human.hg38.excl.tsv" -o "$EXCL" && break
  done
fi
EXCL_OPT=""
if [ -s "$EXCL" ]; then EXCL_OPT="-x $EXCL"; else echo "Exclude list not available, running without it"; fi

# Step 1: SV discovery (DELLY parallelizes over samples)
export OMP_NUM_THREADS=2
$DELLY sr -g "$REF_FA" $EXCL_OPT -o "$ALL_BCF" "$TUMOR_BAM" "$NORMAL_BAM"

# Step 2: somatic filter (sample names = SM tags of the BAM read groups)
printf "AD2881\ttumor\nAD2882\tcontrol\n" > "$SAMPLES"
$DELLY filter -f somatic -p -s "$SAMPLES" -o "$SOMATIC_BCF" "$ALL_BCF"

# Step 3: VCF for the downstream steps, and counts per SV type
$BCFTOOLS view "$SOMATIC_BCF" -Oz -o "$SOMATIC_VCF"
$BCFTOOLS index --tbi "$SOMATIC_VCF"

echo "All DELLY calls:          $($BCFTOOLS view -H "$ALL_BCF" | wc -l)"
echo "Somatic PASS DELLY calls: $($BCFTOOLS view -H "$SOMATIC_VCF" | wc -l)"
$BCFTOOLS query -f '%INFO/SVTYPE\n' "$SOMATIC_VCF" | sort | uniq -c
