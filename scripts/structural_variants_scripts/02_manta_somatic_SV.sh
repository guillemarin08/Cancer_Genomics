#!/bin/bash
#SBATCH --job-name=02_manta_somatic
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=6
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/manta_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/manta_%j.e

# Somatic structural variant calling with Manta 1.6.0 (course container),
# tumor AD2881 against matched normal AD2882 (whole genome).
#   1. configManta.py : writes the workflow into the run directory
#   2. runWorkflow.py : runs it locally on 6 cores
# Manta assembles the regions with discordant pairs / split reads around each
# candidate breakpoint. Somatic calls are in results/variants/somaticSV.vcf.gz;
# only PASS calls are kept for the downstream steps.

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
TUMOR_BAM="$COURSE_DIR/bam/AD2881.recal.bam"
NORMAL_BAM="$COURSE_DIR/bam/AD2882.recal.bam"
REF_FA="$COURSE_DIR/references/Homo_sapiens_assembly38.fasta"

# Containers
MANTA_SIF="$COURSE_DIR/containers/manta_1.6.0.sif"
BCFTOOLS_SIF="$BASE_DIR/containers/bcftools.img"

# Output definitions
OUT_DIR="$BASE_DIR/output/structural_variants/02_manta"
RUN_DIR="$OUT_DIR/manta_run"
SOMATIC_VCF="$OUT_DIR/AD2881_AD2882.manta.somatic.PASS.vcf.gz"

mkdir -p "$OUT_DIR"

MANTA="apptainer exec --bind /data $MANTA_SIF"
BCFTOOLS="apptainer exec --bind /data $BCFTOOLS_SIF bcftools"

# Location of configManta.py inside the container
CONFIG=$($MANTA bash -c 'for d in /opt/manta/bin /usr/local/bin /usr/bin /manta/bin; do [ -f $d/configManta.py ] && echo $d/configManta.py && exit; done; find / -xdev -name configManta.py 2>/dev/null | head -1')
if [ -z "$CONFIG" ]; then echo "configManta.py not found in the container" >&2; exit 1; fi
echo "Using $CONFIG"

# Step 1: configure (only on the first run; if the run directory exists,
# runWorkflow.py resumes the workflow and skips the tasks already completed)
if [ ! -f "$RUN_DIR/runWorkflow.py" ]; then
  $MANTA python2 "$CONFIG" \
    --normalBam "$NORMAL_BAM" \
    --tumorBam "$TUMOR_BAM" \
    --referenceFasta "$REF_FA" \
    --runDir "$RUN_DIR"
else
  echo "Resuming existing Manta run in $RUN_DIR"
fi

# Step 2: run
$MANTA python2 "$RUN_DIR/runWorkflow.py" -m local -j 6 -g 44

# Step 3: keep PASS somatic calls, and counts per SV type
$BCFTOOLS view -f PASS "$RUN_DIR/results/variants/somaticSV.vcf.gz" -Oz -o "$SOMATIC_VCF"
$BCFTOOLS index --tbi "$SOMATIC_VCF"

echo "All somatic Manta calls:  $($BCFTOOLS view -H "$RUN_DIR/results/variants/somaticSV.vcf.gz" | wc -l)"
echo "Somatic PASS Manta calls: $($BCFTOOLS view -H "$SOMATIC_VCF" | wc -l)"
$BCFTOOLS query -f '%INFO/SVTYPE\n' "$SOMATIC_VCF" | sort | uniq -c
