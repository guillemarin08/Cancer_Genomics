#!/bin/bash
#SBATCH --job-name=05_wally
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --account=class-407009-ws-2026
##SBATCH --reservation=class-407009-2026-12-10   # remove one '#' on a class day
#SBATCH --output=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/wally_%j.o
#SBATCH --error=/data/users/gmaringarcia/Cancer_Genomics/logs/structural_variants/wally_%j.e

# Read-level plots of every somatic PASS SV with wally 0.9.2 (course
# container): tumor AD2881 (top) and normal AD2882 (bottom). Regions come from
# wally_regions.tsv (step 04). Short SVs are shown in one window; large SVs and
# translocations as two windows side by side, one per breakpoint (-s 2).
# Each SV gets a small BED file whose name column is the SV id, so the PNG is
# named after the SV (e.g. SV01_INV.png).
#   -p paired-end view, -c soft-clips, -u supplementary (split-read) alignments

# Define directories and input files
BASE_DIR="/data/users/gmaringarcia/Cancer_Genomics"
COURSE_DIR="/data/courses/cancergenomics/2026"
TUMOR_BAM="$COURSE_DIR/bam/AD2881.recal.bam"
NORMAL_BAM="$COURSE_DIR/bam/AD2882.recal.bam"
REF_FA="$COURSE_DIR/references/Homo_sapiens_assembly38.fasta"
REGIONS="$BASE_DIR/output/structural_variants/04_comparison/wally_regions.tsv"

# Container
WALLY_SIF="$COURSE_DIR/containers/wally.sif"

# Output definitions
OUT_DIR="$BASE_DIR/output/structural_variants/05_wally"
mkdir -p "$OUT_DIR"
cd "$OUT_DIR"   # wally writes the PNGs to the working directory

# column positions in wally_regions.tsv (awk keeps empty fields)
header=$(head -1 "$REGIONS")
col() { echo "$header" | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1; }
C_ID=$(col plot_id); C_REG=$(col region); C_N=$(col n_windows)

tail -n +2 "$REGIONS" | awk -F'\t' -v ci="$C_ID" -v cr="$C_REG" -v cn="$C_N" '{print $ci "|" $cr "|" $cn}' |
while IFS='|' read -r id region n; do
  bed="$OUT_DIR/$id.bed"; : > "$bed"
  for r in ${region//,/ }; do
    chr=${r%:*}; se=${r##*:}
    printf "%s\t%s\t%s\t%s\n" "$chr" "${se%-*}" "${se#*-}" "$id" >> "$bed"
  done
  echo "Plotting $id ($n window(s)): $region"
  apptainer exec --bind /data "$WALLY_SIF" wally region \
    -g "$REF_FA" -R "$bed" -s "$n" -p -c -u -x 1600 \
    "$TUMOR_BAM" "$NORMAL_BAM" || echo "wally failed for $id" >&2
done

ls -l "$OUT_DIR"/*.png
