#!/bin/bash
set -euo pipefail

# Project directory
PROJECT_DIR="$HOME/projects/brbseq"
cd "$PROJECT_DIR"

# Input files
R1="fastq/Omics_BRBseq_MQ_UDI_1_R1.fastq.gz"
R2="fastq/Omics_BRBseq_MQ_UDI_1_R2.fastq.gz"
WHITELIST="barcodes.txt"

# Reference genome index
GENOME_DIR="/scratch/Omics_in_practice/genomes/GRCh38/index/star"

# Output directory
OUTDIR="results/starsolo"

echo "Checking input files..."

for file in "$R1" "$R2" "$WHITELIST"; do
    if [[ ! -r "$file" ]]; then
        echo "ERROR: Cannot read $file"
        exit 1
    fi
done

echo "Checking STAR genome index..."

for file in Genome SA SAindex chrName.txt geneInfo.tab; do
    if [[ ! -r "$GENOME_DIR/$file" ]]; then
        echo "ERROR: Cannot read $GENOME_DIR/$file"
        exit 1
    fi
done

echo "Checking barcode whitelist..."

awk 'NF != 1 || length($1) != 14 || $1 !~ /^[ACGT]+$/ {
    print "Invalid barcode at line", NR
    exit 1
}' "$WHITELIST"

echo "STAR version:"
STAR --version

# Prevent accidental overwriting of previous results
mkdir -p "$OUTDIR"

if [[ -n "$(find "$OUTDIR" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: $OUTDIR is not empty."
    echo "Choose a new output directory before running STAR."
    exit 1
fi

echo "Starting STARsolo..."

STAR \
--runMode alignReads \
--outSAMmapqUnique 60 \
--runThreadN 8 \
--outSAMunmapped Within \
--soloStrand Forward \
--quantMode GeneCounts \
--outBAMsortingThreadN 8 \
--genomeDir "$GENOME_DIR" \
--soloType CB_UMI_Simple \
--soloCBstart 1 \
--soloCBlen 14 \
--soloUMIstart 15 \
--soloUMIlen 14 \
--soloUMIdedup NoDedup 1MM_Directional \
--soloCellFilter None \
--soloCBwhitelist "$WHITELIST" \
--soloBarcodeReadLength 0 \
--soloFeatures Gene \
--outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
--outFilterMultimapNmax 1 \
--readFilesCommand zcat \
--outSAMtype BAM SortedByCoordinate \
--outFileNamePrefix "$OUTDIR/" \
--readFilesIn "$R2" "$R1"

echo "STARsolo completed successfully."
