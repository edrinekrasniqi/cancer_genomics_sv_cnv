#!/bin/bash
# Run interactively from the repo root:  bash scripts/00_setup.sh
# Checks everything the job scripts depend on.
source "$(dirname "$0")/config.sh"

mkdir -p "$WORKDIR"/{delly,manta,facets} "$LOGDIR"
echo "Output folder: $WORKDIR"

module load SAMtools 2>/dev/null || echo "!! 'module load SAMtools' failed: run 'module spider samtools' and load the exact name"

echo; echo "== 1. Sample names in the BAMs (Delly needs these) =="
samtools view -H "$TUMOR"  | grep '^@RG' | head -3
samtools view -H "$NORMAL" | grep '^@RG' | head -3

echo; echo "== 2. Genome build =="
echo "chr1 length 248956422 = hg38/GRCh38, 249250621 = hg19/GRCh37"
samtools view -H "$TUMOR" | grep '^@SQ' | head -3
echo "Aligner command (often names the reference):"
samtools view -H "$TUMOR" | grep '^@PG' | head -3

echo; echo "== 3. BAM indexes =="
ls -lh "$DATA"/bam/*.bai

echo; echo "== 4. Candidate reference FASTAs =="
find /data/courses/cancergenomics "/data/users/$USER/Cancer_Genomics/scripts/mutational_signatures_scripts/reference" \
     -maxdepth 5 \( -name '*.fa' -o -name '*.fasta' -o -name '*.fa.gz' \) 2>/dev/null

echo; echo "== 5. Containers =="
ls -lh "$CONT"
apptainer exec --bind /data "$CONT/delly.sif" delly --version 2>&1 | head -3
apptainer exec --bind /data "$CONT/manta_1.6.0.sif" which configManta.py
apptainer exec --bind /data "$CONT/facets-suite-dev.img" Rscript -e 'library(facets); packageVersion("facets")'
