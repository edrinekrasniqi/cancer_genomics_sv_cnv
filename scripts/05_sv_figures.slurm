#!/bin/bash
#SBATCH --job-name=sv_figures
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=logs/sv_figures_%j.out
#SBATCH --error=logs/sv_figures_%j.err
# Read-level figures of selected SVs with wally (tumor and normal stacked).
# Submit from the repo root:  sbatch scripts/05_sv_figures.slurm

set -euo pipefail
source scripts/config.sh
OUT=$WORKDIR/figures
mkdir -p "$OUT"
FLANK=500   # bp shown on each side of a breakpoint

# Breakpoints to plot: name chrom position (space-separated).
# Each breakpoint gets its own image (a 126 kb inversion or a translocation does not fit in one read-level window).
cat > "$OUT/breakpoints.txt" << 'BP'
01_shared_INV_chr1_bp1 chr1 25283660
01_shared_INV_chr1_bp2 chr1 25409849
02_manta_TRA_chr8_chr12_bp1 chr8 49041532
02_manta_TRA_chr8_chr12_bp2 chr12 16754820
03_manta_TRA_chr3_chr19_bp1 chr3 87558390
03_manta_TRA_chr3_chr19_bp2 chr19 4512571
04_delly_DEL95kb_chr1_bp1 chr1 227894537
04_delly_DEL95kb_chr1_bp2 chr1 227990142
06_manta_nonPASS_chr18_FACETS_loss chr18 23091043
BP

# BED for wally (tab-separated): chrom, start, end, name (name = output file name)
awk -v OFS='\t' -v f=$FLANK '{print $2, $3-f, $3+f, $1}' "$OUT/breakpoints.txt" > "$OUT/regions.bed"
# Small deletion: the whole event fits in one window
printf "chr18\t75857800\t75858650\t05_delly_DEL326bp_chr18\n" >> "$OUT/regions.bed"
cat "$OUT/regions.bed"

# wally writes the images into the current folder
cd "$OUT"
apptainer exec --bind /data "$CONT/wally.sif" wally region \
    -g "$REF" -R regions.bed -p -c -u -x 1600 \
    "$TUMOR" "$NORMAL"

ls -lh "$OUT"/*.png