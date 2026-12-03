#!/bin/bash
#SBATCH --job-name=facets
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=logs/facets_%j.out
#SBATCH --error=logs/facets_%j.err
# Submit from the repo root:  sbatch scripts/03_facets.slurm

set -euo pipefail
source scripts/config.sh

apptainer exec --bind /data "$CONT/facets-suite-dev.img" \
    Rscript scripts/03_facets.R "$PILEUP" "$WORKDIR/facets" "$GENOME"
