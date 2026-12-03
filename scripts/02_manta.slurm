#!/bin/bash
#SBATCH --job-name=manta
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=48G
#SBATCH --time=05:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=logs/manta_%j.out
#SBATCH --error=logs/manta_%j.err
# Submit from the repo root:  sbatch scripts/02_manta.slurm

module load BCFtools/1.12-GCC-10.3.0
set -euo pipefail
source scripts/config.sh
RUN=$WORKDIR/manta
MANTA="apptainer exec --bind /data $CONT/manta_1.6.0.sif"

# Manta refuses to configure into a folder that already contains a workflow
if [ -e "$RUN/runWorkflow.py" ]; then echo "$RUN already configured: delete it to rerun" >&2; exit 1; fi
mkdir -p "$RUN"

# 1) Configure the tumor/normal workflow
$MANTA configManta.py \
    --normalBam "$NORMAL" \
    --tumorBam  "$TUMOR" \
    --referenceFasta "$REF" \
    --runDir "$RUN"

# 2) Run locally with this job's cores (-j) and memory in GB (-g)
$MANTA python2 "$RUN/runWorkflow.py" -m local -j 6 -g 48

# 3) Somatic SVs: PASS only, and counts per SV type
#    Main output: $RUN/results/variants/somaticSV.vcf.gz
bcftools view -f PASS "$RUN/results/variants/somaticSV.vcf.gz" -Oz -o "$RUN/somaticSV.PASS.vcf.gz"
bcftools index -t "$RUN/somaticSV.PASS.vcf.gz"

echo "Somatic SVs (all / PASS) per type:"
bcftools query -f '%INFO/SVTYPE\n' "$RUN/results/variants/somaticSV.vcf.gz" | sort | uniq -c
bcftools query -f '%INFO/SVTYPE\n' "$RUN/somaticSV.PASS.vcf.gz"            | sort | uniq -c
