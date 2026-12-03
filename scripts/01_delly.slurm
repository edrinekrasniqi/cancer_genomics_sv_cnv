#!/bin/bash
#SBATCH --job-name=delly
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=logs/delly_%j.out
#SBATCH --error=logs/delly_%j.err
# Submit from the repo root:  sbatch scripts/01_delly.slurm

module load BCFtools/1.12-GCC-10.3.0   # before set -u (Lmod can trip over unset variables)
set -euo pipefail
source scripts/config.sh
OUT=$WORKDIR/delly
mkdir -p "$OUT"
DELLY="apptainer exec --bind /data $CONT/delly.sif delly"
EXCL=resources/human.hg38.excl.tsv

# 1) Joint SV calling on tumor + normal, skipping telomeres/centromeres
$DELLY sr -h 6 -x "$EXCL" -g "$REF" -o "$OUT/AD2881_vs_AD2882.bcf" "$TUMOR" "$NORMAL"

# 2) Sample sheet (names = SM tags in the BAM headers)
printf "AD2881\ttumor\nAD2882\tcontrol\n" > "$OUT/samples.tsv"

# 3) Somatic filter: SVs supported in the tumor and absent in the normal
$DELLY filter -f somatic -o "$OUT/somatic.bcf" -s "$OUT/samples.tsv" "$OUT/AD2881_vs_AD2882.bcf"

# 4) VCFs for IGV / downstream, and counts per SV type
bcftools view "$OUT/somatic.bcf" -Oz -o "$OUT/somatic.vcf.gz"
bcftools index -t "$OUT/somatic.vcf.gz"
bcftools view -f PASS "$OUT/somatic.bcf" -Oz -o "$OUT/somatic.PASS.vcf.gz"
bcftools index -t "$OUT/somatic.PASS.vcf.gz"

echo "Somatic SVs (all / PASS) per type:"
bcftools query -f '%INFO/SVTYPE\n' "$OUT/somatic.vcf.gz"      | sort | uniq -c
bcftools query -f '%INFO/SVTYPE\n' "$OUT/somatic.PASS.vcf.gz" | sort | uniq -c
