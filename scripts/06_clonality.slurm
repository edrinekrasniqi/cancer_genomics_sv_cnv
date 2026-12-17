#!/bin/bash
#SBATCH --job-name=clonality
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=logs/clonality_%j.out
#SBATCH --error=logs/clonality_%j.err
# Bonus step: tumor heterogeneity / clonality.  Submit from the repo root:  sbatch scripts/06_clonality.slurm

module load BCFtools/1.12-GCC-10.3.0
set -euo pipefail
source scripts/config.sh
OUT=$WORKDIR/clonality
mkdir -p "$OUT"

VCF=$DATA/VEP/input/Panagiotis_Chouvardas_2026/AD2881.filtered.vcf.gz   # Mutect2, AD2881 vs AD2882
SEG=$WORKDIR/facets/segments_cval150.tsv                                 # FACETS default fit
PURITY=$(awk -F'\t' '$1==150 {print $2}' "$WORKDIR/facets/fit_summary.tsv")
echo "Purity from FACETS (cval 150): $PURITY"

# 1) PASS, biallelic SNVs with allele depths (tumor first, then normal)
bcftools view -f PASS -v snps -m2 -M2 -s AD2881,AD2882 "$VCF" \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD\t]\n' > "$OUT/pass_snvs.tsv"
echo "PASS biallelic SNVs: $(wc -l < "$OUT/pass_snvs.tsv")"

# 2) CCF estimation and clustering
apptainer exec --bind /data "$CONT/facets-suite-dev.img" \
    Rscript scripts/06_clonality.R "$OUT/pass_snvs.tsv" "$SEG" "$PURITY" "$OUT"

# 3) Sensitivity analysis: purity from the SNV VAF peak in diploid regions (2 x 0.092 = 0.18)
apptainer exec --bind /data "$CONT/facets-suite-dev.img" \
    Rscript scripts/06_clonality.R "$OUT/pass_snvs.tsv" "$SEG" 0.18 "$WORKDIR/clonality_purity0.18"
