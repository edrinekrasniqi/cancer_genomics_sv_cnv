# Shared settings for the SV/CNV analysis. Every other script sources this file.

REPO=/data/users/$USER/cancer_genomics_sv_cnv
WORKDIR=$REPO/output          # results (ignored by git)
LOGDIR=$REPO/logs             # SLURM logs (ignored by git)

DATA=/data/courses/cancergenomics/2026
CONT=$DATA/containers

TUMOR=$DATA/bam/AD2881.recal.bam
NORMAL=$DATA/bam/AD2882.recal.bam
PILEUP=$DATA/facets/AD2881__AD2882.snp_pileup.gz

# Reference FASTA the BAMs were aligned to (needs a .fai next to it).
# Filled in after running 00_setup.sh
REF=/data/courses/cancergenomics/2026/references/Homo_sapiens_assembly38.fasta

# Genome build for FACETS: hg38 or hg19 (00_setup.sh tells you which)
GENOME=hg38
