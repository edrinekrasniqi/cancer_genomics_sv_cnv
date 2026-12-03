# Structural variants and copy-number analysis of a tongue tumor

**Cancer Genomics, Autumn Semester 2026, University of Bern**

## Author

Edrinë Krasniqi

## Description

The goal of this part of the course was to run a structural analysis of a tumor/normal pair and to identify potentially interesting somatic changes: structural variants (SVs) and copy-number alterations (CNAs), together with an estimate of tumor purity and ploidy.

**Biological samples**

Whole-genome sequencing data from a patient with clinically early-stage (T2N0M0) tongue cancer ([ENA ERP147586](https://www.ebi.ac.uk/ena/browser/view/ERP147586)):

- Tumor: primary tongue tumor **AD2881**
- Normal: paired adjacent normal tongue tissue **AD2882**

The input BAM files (aligned with BWA-MEM to GRCh38, duplicate-marked and base-quality recalibrated) and the SNP pileup for FACETS were provided by the course.

## Software and Tool Versions

All tools except SAMtools and BCFtools were run from the containers provided by the course, with Apptainer 1.5.5.

| Tool / Software | Version |
|---|---:|
| Delly | 2.8.2 |
| Manta | 1.6.0 |
| FACETS (R package) | 0.6.0 |
| R | TODO (see `output/facets/sessionInfo.txt`) |
| BCFtools | 1.12 |
| SAMtools | TODO |
| Apptainer | 1.5.5 |

**Reference genome:** GRCh38 (`Homo_sapiens_assembly38.fasta`, Broad Institute version, provided by the course)

## How to run

All scripts are in [`scripts/`](scripts/). Paths to the data, containers and reference are set once in [`config.sh`](scripts/config.sh). Run everything from the repository root:

```bash
bash scripts/00_setup.sh            # interactive checks, run on the login node
sbatch scripts/01_delly.slurm
sbatch scripts/02_manta.slurm
sbatch scripts/03_facets.slurm
```

Steps 1–3 are independent of each other and can run at the same time.

## Workflow of Analysis

### 0. Setup and input checks

Run [`00_setup.sh`](scripts/00_setup.sh) interactively.

- **Description**\
  Creates the output and log folders and checks the inputs: sample names in the BAM read groups, genome build, BAM indexes, available reference FASTAs and whether the containers start.

- **Main findings**\
  The read-group sample names are `AD2881` (tumor) and `AD2882` (normal). The BAMs are aligned to GRCh38 with `chr` prefixes (chr1 length 248,956,422 bp), using BWA-MEM 0.7.17 against `Homo_sapiens_assembly38.fasta`. The same reference, with `.fai` and `.dict` indexes, is available in the course folder and was used for all tools. The read length is 150 bp. Apptainer is available only on the compute nodes, so the container checks have to run through SLURM.

### 1. Somatic SV calling with Delly

Run [`01_delly.slurm`](scripts/01_delly.slurm).

- **Description**\
  Delly detects SVs from discordant read pairs (unexpected insert size or orientation) and split reads (reads spanning a breakpoint). Tumor and normal were called jointly with `delly sr` (short-read mode). Telomeres and centromeres were excluded with Delly's hg38 exclude list ([`resources/human.hg38.excl.tsv`](resources/human.hg38.excl.tsv)) to reduce false positives in repetitive regions. Somatic SVs were then selected with `delly filter -f somatic`, which keeps SVs supported in the tumor and absent from the matched normal. With the default thresholds, this means a minimum site quality of 300, at least 10× tumor coverage and no alternative-allele support in the normal. Finally, the calls were restricted to `PASS` sites with BCFtools.

- **Main findings**\
  TODO: number of somatic SVs per type (DEL, DUP, INV, BND, INS), all and PASS.

- **Limitations**\
  The full Delly somatic workflow also re-genotypes candidate SVs in a panel of normal samples to remove remaining germline SVs. Only one matched normal was available, so some germline or artefactual calls may remain.

### 2. Somatic SV calling with Manta

Run [`02_manta.slurm`](scripts/02_manta.slurm).

- **Description**\
  Manta also uses paired-end and split-read evidence, but it additionally assembles the reads around each candidate breakpoint to resolve the exact junction. It was configured in tumor/normal mode (`configManta.py --tumorBam --normalBam`) and run locally with 6 cores. The somatic calls (`somaticSV.vcf.gz`) were restricted to `PASS` sites.

- **Main findings**\
  TODO: number of somatic SVs per type, all and PASS.

### 3. Comparison of Delly and Manta

Run TODO (comparison script).

- **Description**\
  The PASS calls of both tools are matched by SV type and breakpoint position. SVs found by both callers are considered high-confidence.

- **Main findings**\
  TODO: overlap between the callers, SVs specific to each tool, and the most interesting shared SVs (affected genes).

### 4. Purity, ploidy and copy number with FACETS

Run [`03_facets.slurm`](scripts/03_facets.slurm), which calls [`03_facets.R`](scripts/03_facets.R).

- **Description**\
  FACETS combines the total read-depth ratio between tumor and normal (log ratio) with the allelic imbalance at heterozygous SNPs (log odds ratio, related to the B-allele frequency). From these it estimates tumor purity and ploidy, then assigns each genomic segment an integer total and minor copy number. Before any copy-number calls can be interpreted, the purity and ploidy have to be estimated: a sample with low purity or a non-diploid genome would otherwise be misread.

  Parameters:
  - SNPs with normal depth below 35 were removed, and SNPs were thinned to one per 250 bp.
  - The first, fine segmentation used `cval = 25`.
  - The final segmentation and fit were repeated with `cval` = 100, 150, 300 and 500 (higher = fewer, larger segments) to check whether the purity and ploidy estimates are stable.

  Segments from the default fit (`cval = 150`) were classified as gain, loss with loss of heterozygosity (LOH), copy-neutral LOH, gain with LOH, homozygous deletion or neutral.

- **Main findings**\
  TODO: purity and ploidy (stable across `cval`?), fraction of the genome altered, main gains, losses and LOH regions, and the genes in them.

### 5. Integration and visualization

- **Description**\
  TODO: SVs compared with copy-number breakpoints (e.g. deletions called by Delly and Manta that match FACETS losses); read-level figures of selected SVs with IGV and/or wally.

- **Main findings**\
  TODO

## Critical evaluation

TODO: purity and ploidy confidence, agreement between callers, limitations (a single matched normal and no panel of normals, short reads in repetitive regions, the influence of FACETS parameter choices), and comparison with alterations known in head and neck squamous cell carcinoma.

## Folder Structure

```text
cancer_genomics_sv_cnv/
├── README.md
├── .gitignore
├── resources/
│   └── human.hg38.excl.tsv     (Delly exclude list: telomeres and centromeres)
├── scripts/
│   ├── config.sh               (shared paths and settings)
│   ├── 00_setup.sh
│   ├── 01_delly.slurm
│   ├── 02_manta.slurm
│   ├── 03_facets.R
│   └── 03_facets.slurm
├── output/                     (not tracked in git)
│   ├── delly/
│   ├── manta/
│   └── facets/
└── logs/                       (SLURM logs, not tracked in git)
```

- `scripts/` contains all analysis scripts. The paths are set in `config.sh`.
- `resources/` contains small reference files used by the scripts.
- `output/` contains the results of each tool. It is excluded from git because of its size.
- `logs/` contains the SLURM standard-output and error logs.
- The input data (BAM files, SNP pileup, reference genome) are provided by the course in `/data/courses/cancergenomics/2026/` and are not part of this repository.