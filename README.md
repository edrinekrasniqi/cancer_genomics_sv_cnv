# Structural variants and copy-number analysis of a tongue tumor

**Cancer Genomics, Autumn Semester 2026, University of Bern**

## Author

Edrinë Krasniqi

## Description

The goal of this part of the course was to run a structural analysis of a tumor/normal pair and to identify potentially interesting somatic changes: structural variants (SVs) and copy-number alterations (CNAs), together with an estimate of tumor purity and ploidy. As an optional bonus step, the clonal composition of the tumor was characterized from its somatic single-nucleotide variants (SNVs).

**Biological samples**

Whole-genome sequencing data from a patient with clinically early-stage (T2N0M0) tongue cancer ([ENA ERP147586](https://www.ebi.ac.uk/ena/browser/view/ERP147586)):

- Tumor: primary tongue tumor **AD2881**
- Normal: paired adjacent normal tongue tissue **AD2882**

The course provided these inputs:
- the BAM files (aligned with BWA-MEM to GRCh38, duplicate-marked and base-quality recalibrated);
- the SNP pileup for FACETS;
- the Mutect2 somatic variant calls used in the bonus step.

## Software and Tool Versions

All tools except SAMtools and BCFtools were run from the containers provided by the course, with Apptainer 1.5.5.

| Tool / Software | Version |
|---|---:|
| Delly | 2.8.2 |
| Manta | 1.6.0 |
| FACETS (R package) | 0.6.0 |
| wally | 0.9.2 |
| R | 3.6.1 |
| BCFtools | 1.12 |
| SAMtools | 1.13 |
| Apptainer | 1.5.5 |

**Reference genome:** GRCh38 (`Homo_sapiens_assembly38.fasta`, Broad Institute version, provided by the course)

## How to run

All scripts are in [`scripts/`](scripts/). Paths to the data, containers and reference are set once in [`config.sh`](scripts/config.sh). Run everything from the repository root:

```bash
bash   scripts/00_setup.sh            # interactive checks, login node
sbatch scripts/01_delly.slurm         # steps 1-3 are independent and can run at the same time
sbatch scripts/02_manta.slurm
sbatch scripts/03_facets.slurm
bash   scripts/04_compare_sv.sh       # after 1 and 2, login node (seconds)
sbatch scripts/05_sv_figures.slurm    # after 1 and 2
sbatch scripts/06_clonality.slurm     # bonus, after 3
```

Results are written to `output/` (not tracked in git). The figures discussed below were copied to [`figures/`](figures/).

## Workflow of Analysis

### 0. Setup and input checks

Run [`00_setup.sh`](scripts/00_setup.sh) interactively.

- **Description**\
  Creates the output and log folders and checks the inputs: sample names in the BAM read groups, genome build, BAM indexes, available reference FASTAs and whether the containers start.

- **Main findings**
  - The read-group sample names are `AD2881` (tumor) and `AD2882` (normal).
  - The BAMs are aligned to GRCh38 with `chr` prefixes (chr1 length 248,956,422 bp), using BWA-MEM 0.7.17 against `Homo_sapiens_assembly38.fasta`. The same reference, with `.fai` and `.dict` indexes, is in the course folder and was used for all tools.
  - Reads are 150 bp long.
  - The normal has about 7.8 million reads on chrY, so **the patient is male**. This matters for the copy-number analysis of chrX (step 4).
  - Apptainer is available only on the compute nodes, so the container checks have to run through SLURM.

### 1. Somatic SV calling with Delly

Run [`01_delly.slurm`](scripts/01_delly.slurm).

- **Description**\
  Delly detects SVs from discordant read pairs (unexpected insert size or orientation) and split reads (reads spanning a breakpoint).
  1. Tumor and normal were called jointly with `delly sr` (short-read mode, 6 threads).
  2. Telomeres and centromeres were excluded with Delly's hg38 exclude list ([`resources/human.hg38.excl.tsv`](resources/human.hg38.excl.tsv)) to reduce false positives in repetitive regions.
  3. Somatic SVs were selected with `delly filter -f somatic`, which keeps SVs supported in the tumor and absent from the matched normal. The default thresholds are a minimum site quality of 300, at least 10× tumor coverage and no alternative-allele support in the normal.
  4. The calls were restricted to `PASS` sites with BCFtools.

- **Main findings**\
  Delly reported **9 somatic SVs (3 BND, 4 DEL, 2 INV), of which 7 pass all filters**:

  | Type | Location | Size |
  |---|---|---:|
  | INV | chr1:25,283,643–25,409,778 | 126 kb |
  | DEL | chr1:227,894,537–227,990,142 | 95.6 kb |
  | DEL | chr2:117,982,086–117,982,198 | 113 bp |
  | INV | chr9:83,888,038–85,841,988 | 1.95 Mb |
  | DEL | chr9:109,523,765–109,524,406 | 641 bp |
  | DEL | chr18:75,858,051–75,858,377 (highest quality, QUAL 780) | 326 bp |
  | BND | chr21:10,452,427 ↔ chr22:10,754,701 | – |

- **Limitations**\
  The full Delly somatic workflow also re-genotypes candidate SVs in a panel of normal samples to remove remaining germline SVs. Only one matched normal was available, so some germline or artefactual calls may remain.

### 2. Somatic SV calling with Manta

Run [`02_manta.slurm`](scripts/02_manta.slurm).

- **Description**\
  Manta also uses paired-end and split-read evidence, but it additionally assembles the reads around each candidate breakpoint to resolve the exact junction. It was configured in tumor/normal mode (`configManta.py --tumorBam --normalBam`) and run locally with 6 cores and 48 GB of memory. The somatic calls (`somaticSV.vcf.gz`) were restricted to `PASS` sites.

- **Main findings**\
  Manta reported **82 somatic SV records (68 BND, 8 DEL, 6 DUP), of which 17 pass all filters (14 BND, 1 DEL, 2 DUP)**. Manta writes translocations and inversions as two BND records, one per breakend, so the 17 PASS records correspond to **10 events**:
  - 5 inter-chromosomal translocations;
  - 2 inversion-type junctions;
  - 1 small deletion;
  - 2 small tandem duplications.
  
  Tumor support is low: typically 3–7 discordant read pairs and 0–5 split reads per event, with none in the normal. That fits the low tumor purity (step 4).

### 3. Comparison of Delly and Manta

Run [`04_compare_sv.sh`](scripts/04_compare_sv.sh). The output is `output/comparison/sv_comparison.tsv`.

- **Description**\
  Each PASS call is reduced to its two breakpoints (chrom1:pos1 – chrom2:pos2). Manta's two BND records per event are merged into one event, and the breakend orientation is read from the VCF ALT field. A same-chromosome junction with 3'-to-3' or 5'-to-5' orientation is an inversion. A Delly and a Manta call count as the same event if **both** breakpoints are within 1 kb of each other. Calls on alt/decoy contigs and calls shorter than 100 bp are flagged.

- **Main findings**

  | Found by | Events |
  |---|---:|
  | Both callers | **1** |
  | Delly only | 6 |
  | Manta only | 9 |

  **The only event called by both tools is an inversion of about 126 kb on chr1 (25,283,660–25,409,849).**
  - Both tools give the same 5'-to-5' orientation, and the breakpoints agree within 17 bp and 71 bp.
  - In the tumor it's supported by 7 discordant pairs (Manta), with none in the normal.
  - The breakpoints lie in ***RHD*** (chr1:25,272,486–25,330,445, plus strand) and ***RHCE*** (chr1:25,362,249–25,430,203, minus strand; GRCh38, NCBI Gene). These are two highly similar (paralogous) Rh blood-group genes in opposite orientation. In such regions, short reads can be mapped to the wrong copy and imitate an inversion. So although this is the best-supported call technically, it may be an artefact or a germline variant rather than a cancer-relevant event.

  **Calls found by one caller only, considered plausible:**
  - Manta translocations chr8:49.04 Mb ↔ chr12:16.75 Mb and chr3:87.56 Mb ↔ chr19:4.51 Mb. These have the strongest support in the tumor.
  - Manta translocations chr1:30.68 Mb ↔ chr9:129.51 Mb and chr7:92.55 Mb ↔ chr16:64.16 Mb.
  - Delly's 95.6 kb deletion on chr1:227.9 Mb, its 1.95 Mb inversion on chr9, and its small deletions (113–641 bp).

  **Calls found by one caller only, likely artefacts:**
  - Delly's chr21 ↔ chr22 BND: both breakpoints are on the repetitive short arms of acrocentric chromosomes.
  - Manta's chr9:42,001 ↔ `chr12_GL877875v1_alt`: one end is at a telomere and the other on an alternative contig.
  - Manta's chr9:65.3–65.7 Mb inversion junction, in a pericentromeric region rich in segmental duplications.
  - Manta's three events of 54–87 bp, at the lower size limit of Manta. One of them also has split-read support in the normal.

  **Why the overlap is so small:** the two callers use different evidence and thresholds (Delly requires QUAL ≥ 300; Manta scores assembled junctions). With only a few supporting reads per event, a small change in evidence moves a call above or below either caller's threshold. The low tumor purity makes this worse.

### 4. Purity, ploidy and copy number with FACETS

Run [`03_facets.slurm`](scripts/03_facets.slurm), which calls [`03_facets.R`](scripts/03_facets.R).

- **Description**\
  FACETS combines two signals: the total read-depth ratio between tumor and normal (log ratio, logR), and the allelic imbalance at heterozygous SNPs (log odds ratio, logOR, related to the B-allele frequency). From these it estimates tumor purity and ploidy, then assigns each genomic segment an integer total copy number and minor copy number. The purity and ploidy have to be estimated before any copy-number call can be interpreted: in a sample with low purity or a non-diploid genome, the raw signal would otherwise be misread.

  Parameters:
  - SNPs with normal depth below 35 were removed, and SNPs were thinned to one per 250 bp.
  - The first, fine segmentation used `cval = 25`.
  - The final segmentation and fit were repeated with `cval` = 100, 150, 300 and 500 (higher = fewer, larger segments) to check whether the purity and ploidy estimates are stable.

  Segments from the default fit (`cval = 150`) were classified as gain, loss with loss of heterozygosity (LOH), copy-neutral LOH, gain with LOH, homozygous deletion or neutral.

- **Main findings**

  | cval | Purity | Ploidy | dipLogR | Segments | Fraction of genome altered* |
  |---:|---:|---:|---:|---:|---:|
  | 100 | 0.30 | 2.09 | −0.019 | 273 | 0.128 |
  | 150 | 0.30 | 2.13 | −0.028 | 157 | 0.180 |
  | 300 | 0.30 | 2.13 | −0.028 | 95 | 0.213 |
  | 500 | 0.30 | 2.13 | −0.028 | 80 | 0.146 |

  \*Including the chrX artefact described below. Excluding chrX, about 13% of the genome is altered at `cval = 150`.

  - **Purity and ploidy:** FACETS estimates a tumor purity of 30% and a near-diploid genome (ploidy 2.1). Both are stable across all four `cval` values.
  - **Altered genome:** at `cval = 150`, about 330 Mb is gained, 28 Mb shows copy-neutral LOH, 0.8 Mb is lost with LOH, and 22 Mb has an unknown minor copy number. The remaining ~2.4 Gb is copy-neutral. The large gains (≥ 5 Mb) are:

    | Region | Size | Total / minor copy number | Cell fraction |
    |---|---:|---|---:|
    | chr3q, 136.9–198.1 Mb (to the end of 3q) | 61.2 Mb | 3 / 1 | 0.19 |
    | chr5p, 0–50.1 Mb (whole p-arm) | 50.1 Mb | 3 / 1 | 0.19 |
    | chr8q, 49.6–83.8 Mb | 34.2 Mb | 4 / 2 | 0.15 |
    | chr8q, 84.6–145.1 Mb (to the end of 8q) | 60.5 Mb | 3 / 1 | 0.17 |
    | chr9q, 39.0–68.8 Mb | 29.9 Mb | 4 / 2 | 0.13 |
    | chr9q, 68.8–124.1 Mb | 55.3 Mb | 3 / 1 | 0.17 |
    | chr11q, 54.6–60.9 Mb | 6.4 Mb | 3 / 1 | 0.17 |
    | chr12p, 18.7–31.0 Mb | 12.4 Mb | 3 / 1 | 0.19 |

  The *TP53* region on 17p shows **copy-neutral LOH** (total 2 / minor 0).
  - **TP53 mutation:** the Mutect2 calls contain a somatic PASS mutation at the same locus, **chr17:7,674,894 G>A = *TP53* c.637C>T, p.R213\*** (stop-gained, truncating; reported as pathogenic in ClinVar). It has 5 ALT reads out of 32 in the tumor (VAF 0.16).
  - **Two hits:** together with the copy-neutral LOH, this is the classic two-hit inactivation of *TP53*. At the SNV-based purity of 0.18, a mutation on both copies of a copy-neutral LOH region is expected at VAF 0.18, which matches the observation, so both remaining copies are mutant. At FACETS' purity of 0.30, the VAF would instead fit one mutant copy of two. Either way the mutation is clonal, but the read depth is low (32×), so the multiplicity is uncertain.
  - **Cell fraction of the gains:** it is 0.13–0.19 for all of them, below FACETS' own purity of 0.30. Taken at face value, every large gain would be present in only part of the tumor cells. More likely the true purity is about 0.18 and the gains are clonal (see step 6 and the critical evaluation).
  - **chrX artefact:** FACETS calls almost the whole of chrX (152.9 Mb) as a "homozygous deletion". This is an **artefact**, not a finding. The patient is male, chrX is present in a single copy in both tumor and normal, and FACETS fits all chromosomes against a diploid baseline. chrX was therefore excluded from the interpretation and from the clonality analysis.
  - **chr18 deletion:** a 0.57 Mb segment at **chr18:23.06–23.63 Mb** is called copy number 0 at a cellular fraction of 0.14. The observed log ratio (−0.23) fits a homozygous deletion present in a subclone of tumor cells. A clonal deletion at this purity would give about −0.51. The signal is weak, but the region has independent SV support (step 5).

  Figures: [`figures/facets_cnv_cval150.png`](figures/facets_cnv_cval150.png) (genome-wide logR, logOR and copy number) and [`figures/facets_spider_cval150.png`](figures/facets_spider_cval150.png) (diagnostic of the diploid baseline).

### 5. Integration and visualization

Run [`05_sv_figures.slurm`](scripts/05_sv_figures.slurm). The figures are in [`figures/`](figures/).

- **Description**\
  wally (`wally region -p -c -u`) was used to draw read-level views of selected breakpoints, ±500 bp around each, with the tumor and normal BAMs as separate tracks. The paired-end view colours discordant pairs by orientation, and soft-clipped and supplementary alignments are shown, which makes split reads visible. Each breakpoint of an event gets its own image, because a 126 kb inversion or a translocation doesn't fit into one read-level window. The SV calls were also compared with the FACETS segments.

  Figures:
  - [`01_shared_INV_chr1_bp1`](figures/01_shared_INV_chr1_bp1.png) / [`bp2`](figures/01_shared_INV_chr1_bp2.png): the inversion called by both tools;
  - [`02_manta_TRA_chr8_chr12_bp1`](figures/02_manta_TRA_chr8_chr12_bp1.png) / [`bp2`](figures/02_manta_TRA_chr8_chr12_bp2.png) and [`03_manta_TRA_chr3_chr19_bp1`](figures/03_manta_TRA_chr3_chr19_bp1.png) / [`bp2`](figures/03_manta_TRA_chr3_chr19_bp2.png): the two best-supported translocations;
  - [`04_delly_DEL95kb_chr1_bp1`](figures/04_delly_DEL95kb_chr1_bp1.png) / [`bp2`](figures/04_delly_DEL95kb_chr1_bp2.png) and [`05_delly_DEL326bp_chr18`](figures/05_delly_DEL326bp_chr18.png): Delly deletions;
  - [`06_manta_nonPASS_chr18_FACETS_loss`](figures/06_manta_nonPASS_chr18_FACETS_loss.png): the breakpoint next to the FACETS chr18 deletion.

- **Main findings**
  - **The chr18 deletion has independent SV support.** Manta has a (non-PASS, somatic score 10) breakend at chr18:23,091,043, joined to chr8:69,629,772. That's 35 kb from where the FACETS deletion segment starts, which is within FACETS' resolution. The read depth there is 15, against 55 at the chr8 end, which fits a copy-number loss at the chr18 side.
  - **The 95.6 kb Delly deletion on chr1 has no matching FACETS loss.** This is expected rather than a contradiction. A heterozygous deletion at about 18–30% purity changes logR by only about −0.1 to −0.2. Over 95 kb, with few heterozygous SNPs, that's below what FACETS can segment.
  - **Most SVs don't touch a FACETS breakpoint,** consistent with balanced events (translocations, inversions) that don't change copy number.

### 6. Bonus: tumor heterogeneity and clonality

Run [`06_clonality.slurm`](scripts/06_clonality.slurm), which calls [`06_clonality.R`](scripts/06_clonality.R). The outputs are in `output/clonality/` (purity 0.30) and `output/clonality_purity0.18/`.

- **Description**\
  Somatic SNVs from Mutect2 (`AD2881.filtered.vcf.gz`, PASS, biallelic, autosomal, tumor depth ≥ 20, ≥ 3 ALT reads; 2,444 SNVs) were combined with the FACETS copy number at each position. Each SNV's variant allele frequency (VAF) was converted to a **cancer cell fraction (CCF)**:

  CCF = VAF / p × (p · CN_t + 2 · (1 − p)) / m

  where *p* is the purity, CN_t the tumor total copy number and *m* the mutation multiplicity (estimated per SNV, capped at the major copy number).
  - A 95% CCF interval was computed for each SNV from its read counts (binomial likelihood). An SNV was called clonal if its interval reached CCF ≥ 0.95.
  - The SNVs were clustered with a binomial mixture model, testing 1–4 clusters and choosing the number by BIC.
  - The likelihood is conditioned on detection (≥ 3 ALT reads). Without this, the low-VAF subclonal SNVs that only passed the filter by chance would push subclone CCFs upwards, a bias that is strong at low purity. On simulated data (purity 0.3, a subclone at CCF 0.4), the corrected model recovered CCF 0.37 instead of a biased 0.61.
  - As an internal check, the VAF peak of SNVs in diploid regions was compared with the value expected from the FACETS purity (p / 2).

- **Main findings**

  | | Purity 0.30 (FACETS) | Purity 0.18 (from SNV VAFs) |
  |---|---|---|
  | Best model (BIC) | 2 clusters: CCF 0.57 (77%), CCF 0.88 (23%) | **1 cluster: CCF 0.97 (100%)** |
  | SNVs called clonal | 1,850 / 2,444 (76%) | 2,364 / 2,444 (**97%**) |

  - **The two purity estimates disagree.** Clonal heterozygous SNVs in diploid regions should peak at VAF = p / 2 = 0.15 if purity is 0.30. The observed peak is at **0.092**, which implies a purity of about **0.18**.
  - **With FACETS' purity (0.30)**, the model suggests that most SNVs (77%) belong to a subclone at CCF 0.57. This is very likely an artefact: if the true purity is about 0.18, all CCFs are scaled down by a factor of about 0.6 (0.18 / 0.30), which moves the clonal cluster to about 0.57.
  - **With the SNV-based purity (0.18)**, a single cluster at CCF 0.97 fits best, and 97% of SNVs are consistent with being clonal.
  - **Conclusion: the tumor appears essentially monoclonal,** with no detectable subclone. That fits an early-stage (T2N0M0) tumor.

  Figures: [`figures/clonality_vaf_histogram.png`](figures/clonality_vaf_histogram.png), [`figures/clonality_ccf_purity0.30.png`](figures/clonality_ccf_purity0.30.png) and [`figures/clonality_ccf_purity0.18.png`](figures/clonality_ccf_purity0.18.png).

## Critical evaluation

- **Purity is the main source of uncertainty.** FACETS estimates 30%, but the SNV allele frequencies point to about 18%.
  - The SNV-based value is more convincing here. It produces a clean clonal peak at CCF ≈ 1, and the VAF peak can only be biased upwards by the detection threshold, never downwards.
  - FACETS has little to work with in this tumor. About 87% of the genome is copy-neutral, and purity is mainly estimated from copy-number changes. Its identical estimate of exactly 0.30 at every `cval` may therefore be weakly supported.
  - FACETS' own segment cell fractions support this. All the large gains (3q, 5p, 8q, 9q, 12p) have a cell fraction of 0.13–0.19, close to the SNV-based purity of 0.18 and well below 0.30. That is the pattern expected if these are clonal events in a sample whose true purity is about 0.18.
  - A lower purity would also change the FACETS copy-number states themselves (all fitted at 30%). For example, the 4-copy segments on 8q and 9q could partly be 3-copy segments at a higher cell fraction. The CNA calls should therefore be read as approximate.
- **Low purity limits sensitivity throughout.** At about 18–30% purity and about 40× tumor depth:
  - somatic SVs are supported by only a handful of reads;
  - copy-number changes produce small logR shifts;
  - a subclone at CCF 0.4 would give an expected VAF of about 0.04 (around 1–2 ALT reads), below the detection limit.
  
  The absence of detectable subclones and the small number of SVs may partly reflect this, not only the biology.
- **The callers agree poorly** (1 shared event out of 16), and the shared inversion lies in the paralogous *RHD*/*RHCE* region, where wrongly placed reads are a well-known source of false SVs. Several single-caller calls lie in repetitive regions (acrocentric short arms, pericentromeric chr9, alt contigs) or are at the size limit, so the true number of somatic SVs is probably small. Read-level inspection (step 5) is needed before any single call is trusted.
- **Without a panel of normals,** germline SVs and recurrent artefacts can't be filtered beyond the single matched normal.
- **chrX can't be interpreted with FACETS in this male patient,** and the chr18 homozygous deletion rests on weak, subclonal-level signal with only non-PASS SV support.
- **Comparison with head and neck squamous cell carcinoma (HNSCC):** typical HNSCC changes include 3q gain, 5p gain, 8q gain, 9p21 (*CDKN2A*) loss, 11q13 (*CCND1*) amplification and 17p (*TP53*) loss or LOH. This tumor shows several of them:
  - **3q gain**, which includes *SOX2* (chr3:181.7 Mb, 3 copies);
  - **5p gain** (whole arm, which includes *TERT*);
  - **8q gain**, which includes *MYC* (chr8:127.7 Mb, 3 copies);
  - a **truncating *TP53* mutation (p.R213\*) with copy-neutral LOH** on 17p, i.e. probably biallelic *TP53* inactivation. *TP53* is the most frequently mutated gene in HNSCC.
  
  *CDKN2A* (9p21) and *CCND1* (11q13) are copy-neutral. So the tumor has the typical early arm-level HNSCC gains, but not the 9p21 deletion or 11q13 amplification often seen in more advanced tumors. A near-diploid genome, a low fraction of altered genome and an essentially clonal mutation profile fit an early-stage tumor.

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
│   ├── 03_facets.slurm
│   ├── 04_compare_sv.sh
│   ├── 05_sv_figures.slurm
│   ├── 06_clonality.R          (bonus)
│   └── 06_clonality.slurm      (bonus)
├── figures/                    (figures discussed in this README)
├── output/                     (not tracked in git)
│   ├── delly/
│   ├── manta/
│   ├── facets/
│   ├── comparison/
│   ├── figures/
│   ├── clonality/
│   └── clonality_purity0.18/
└── logs/                       (SLURM logs, not tracked in git)
```

- `scripts/` contains all analysis scripts. The paths are set in `config.sh`.
- `resources/` contains small reference files used by the scripts.
- `figures/` contains copies of the figures discussed above.
- `output/` contains all results. It is excluded from git because of its size.
- `logs/` contains the SLURM standard-output and error logs.
- The input data (BAM files, SNP pileup, Mutect2 VCF, reference genome) are provided by the course in `/data/courses/cancergenomics/2026/` and are not part of this repository.
