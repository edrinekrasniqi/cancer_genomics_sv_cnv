# FACETS: tumor purity, ploidy and allele-specific copy number, AD2881 (tumor) vs AD2882 (normal)
# Usage: Rscript 03_facets.R <snp_pileup.gz> <outdir> <hg38|hg19>

args   <- commandArgs(trailingOnly = TRUE)
pileup <- args[1]; outdir <- args[2]; gbuild <- args[3]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages(library(facets))

# 1) Read the pileup, keep SNPs with normal depth >= 35, find heterozygous SNPs,
#    thin to one SNP per 250 bp, and do a first fine segmentation (cval = 25)
set.seed(1234)
rcmat <- readSnpMatrix(pileup)
xx    <- preProcSample(rcmat, gbuild = gbuild, ndepth = 35, snp.nbhd = 250, cval = 25)

# 2) Final segmentation + purity/ploidy fit at several cval values.
#    Higher cval = fewer, larger segments; stable purity/ploidy across cvals = robust fit.
summary <- data.frame()
for (cv in c(100, 150, 300, 500)) {
  set.seed(1234)
  tag <- paste0("cval", cv)
  oo  <- procSample(xx, cval = cv)
  fit <- emcncf(oo)

  write.table(fit$cncf, file.path(outdir, paste0("segments_", tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(list(oo = oo, fit = fit), file.path(outdir, paste0("facets_", tag, ".rds")))

  # Genome-wide plot: log-ratio, log-odds-ratio (allelic imbalance), integer copy numbers, cell fraction
  png(file.path(outdir, paste0("cnv_", tag, ".png")), width = 1800, height = 1400, res = 150)
  plotSample(x = oo, emfit = fit, sname = paste0("AD2881 vs AD2882 (", tag, ")"))
  dev.off()

  # Spider plot: diagnostic for whether the chosen diploid baseline (dipLogR) fits the data
  png(file.path(outdir, paste0("spider_", tag, ".png")), width = 1000, height = 1000, res = 150)
  logRlogORspider(oo$out, oo$dipLogR)
  dev.off()

  len <- fit$cncf$end - fit$cncf$start
  normal <- fit$cncf$tcn.em == 2 & fit$cncf$lcn.em %in% 1
  summary <- rbind(summary, data.frame(
    cval = cv, purity = round(fit$purity, 3), ploidy = round(fit$ploidy, 2),
    dipLogR = round(oo$dipLogR, 3), n_segments = nrow(fit$cncf),
    frac_genome_altered = round(sum(len[!normal], na.rm = TRUE) / sum(len, na.rm = TRUE), 3)))
}
print(summary)
write.table(summary, file.path(outdir, "fit_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 3) Classify segments of the default fit (cval 150) for the report
seg <- read.delim(file.path(outdir, "segments_cval150.tsv"))
seg$class <- with(seg, ifelse(is.na(lcn.em), "minor_CN_unknown",
                    ifelse(tcn.em == 0, "homozygous_deletion",
                    ifelse(tcn.em == 1, "loss_LOH",
                    ifelse(tcn.em == 2 & lcn.em == 0, "CN-neutral_LOH",
                    ifelse(tcn.em > 2 & lcn.em == 0, "gain_LOH",
                    ifelse(tcn.em > 2, "gain", "neutral")))))))
seg$size_mb <- round((seg$end - seg$start) / 1e6, 2)
write.table(seg, file.path(outdir, "segments_cval150_classified.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nMb per segment class (cval 150):\n")
print(aggregate(size_mb ~ class, data = seg, FUN = sum))

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
