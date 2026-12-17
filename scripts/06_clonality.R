# Bonus: tumor heterogeneity / clonality of AD2881
#
# Converts the VAF of each somatic SNV (Mutect2 PASS) into a cancer cell fraction (CCF),
# correcting for tumor purity and local copy number from FACETS, then clusters the CCFs
# to find the clonal trunk and possible subclones.
#
#   CCF = VAF / p * (p * CN_t + 2 * (1 - p)) / m
#   p = purity, CN_t = tumor total copy number at the SNV, m = mutation multiplicity
#
# Usage: Rscript 06_clonality.R <snvs.tsv> <facets_segments.tsv> <purity> <outdir>
# Uses base R only, so it runs in the course FACETS container.

args      <- commandArgs(trailingOnly = TRUE)
snv_file  <- args[1]
seg_file  <- args[2]
purity    <- as.numeric(args[3])
outdir    <- args[4]
min_depth <- 20     # min. tumor depth at the SNV
min_alt   <- 3      # min. ALT reads in the tumor
max_k     <- 4      # max. number of clusters tested
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(1234)
p <- purity

# 1) Read SNVs and allele counts
v <- read.delim(snv_file, header = FALSE, fill = TRUE, colClasses = "character")[, 1:6]
names(v) <- c("chrom", "pos", "ref", "alt", "ad_t", "ad_n")
v$pos  <- as.integer(v$pos)
ad     <- function(x, i) as.integer(vapply(strsplit(x, ","), `[`, "", i))
v$t_ref <- ad(v$ad_t, 1); v$t_alt <- ad(v$ad_t, 2)
v$n_ref <- ad(v$ad_n, 1); v$n_alt <- ad(v$ad_n, 2)
v$t_depth <- v$t_ref + v$t_alt
v$vaf     <- v$t_alt / v$t_depth
n_input   <- nrow(v)

# Autosomes only: the patient is male and FACETS does not model the single X correctly
v$chr_num <- suppressWarnings(as.integer(sub("^chr", "", v$chrom)))
v <- v[!is.na(v$chr_num) & v$chr_num <= 22, ]
n_auto <- nrow(v)
v <- v[v$t_depth >= min_depth & v$t_alt >= min_alt, ]
n_depth <- nrow(v)

# 2) Copy number at each SNV from the FACETS segments
seg <- read.delim(seg_file)
v$seg <- NA_integer_
for (i in seq_len(nrow(seg))) {
  hit <- which(v$chr_num == seg$chrom[i] & v$pos >= seg$start[i] & v$pos <= seg$end[i])
  v$seg[hit] <- i
}
v$tcn   <- seg$tcn.em[v$seg]
v$lcn   <- seg$lcn.em[v$seg]
v$cn_cf <- seg$cf.em[v$seg]          # cellular fraction of the copy-number state
v <- v[!is.na(v$tcn) & v$tcn > 0, ]  # SNVs outside segments or in CN 0 segments are dropped
n_cn <- nrow(v)

v$cn_state <- ifelse(v$tcn == 2 & v$lcn %in% 1, "diploid_2/1",
              ifelse(v$tcn == 2 & v$lcn %in% 0, "CN-LOH_2/0",
              ifelse(v$tcn > 2, paste0("gain_", v$tcn, "/", v$lcn),
              ifelse(v$tcn == 1, "loss_1/0", paste0("other_", v$tcn, "/", v$lcn)))))
# A CN change present in only part of the tumor cells (cf < purity) makes the CCF less certain
v$subclonal_cn <- !is.na(v$cn_cf) & v$cn_cf < 0.9 * p & !(v$tcn == 2 & v$lcn %in% 1)

# 3) Multiplicity and point estimate of the CCF
v$denom   <- p * v$tcn + 2 * (1 - p)                              # average copies per cell in the sample
v$major   <- pmax(ifelse(is.na(v$lcn), v$tcn, v$tcn - v$lcn), 1)  # max. possible multiplicity
v$m       <- pmin(pmax(round(v$vaf * v$denom / p), 1), v$major)
v$ccf     <- v$vaf * v$denom / (p * v$m)
v$mf      <- p * v$m / v$denom                                     # expected VAF = mf * CCF

# Log-likelihood of the ALT count given expected VAF f, conditioned on the SNV having been
# detected (ALT >= min_alt). Without this, low-VAF subclonal SNVs that passed the filter by
# chance pull subclone CCFs upwards (detection bias, strong at low purity).
loglik <- function(alt, dep, f) {
  f <- pmin(pmax(f, 1e-6), 0.999)
  dbinom(alt, dep, f, log = TRUE) - pbinom(min_alt - 1, dep, f, lower.tail = FALSE, log.p = TRUE)
}

# 4) CCF uncertainty from the read counts (binomial likelihood on a CCF grid)
#    Clonal: upper end of the 95% interval >= 0.95; subclonal: interval clearly below 1.
grid <- seq(0.01, 1, by = 0.01)
logL <- sapply(grid, function(c) loglik(v$t_alt, v$t_depth, v$mf * c))
logL <- matrix(logL, nrow = nrow(v))
post <- exp(logL - apply(logL, 1, max)); post <- post / rowSums(post)
cdf  <- t(apply(post, 1, cumsum))
v$ccf_low     <- grid[max.col(cdf >= 0.025, ties.method = "first")]
v$ccf_high    <- grid[max.col(cdf >= 0.975, ties.method = "first")]
v$p_clonal    <- rowSums(post[, grid >= 0.9, drop = FALSE])
v$clonal_call <- ifelse(v$ccf_high >= 0.95, "clonal", "subclonal")

# 5) Clustering: binomial mixture on the read counts, k = 1..max_k, chosen by BIC
bmm <- function(alt, dep, mf, k, ccf0, iter = 300, tol = 1e-6) {
  c  <- as.numeric(quantile(pmin(ccf0, 1.2), (1:k) / (k + 1)))
  w  <- rep(1 / k, k)
  ll_old <- -Inf
  for (it in seq_len(iter)) {
    lp <- sapply(1:k, function(j) log(w[j]) + loglik(alt, dep, mf * c[j]))
    lp <- matrix(lp, ncol = k)
    mx <- apply(lp, 1, max)
    ll <- sum(mx + log(rowSums(exp(lp - mx))))
    r  <- exp(lp - mx); r <- r / rowSums(r)
    w  <- pmax(colSums(r) / length(alt), 1e-8)
    for (j in 1:k) {
      c[j] <- optimize(function(cc) -sum(r[, j] * loglik(alt, dep, mf * cc)),
                       c(0.01, 1.5))$minimum
    }
    if (abs(ll - ll_old) < tol) break
    ll_old <- ll
  }
  o <- order(c, decreasing = TRUE)
  list(k = k, ccf = c[o], weight = w[o], loglik = ll,
       bic = -2 * ll + (2 * k - 1) * log(length(alt)),
       cluster = match(max.col(r), o), iterations = it)
}

fits <- lapply(1:max_k, function(k) bmm(v$t_alt, v$t_depth, v$mf, k, v$ccf))
bic  <- data.frame(k = 1:max_k,
                   BIC = round(sapply(fits, `[[`, "bic"), 1),
                   cluster_CCFs = sapply(fits, function(f) paste(round(f$ccf, 2), collapse = ", ")),
                   cluster_fractions = sapply(fits, function(f) paste(round(f$weight, 2), collapse = ", ")))
# Best k by BIC, ignoring solutions with a cluster holding < 5% of the SNVs (likely noise)
ok   <- sapply(fits, function(f) all(f$weight >= 0.05))
best <- fits[[ which(ok)[ which.min(bic$BIC[ok]) ] ]]
v$cluster <- best$cluster

clusters <- data.frame(cluster = seq_len(best$k), ccf = round(best$ccf, 3),
                       fraction_of_snvs = round(best$weight, 3),
                       n_snvs = as.integer(table(factor(v$cluster, levels = seq_len(best$k)))))
clusters$label <- ifelse(clusters$ccf >= 0.85, "clonal (trunk)", "subclonal")

# 6) Purity check: clonal heterozygous SNVs in diploid regions should have VAF = p / 2
dip <- v$vaf[v$cn_state == "diploid_2/1"]
d   <- density(dip, from = 0.02, to = 0.6, adjust = 1.2)
vaf_peak <- d$x[which.max(d$y)]

# 7) Output tables
out_cols <- c("chrom", "pos", "ref", "alt", "t_ref", "t_alt", "t_depth", "vaf", "n_alt",
              "tcn", "lcn", "cn_state", "cn_cf", "subclonal_cn", "m", "ccf",
              "ccf_low", "ccf_high", "p_clonal", "clonal_call", "cluster")
write.table(v[, out_cols], file.path(outdir, "snvs_ccf.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bic, file.path(outdir, "cluster_model_selection.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(clusters, file.path(outdir, "clusters.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(outdir, "summary.txt"), split = TRUE)
cat("Clonality analysis of AD2881 (purity used:", p, ")\n\n")
cat("SNVs: input", n_input, "| autosomal", n_auto, "| depth >=", min_depth, "& alt >=", min_alt, ":",
    n_depth, "| with copy number:", n_cn, "\n\n")
cat("SNVs per copy-number state:\n"); print(table(v$cn_state))
cat("\nSNVs in subclonal copy-number segments:", sum(v$subclonal_cn), "\n")
cat("Median tumor depth:", median(v$t_depth), "| median VAF:", round(median(v$vaf), 3), "\n")
cat("\nPurity check: VAF peak of SNVs in diploid regions =", round(vaf_peak, 3),
    "-> implied purity = 2 x peak =", round(2 * vaf_peak, 2), "(FACETS:", p, ")\n")
cat("\nMultiplicity (m) of SNVs:\n"); print(table(v$m))
cat("\nPer-SNV call (clonal = upper 95% CCF bound >= 0.95):\n"); print(table(v$clonal_call))
cat("\nModel selection (binomial mixture; lower BIC = better):\n"); print(bic, row.names = FALSE)
cat("\nChosen model: k =", best$k, "\n"); print(clusters, row.names = FALSE)
sink()

# 8) Figures
cols <- c("#1b3a6b", "#2a9d8f", "#e76f51", "#8d6cab")[seq_len(best$k)]

png(file.path(outdir, "vaf_histogram.png"), width = 1400, height = 1000, res = 150)
hist(v$vaf, breaks = seq(0, 1, 0.01), col = "grey75", border = "white",
     main = "AD2881: VAF of somatic SNVs (autosomes, PASS)", xlab = "Variant allele frequency")
abline(v = p / 2, col = "#e76f51", lwd = 2, lty = 2)
abline(v = vaf_peak, col = "#1b3a6b", lwd = 2)
legend("topright", bty = "n", lwd = 2, lty = c(2, 1), col = c("#e76f51", "#1b3a6b"),
       legend = c(paste0("expected clonal het. VAF in diploid regions (p/2 = ", p / 2, ")"),
                  paste0("observed peak in diploid regions (", round(vaf_peak, 3), ")")))
dev.off()

png(file.path(outdir, "ccf_clusters.png"), width = 1400, height = 1000, res = 150)
br <- seq(0, max(1.6, ceiling(max(v$ccf) * 10) / 10), by = 0.04)
h  <- sapply(seq_len(best$k), function(j) hist(pmin(v$ccf[v$cluster == j], max(br)), breaks = br, plot = FALSE)$counts)
h  <- matrix(h, ncol = best$k)
barplot(t(h), space = 0, col = cols, border = "white", names.arg = NULL,
        main = "AD2881: cancer cell fraction (CCF) of somatic SNVs", xlab = "CCF", ylab = "Number of SNVs")
ax <- seq(0, max(br), by = 0.2)
axis(1, at = ax / 0.04, labels = ax)
abline(v = best$ccf / 0.04, col = cols, lwd = 2, lty = 2)
abline(v = 1 / 0.04, col = "black", lwd = 1, lty = 3)
legend("topright", bty = "n", fill = cols,
       legend = paste0("cluster ", seq_len(best$k), ": CCF ", round(best$ccf, 2), ", ",
                       round(100 * best$weight), "% of SNVs, ", clusters$label))
dev.off()

png(file.path(outdir, "vaf_vs_depth.png"), width = 1400, height = 1000, res = 150)
plot(v$t_depth, v$vaf, pch = 16, cex = 0.5, col = adjustcolor(cols[v$cluster], 0.5), log = "x",
     xlab = "Tumor depth (log scale)", ylab = "VAF", main = "AD2881: VAF vs depth, coloured by cluster")
legend("topright", bty = "n", pch = 16, col = cols, legend = paste("cluster", seq_len(best$k)))
dev.off()

png(file.path(outdir, "ccf_intervals.png"), width = 1400, height = 1000, res = 150)
o <- order(v$ccf)
plot(seq_along(o), pmin(v$ccf[o], 1.5), pch = 16, cex = 0.3, col = cols[v$cluster[o]], ylim = c(0, 1.5),
     xlab = "SNVs ordered by CCF", ylab = "CCF (capped at 1.5)", main = "AD2881: per-SNV CCF and 95% interval")
segments(seq_along(o), v$ccf_low[o], seq_along(o), v$ccf_high[o], col = adjustcolor(cols[v$cluster[o]], 0.15))
abline(h = 1, lty = 3)
dev.off()

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
