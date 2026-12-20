#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Tumor heterogeneity / clonality of AD2881 (optional bonus step)
#
# For every somatic SNV of the course VCF (Mutect2, PASS):
#   VAF = alt / (ref + alt) in the tumor
#   local copy number (total tcn, minor lcn) from the FACETS segments
#   cancer cell fraction, assuming the mutation is on one copy (m = 1):
#     CCF = VAF * (p * tcn + 2 * (1 - p)) / (p * m)        p = purity
#   expected VAF of a clonal heterozygous mutation in that segment:
#     VAF_clonal = p * m / (p * tcn + 2 * (1 - p))
# Clustering: binomial mixture on the read counts (the idea behind PyClone /
# sciClone). Each cluster k has one CCF c_k; a mutation of that cluster has
#   alt ~ Binomial(depth, VAF_clonal * c_k)
# so the sampling noise of each site (its depth) is modelled directly. The
# model is fitted by EM for 1..MAX_CLUST clusters and the number of clusters is
# chosen by BIC. A cluster around CCF 1 is the clonal population; clusters at
# lower CCF are subclones.
#
# Usage: Rscript 07_clonality_CCF.R <somatic.vcf.gz> <facets_segments.tsv>
#          <facets_summary.txt> <outdir>
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: Rscript 07_clonality_CCF.R <vcf.gz> <segments.tsv> <facets_summary.txt> <outdir>")
vcf_file <- args[1]; seg_file <- args[2]; summary_file <- args[3]; outdir <- args[4]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

MIN_DEPTH  <- 20      # min. tumor depth (ref + alt) at the site
MIN_ALT    <- 3       # min. alt reads in the tumor
MAX_CLUST  <- 5       # max. number of mixture components tried
DRIVERS <- data.table(
  label = c("TP53 p.Arg213Ter", "TERT promoter C228T", "CDKN2A p.Thr18_Ala19del"),
  chrom = c("chr17", "chr5", "chr9"),
  pos   = c(7674894L, 1295113L, 21974770L))   # CDKN2A: VCF position of the deletion (one base before VEP start)

# ---- purity from the FACETS summary (first row = purity run) ----------------
fsum <- fread(summary_file)
purity <- as.numeric(fsum$purity[1])
cat("Purity used:", purity, "\n")

# ---- tumor allele counts from the VCF --------------------------------------
lines <- readLines(gzfile(vcf_file))
meta  <- lines[startsWith(lines, "##")]
hdr   <- strsplit(sub("^#", "", lines[startsWith(lines, "#CHROM")]), "\t")[[1]]
body  <- lines[!startsWith(lines, "#")]
tumor_name <- sub("^##tumor_sample=", "", grep("^##tumor_sample=", meta, value = TRUE))
if (length(tumor_name) == 0) tumor_name <- grep("2881", hdr[-(1:9)], value = TRUE)[1]
cat("Tumor sample column:", tumor_name, "\n")

f  <- tstrsplit(body, "\t", fixed = TRUE)
dt <- data.table(chrom = f[[1]], pos = as.integer(f[[2]]), ref = f[[4]], alt = f[[5]],
                 filter = f[[7]], format = f[[9]], tumor = f[[match(tumor_name, hdr)]])
ad_idx <- vapply(strsplit(dt$format, ":", fixed = TRUE), function(x) match("AD", x), integer(1))
ad <- mapply(function(s, i) strsplit(s, ":", fixed = TRUE)[[1]][i], dt$tumor, ad_idx)
ad <- strsplit(ad, ",", fixed = TRUE)
dt[, ref_count := as.integer(vapply(ad, `[`, character(1), 1))]
dt[, alt_count := as.integer(vapply(ad, `[`, character(1), 2))]
dt[, depth := ref_count + alt_count]
dt[, VAF := alt_count / depth]
dt[, type := ifelse(nchar(ref) == 1 & nchar(alt) == 1, "SNV", "indel")]
n_all <- nrow(dt)

# ---- copy number of each variant from the FACETS segments -------------------
segs <- fread(seg_file)
segs[, chrom := as.character(chrom)]
segs[, chrom := ifelse(grepl("^chr", chrom), chrom, paste0("chr", chrom))]
segs[chrom == "chr23", chrom := "chrX"]
setnames(segs, c("tcn.em", "lcn.em", "cf.em"), c("tcn", "lcn", "cf"), skip_absent = TRUE)
segs <- segs[, .(chrom, start = as.integer(start), end = as.integer(end), tcn, lcn, cf)]
dt[, `:=`(start = pos, end = pos)]
setkey(segs, chrom, start, end)
dt <- foverlaps(dt, segs, by.x = c("chrom", "start", "end"), type = "within", mult = "first", nomatch = NA)
setnames(dt, c("i.start", "i.end"), c("pos_start", "pos_end"), skip_absent = TRUE)

# ---- CCF --------------------------------------------------------------------
dt[, VAF_clonal := purity / (purity * tcn + 2 * (1 - purity))]
dt[, CCF := VAF * (purity * tcn + 2 * (1 - purity)) / purity]
use <- dt[type == "SNV" & chrom %in% paste0("chr", 1:22) & !is.na(tcn) & tcn > 0 &
            depth >= MIN_DEPTH & alt_count >= MIN_ALT]
cat("Variants in VCF:", n_all, "| SNVs used for clustering:", nrow(use), "\n")

# ---- binomial mixture on read counts ----------------------------------------
# Truncated binomial: only sites with >= MIN_ALT alt reads are kept (and the
# variant caller cannot call sites with very few alt reads either), so the
# likelihood is conditioned on alt >= MIN_ALT. Without this, low-CCF clusters
# lose their weakest sites and their CCF is overestimated.
log_tbinom <- function(a, d, p) {
  dbinom(a, d, p, log = TRUE) - pbinom(MIN_ALT - 1, d, p, lower.tail = FALSE, log.p = TRUE)
}

fit_binom_mixture <- function(a, d, sc, K, n_start = 3, max_iter = 200, tol = 1e-6) {
  best <- NULL
  for (s in seq_len(n_start)) {
    ccf <- if (s == 1) as.numeric(quantile(pmin(a / (d * sc), 1.5), (seq_len(K) - 0.5) / K))
           else sort(runif(K, 0.05, 1.3))
    w <- rep(1 / K, K); ll_old <- -Inf
    for (it in seq_len(max_iter)) {
      lp <- sapply(seq_len(K), function(k) log_tbinom(a, d, pmin(sc * ccf[k], 0.999))) +
            matrix(log(w), length(a), K, byrow = TRUE)
      if (K == 1) lp <- matrix(lp, ncol = 1)
      mx <- apply(lp, 1, max)
      ll <- sum(mx + log(rowSums(exp(lp - mx))))
      r  <- exp(lp - mx); r <- r / rowSums(r)               # responsibilities
      w  <- pmax(colMeans(r), 1e-10)
      ccf <- vapply(seq_len(K), function(k)                  # weighted MLE of each cluster CCF
        optimize(function(c) -sum(r[, k] * log_tbinom(a, d, pmin(sc * c, 0.999))),
                 c(0.01, 1.6), tol = 1e-4)$minimum, numeric(1))
      if (abs(ll - ll_old) < tol * abs(ll)) break
      ll_old <- ll
    }
    if (is.null(best) || ll > best$loglik) best <- list(ccf = ccf, w = w, r = r, loglik = ll, K = K)
  }
  best$bic <- -2 * best$loglik + (2 * K - 1) * log(length(a))
  best
}

set.seed(1)
fits <- lapply(seq_len(MAX_CLUST), function(K)
  fit_binom_mixture(use$alt_count, use$depth, use$VAF_clonal, K))
bic <- data.table(K = seq_len(MAX_CLUST), BIC = vapply(fits, `[[`, numeric(1), "bic"),
                  logLik = vapply(fits, `[[`, numeric(1), "loglik"))
best <- fits[[which.min(bic$BIC)]]
ord  <- order(-best$ccf)                        # cluster 1 = highest CCF
use[, cluster := match(max.col(best$r, ties.method = "first"), ord)]
clusters <- data.table(cluster = seq_along(ord), CCF = round(best$ccf[ord], 2),
                       weight = round(best$w[ord], 2))
clusters <- merge(clusters, use[, .(n_SNVs = .N, median_VAF = round(median(VAF), 3),
                                    median_depth = as.numeric(median(depth))), by = cluster],
                  by = "cluster", all.x = TRUE)
cat("BIC by number of clusters (lower is better):\n"); print(bic)
cat("Clusters chosen by BIC:", best$K, "\n"); print(clusters)
fwrite(bic, file.path(outdir, "binomial_mixture_bic.tsv"), sep = "\t")
fwrite(clusters, file.path(outdir, "ccf_clusters.tsv"), sep = "\t")
fwrite(use[, .(chrom, pos, ref, alt, ref_count, alt_count, depth, VAF, tcn, lcn,
               VAF_clonal, CCF, cluster)], file.path(outdir, "snv_vaf_ccf.tsv"), sep = "\t")

# ---- driver mutations -------------------------------------------------------
drv <- merge(DRIVERS, dt[, .(chrom, pos, ref, alt, type, ref_count, alt_count, depth,
                             VAF, tcn, lcn, VAF_clonal, CCF)],
             by = c("chrom", "pos"), all.x = TRUE)
drv <- merge(drv, use[, .(chrom, pos, cluster)], by = c("chrom", "pos"), all.x = TRUE)
# 95 % interval of the CCF from the binomial uncertainty of the VAF
drv[, CCF_low  := qbeta(0.025, alt_count + 0.5, ref_count + 0.5) / VAF_clonal]
drv[, CCF_high := qbeta(0.975, alt_count + 0.5, ref_count + 0.5) / VAF_clonal]
cat("\nDriver mutations:\n"); print(drv)
fwrite(drv, file.path(outdir, "driver_ccf.tsv"), sep = "\t")

# ---- plots ------------------------------------------------------------------
save_plot <- function(p, name, w = 8, h = 5) {
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
}
clonal_dip <- purity / (purity * 2 + 2 * (1 - purity))
p <- ggplot(use, aes(VAF)) + geom_histogram(binwidth = 0.02, fill = "grey55", colour = "white") +
  geom_vline(xintercept = clonal_dip, linetype = "dashed", colour = "firebrick") +
  annotate("text", x = clonal_dip, y = Inf, vjust = 1.5, hjust = -0.05, size = 3.5,
           label = sprintf("clonal heterozygous, diploid: %.2f", clonal_dip)) +
  labs(title = "Variant allele frequency of somatic SNVs (AD2881)",
       subtitle = sprintf("autosomal SNVs with depth >= %d and >= %d alt reads, n = %d; purity %.2f",
                          MIN_DEPTH, MIN_ALT, nrow(use), purity),
       x = "VAF in the tumor", y = "Number of SNVs") + theme_bw()
save_plot(p, "01_vaf_histogram")

use[, cluster_f := factor(cluster, levels = clusters$cluster,
                          labels = sprintf("cluster %d (CCF %.2f, n = %d)",
                                           clusters$cluster, clusters$CCF, clusters$n_SNVs))]
drv_plot <- drv[!is.na(CCF)][order(CCF)]
drv_plot[, y_lab := max(table(cut(pmin(use$CCF, 1.5), seq(0, 1.5, 0.05)))) * seq(0.98, 0.70, length.out = max(.N, 1))]
p <- ggplot(use, aes(pmin(CCF, 1.5), fill = cluster_f)) +
  geom_histogram(binwidth = 0.05, colour = "white", boundary = 0) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_vline(data = clusters, aes(xintercept = pmin(CCF, 1.5)), colour = "grey20", linetype = "dotted") +
  { if (nrow(drv_plot) > 0) geom_vline(data = drv_plot, aes(xintercept = pmin(CCF, 1.5)),
                                       colour = "black", linewidth = 0.6, inherit.aes = FALSE) } +
  { if (nrow(drv_plot) > 0) geom_label(data = drv_plot, aes(x = pmin(CCF, 1.5), y = y_lab, label = label),
                                       hjust = -0.05, size = 2.8, linewidth = 0, fill = "white",
                                       alpha = 0.8, inherit.aes = FALSE) } +
  labs(title = "Cancer cell fraction of somatic SNVs (AD2881)",
       subtitle = "point CCF per SNV; dotted lines: cluster CCF; values above 1.5 shown at 1.5",
       x = "Cancer cell fraction (CCF)", y = "Number of SNVs", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom", legend.direction = "vertical")
save_plot(p, "02_ccf_clusters", h = 6)

p <- ggplot(use, aes(depth, VAF, colour = cluster_f)) + geom_point(size = 0.8, alpha = 0.6) +
  geom_hline(yintercept = clonal_dip, linetype = "dashed") +
  labs(title = "VAF against tumor depth", x = "Tumor depth (ref + alt reads)", y = "VAF", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom", legend.direction = "vertical")
save_plot(p, "03_vaf_vs_depth", h = 6)

p <- ggplot(bic, aes(K, BIC)) + geom_line() + geom_point() +
  labs(title = "Model choice (binomial mixture, BIC)", x = "Number of clusters", y = "BIC (lower is better)") + theme_bw()
save_plot(p, "04_bic", w = 6, h = 4)
