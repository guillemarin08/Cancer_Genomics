#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Comparison of somatic SV calls from DELLY and Manta (AD2881 vs AD2882)
#
# - reads the PASS somatic VCFs of both callers
# - represents every SV by its two breakpoints (chr1:pos1, chr2:pos2) and type
# - calls an SV "shared" when the other caller has an SV on the same
#   chromosomes with both breakpoints within TOL bp (type may differ: Manta
#   writes inversions as BND pairs)
# - adds the genes hit by each SV (VEP output, step 03) and flags known cancer
#   genes (course cancerGeneList.txt)
# - writes summary tables, plots, and the regions to plot with wally (step 05)
#
# Usage: Rscript 04_compare_SV_callers.R <delly.vcf.gz> <manta.vcf.gz>
#          <delly.vep.txt> <manta.vep.txt> <cancerGeneList.txt> <outdir>
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) stop("Usage: Rscript 04_compare_SV_callers.R <delly.vcf.gz> <manta.vcf.gz> <delly.vep.txt> <manta.vep.txt> <cancerGeneList.txt> <outdir>")
delly_vcf <- args[1]; manta_vcf <- args[2]
delly_vep <- args[3]; manta_vep <- args[4]
cancer_file <- args[5]; outdir <- args[6]
plotdir <- file.path(outdir, "plots")
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)

TOL <- 500            # max. breakpoint distance (bp) to call two SVs the same
N_WALLY <- 30         # max. number of SVs to plot with wally
WALLY_FLANK <- 500    # bp shown on each side of a breakpoint
WALLY_MAX_SPAN <- 20000  # SVs shorter than this are shown in one window

MAIN_CHR <- paste0("chr", c(1:22, "X", "Y"))
chr_index <- function(x) { i <- match(x, MAIN_CHR); i[is.na(i)] <- 99; i }

# ---- VCF parsing ------------------------------------------------------------

info_value <- function(info, key) {
  m <- regmatches(info, regexec(paste0("(^|;)", key, "=([^;]*)"), info))
  vapply(m, function(x) if (length(x) == 3) x[3] else NA_character_, character(1))
}

read_sv_vcf <- function(file, caller) {
  lines <- readLines(gzfile(file))
  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) == 0) return(data.table())
  f <- tstrsplit(lines, "\t", fixed = TRUE)
  dt <- data.table(CHROM = f[[1]], POS = as.integer(f[[2]]), ID = f[[3]],
                   ALT = f[[5]], FILTER = f[[7]], INFO = f[[8]])
  dt[, SVTYPE := info_value(INFO, "SVTYPE")]
  dt[, END    := as.integer(info_value(INFO, "END"))]
  dt[, CHR2   := info_value(INFO, "CHR2")]
  dt[, POS2   := as.integer(info_value(INFO, "POS2"))]
  dt[, SVLEN  := abs(as.numeric(info_value(INFO, "SVLEN")))]
  dt[, MATEID := info_value(INFO, "MATEID")]
  # breakend partner from the ALT bracket notation (e.g. N[chr5:1234[)
  alt_m <- regmatches(dt$ALT, regexec("[\\[\\]]([^:\\[\\]]+):(\\d+)[\\[\\]]", dt$ALT, perl = TRUE))
  dt[, ALT_CHR := vapply(alt_m, function(x) if (length(x) == 3) x[2] else NA_character_, character(1))]
  dt[, ALT_POS := vapply(alt_m, function(x) if (length(x) == 3) as.integer(x[3]) else NA_integer_, integer(1))]

  dt[, `:=`(chr1 = CHROM, pos1 = POS)]
  dt[, chr2 := fifelse(SVTYPE == "BND", fcoalesce(ALT_CHR, CHR2), CHROM)]
  dt[, pos2 := fifelse(SVTYPE == "BND", fcoalesce(ALT_POS, POS2), fcoalesce(END, POS))]

  # Manta writes both mates of a breakend: keep one record per event
  if (any(!is.na(dt$MATEID))) {
    dt[, event := ifelse(is.na(MATEID), ID, pmin(ID, MATEID))]
    dt <- dt[!duplicated(event)]
  } else dt[, event := ID]

  # breakpoint order: lower chromosome / position first
  swap <- with(dt, chr_index(chr2) < chr_index(chr1) |
                 (chr1 == chr2 & pos2 < pos1))
  dt[swap, `:=`(chr1 = chr2, pos1 = pos2, chr2 = chr1, pos2 = pos1)]

  dt[, TYPE := ifelse(SVTYPE == "BND" & chr1 != chr2, "TRA (inter-chr.)",
               ifelse(SVTYPE == "BND", "BND (intra-chr.)", SVTYPE))]
  dt[, SIZE := fifelse(chr1 == chr2 & SVTYPE %in% c("DEL", "DUP", "INV"),
                       as.numeric(pos2 - pos1), SVLEN)]
  dt[, caller := caller]
  dt[, .(caller, event, ID, MATEID, TYPE, SVTYPE, chr1, pos1, chr2, pos2, SIZE)]
}

# ---- matching between callers -----------------------------------------------

# Same event = same chromosomes and both breakpoints within TOL bp. The type
# is not required to match: Manta 1.6 writes inversions (and some other
# rearrangements) as pairs of breakends (BND), where DELLY writes INV/DEL/DUP.
# Insertions have no second breakpoint and must be insertions in both.
match_calls <- function(a, b) {
  vapply(seq_len(nrow(a)), function(i) {
    x <- a[i]
    hit <- b[chr1 == x$chr1 & chr2 == x$chr2 &
               abs(pos1 - x$pos1) <= TOL &
               ((x$SVTYPE == "INS" & SVTYPE == "INS") |
                (x$SVTYPE != "INS" & SVTYPE != "INS" & abs(pos2 - x$pos2) <= TOL))]
    if (nrow(hit) == 0) NA_character_ else hit$event[1]
  }, character(1))
}

# ---- genes from VEP ---------------------------------------------------------

read_vep_genes <- function(file) {
  lines <- readLines(file)
  lines <- lines[!startsWith(lines, "##")]
  header <- strsplit(sub("^#", "", lines[1]), "\t")[[1]]
  if (length(lines) < 2) return(data.table(ID = character(), SYMBOL = character()))
  f <- tstrsplit(lines[-1], "\t", fixed = TRUE)
  dt <- setnames(as.data.table(f), header)
  sym <- regmatches(dt$Extra, regexec("(^|;)SYMBOL=([^;]*)", dt$Extra))
  dt[, SYMBOL := vapply(sym, function(x) if (length(x) == 3) x[3] else NA_character_, character(1))]
  unique(dt[!is.na(SYMBOL), .(ID = Uploaded_variation, SYMBOL)])
}

genes_for <- function(dt, vep) {
  vapply(seq_len(nrow(dt)), function(i) {
    ids <- na.omit(c(dt$ID[i], dt$MATEID[i]))
    g <- sort(unique(vep[ID %in% ids, SYMBOL]))
    if (length(g) == 0) "" else paste(g, collapse = ",")
  }, character(1))
}

read_cancer_genes <- function(file) {
  cg <- fread(file, sep = "\t", header = TRUE, quote = "", colClasses = "character")
  col <- grep("hugo|symbol|gene", names(cg), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(col)) col <- names(cg)[1]
  unique(cg[[col]])
}

# ---- main -------------------------------------------------------------------

delly <- read_sv_vcf(delly_vcf, "DELLY")
manta <- read_sv_vcf(manta_vcf, "Manta")
delly[, match_other := match_calls(delly, manta)]
manta[, match_other := match_calls(manta, delly)]

cancer_genes <- read_cancer_genes(cancer_file)
add_genes <- function(dt, vep_file) {
  dt <- copy(dt)
  vep <- if (file.exists(vep_file)) read_vep_genes(vep_file) else data.table(ID = character(), SYMBOL = character())
  dt[, GENES := genes_for(dt, vep)]
  dt[, N_GENES := ifelse(GENES == "", 0L, lengths(strsplit(GENES, ",")))]
  dt[, CANCER_GENES := vapply(strsplit(GENES, ","), function(g)
    paste(intersect(g, cancer_genes), collapse = ","), character(1))]
  dt
}
delly <- add_genes(delly, delly_vep)
manta <- add_genes(manta, manta_vep)
all_sv <- rbind(delly, manta)
all_sv[, SHARED := !is.na(match_other)]

# Summary per caller and type
counts <- dcast(all_sv[, .N, by = .(caller, TYPE, SHARED)],
                caller + TYPE ~ SHARED, value.var = "N", fill = 0)
setnames(counts, c("FALSE", "TRUE"), c("caller_specific", "shared"), skip_absent = TRUE)
counts[, total := rowSums(.SD), .SDcols = intersect(c("caller_specific", "shared"), names(counts))]
fwrite(counts, file.path(outdir, "sv_counts_by_caller_and_type.tsv"), sep = "\t")
fwrite(all_sv[order(caller, chr_index(chr1), pos1)],
       file.path(outdir, "sv_all_calls.tsv"), sep = "\t")

# Shared SVs (one row per DELLY call with its Manta match)
shared <- merge(delly[!is.na(match_other)],
                manta[, .(event, manta_pos1 = pos1, manta_pos2 = pos2, manta_genes = GENES)],
                by.x = "match_other", by.y = "event")
shared[, ALL_GENES := vapply(seq_len(.N), function(i) {
  g <- c(strsplit(GENES[i], ",")[[1]], strsplit(manta_genes[i], ",")[[1]])
  paste(sort(unique(g[g != ""])), collapse = ",")
}, character(1))]
shared[, CANCER_GENES := vapply(strsplit(ALL_GENES, ","), function(g) paste(intersect(g, cancer_genes), collapse = ","), character(1))]
fwrite(shared[order(-(CANCER_GENES != ""), -SIZE)],
       file.path(outdir, "sv_shared_DELLY_Manta.tsv"), sep = "\t")

# ---- plots ------------------------------------------------------------------
save_plot <- function(p, name, w = 8, h = 5) {
  ggsave(file.path(plotdir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(plotdir, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
}
p <- ggplot(all_sv, aes(TYPE, fill = ifelse(SHARED, "found by both callers", "caller-specific"))) +
  geom_bar() + facet_wrap(~caller) + coord_flip() +
  labs(title = "Somatic PASS SVs by type", x = NULL, y = "Number of SVs", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
save_plot(p, "01_sv_types_by_caller")

sized <- all_sv[!is.na(SIZE) & SIZE > 0]
if (nrow(sized) > 0) {
  p <- ggplot(sized, aes(SIZE, fill = caller)) +
    geom_histogram(bins = 40, position = "identity", alpha = 0.5) +
    scale_x_log10() + facet_wrap(~TYPE, scales = "free_y") +
    labs(title = "SV size distribution", x = "Size (bp, log scale)", y = "Number of SVs") + theme_bw()
  save_plot(p, "02_sv_size_distribution", w = 10)
}

chr_counts <- rbind(all_sv[, .(caller, chr = chr1)], all_sv[chr1 != chr2, .(caller, chr = chr2)])
chr_counts <- chr_counts[chr %in% MAIN_CHR, .N, by = .(caller, chr)]
chr_counts[, chr := factor(chr, levels = MAIN_CHR)]
p <- ggplot(chr_counts, aes(chr, N, fill = caller)) + geom_col(position = "dodge") +
  labs(title = "SV breakpoints per chromosome", x = NULL, y = "Number of breakpoints") +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
save_plot(p, "03_sv_breakpoints_per_chromosome", w = 10)

# ---- regions for wally (step 05) --------------------------------------------
# every somatic PASS SV (shared SVs once, with the DELLY coordinates), shared
# SVs first, then SVs hitting a known cancer gene
cand <- rbind(
  shared[, .(source = "shared", TYPE, chr1, pos1, chr2, pos2, SIZE, CANCER_GENES, GENES = ALL_GENES)],
  delly[is.na(match_other), .(source = "DELLY only", TYPE, chr1, pos1, chr2, pos2, SIZE, CANCER_GENES, GENES)],
  manta[is.na(match_other), .(source = "Manta only", TYPE, chr1, pos1, chr2, pos2, SIZE, CANCER_GENES, GENES)])
cand <- cand[order(source != "shared", -(CANCER_GENES != ""), chr_index(chr1), pos1)]
cand <- head(cand, N_WALLY)
if (nrow(cand) > 0) {
  cand[, plot_id := sprintf("SV%02d_%s", .I, gsub("[^A-Za-z]", "", TYPE))]
  cand[, one_window := chr1 == chr2 & !is.na(pos2) & (pos2 - pos1) < WALLY_MAX_SPAN]
  cand[, region := ifelse(one_window,
    sprintf("%s:%d-%d", chr1, pmax(1, pos1 - WALLY_FLANK), pos2 + WALLY_FLANK),
    sprintf("%s:%d-%d,%s:%d-%d", chr1, pmax(1, pos1 - WALLY_FLANK), pos1 + WALLY_FLANK,
            chr2, pmax(1, pos2 - WALLY_FLANK), pos2 + WALLY_FLANK))]
  cand[, n_windows := ifelse(one_window, 1L, 2L)]
}
fwrite(cand, file.path(outdir, "wally_regions.tsv"), sep = "\t")

print(counts)
cat("\nShared SVs:", nrow(shared), "\n")
cat("Shared SVs hitting a known cancer gene:", shared[CANCER_GENES != "", .N], "\n")
if (nrow(cand) > 0) print(cand[, .(plot_id, source, TYPE, region, CANCER_GENES)])