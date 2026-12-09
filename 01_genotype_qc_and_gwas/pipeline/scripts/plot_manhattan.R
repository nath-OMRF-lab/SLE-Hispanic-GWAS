#!/usr/bin/env Rscript
# scripts/plot_manhattan.R
#
# Stage 9: Manhattan plot. Reads the PLINK --logistic/--linear association
# output, computes the genomic inflation factor (lambda) and its
# sample-size-normalized version (lambda1000), and draws a Manhattan plot
# whose title reports lambda, lambda1000, the number of SNPs tested, and
# the number of cases/controls (read from the final QC'd .fam file).
#
# lambda = median(chisq) / qchisq(0.5, df=1), chisq derived from each SNP's
# p-value. lambda1000 rescales lambda to what it would be for a study of
# 1000 cases and 1000 controls (de Bakker et al. 2008), so inflation is
# comparable across studies of different sizes:
#   lambda1000 = 1 + (lambda - 1) * (1/N_cases + 1/N_controls) / (1/1000 + 1/1000)
# i.e. actual-study "1/N" term over the 1000/1000-study "1/N" term -- NOT
# the other way around. Genomic-control inflation grows with sample size
# for the same true level of stratification/polygenicity, so rescaling a
# study bigger than 1000/1000 down to 1000/1000 should shrink lambda
# toward 1, not push it further away. (Previously had this inverted --
# confirmed by a sanity check: for this dataset, N >> 1000/1000, so the
# old formula was making lambda1000 > lambda, backwards from what
# rescaling to a smaller hypothetical study should ever do.)
#
# Also writes a one-line title file, "<dataset name> (<cases>/<controls>,
# <SNPs>, <lambda>/<lambda1000>)" — the same summary as the plot title,
# in a plain-text form other steps/reports can drop in directly.
#
# Example:
#   Rscript scripts/plot_manhattan.R \
#     --assoc results/gwas/LAMR_3pc.assoc.logistic \
#     --fam results/qc_final/LAMR_3pc.fam \
#     --dataset-name LAMR_3pc --dataset-label "LAMR (3 PC forced)" \
#     --genomewide-sig 5e-8 --suggestive-sig 1e-5 \
#     --point-size 0.6 --width-in 12 --height-in 6 --dpi 300 \
#     --out-png results/manhattan/LAMR_3pc.manhattan.png \
#     --out-stats-json results/manhattan/LAMR_3pc.stats.json \
#     --out-title-txt results/manhattan/LAMR_3pc.title.txt

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
})

parse_args <- function(args) {
  parsed <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      name <- gsub("-", "_", sub("^--", "", key))
      parsed[[name]] <- args[[i + 1]]
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  parsed
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c(
  "assoc", "fam", "dataset_name", "dataset_label", "genomewide_sig", "suggestive_sig",
  "point_size", "width_in", "height_in", "dpi", "out_png", "out_stats_json", "out_title_txt"
)
missing_args <- setdiff(required, names(args))
if (length(missing_args) > 0) {
  stop(paste("Missing required --", paste(missing_args, collapse = ", --"), sep = ""))
}

genomewide_sig <- as.numeric(args$genomewide_sig)
suggestive_sig <- as.numeric(args$suggestive_sig)
point_size <- as.numeric(args$point_size)
width_in <- as.numeric(args$width_in)
height_in <- as.numeric(args$height_in)
dpi <- as.numeric(args$dpi)

dir.create(dirname(args$out_png), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(args$out_stats_json), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(args$out_title_txt), recursive = TRUE, showWarnings = FALSE)

# --- load association results ----------------------------------------------
assoc <- fread(args$assoc)
assoc <- assoc[!is.na(P) & P > 0 & P <= 1]
n_snps <- nrow(assoc)
cat(sprintf("[plot_manhattan] %d SNPs with valid p-values loaded from %s\n", n_snps, args$assoc))

# --- case/control counts from the final QC'd .fam --------------------------
fam <- fread(args$fam, header = FALSE)
pheno <- fam$V6
n_cases <- sum(pheno == 2)
n_controls <- sum(pheno == 1)
cat(sprintf("[plot_manhattan] %d cases, %d controls (from %s)\n", n_cases, n_controls, args$fam))

# --- genomic inflation ------------------------------------------------------
chisq <- qchisq(assoc$P, df = 1, lower.tail = FALSE)
lambda <- median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
lambda1000 <- 1 + (lambda - 1) * (1 / n_cases + 1 / n_controls) / (1 / 1000 + 1 / 1000)
cat(sprintf("[plot_manhattan] lambda = %.4f, lambda1000 = %.4f\n", lambda, lambda1000))

# --- cumulative genome-wide position for plotting ---------------------------
setorder(assoc, CHR, BP)
chr_offsets <- assoc[, .(chr_max = max(BP)), by = CHR][order(CHR)]
chr_offsets[, offset := cumsum(as.numeric(shift(chr_max, fill = 0)))]
assoc <- merge(assoc, chr_offsets[, .(CHR, offset)], by = "CHR")
assoc[, BPcum := BP + offset]

axis_df <- assoc[, .(center = (min(BPcum) + max(BPcum)) / 2), by = CHR][order(CHR)]

n_snps_fmt <- format(n_snps, big.mark = ",")
n_cases_fmt <- format(n_cases, big.mark = ",")
n_controls_fmt <- format(n_controls, big.mark = ",")
plot_title <- sprintf(
  "Manhattan Plot — %s\nλ = %.3f, λ1000 = %.3f | SNPs = %s | Cases = %s, Controls = %s",
  args$dataset_label, lambda, lambda1000, n_snps_fmt, n_cases_fmt, n_controls_fmt
)

p <- ggplot(assoc, aes(x = BPcum, y = -log10(P), color = factor(CHR %% 2))) +
  geom_point(size = point_size, alpha = 0.8) +
  scale_color_manual(values = c("0" = "#4A6FA5", "1" = "#8FA3BF"), guide = "none") +
  scale_x_continuous(labels = axis_df$CHR, breaks = axis_df$center) +
  geom_hline(yintercept = -log10(genomewide_sig), color = "#D64545", linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive_sig), color = "#3B6FA0", linetype = "dashed", linewidth = 0.4) +
  labs(title = plot_title, x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    plot.title = element_text(size = 11, lineheight = 1.2)
  )

ggsave(args$out_png, plot = p, width = width_in, height = height_in, dpi = dpi)
cat(sprintf("[plot_manhattan] wrote %s\n", args$out_png))

stats <- list(
  dataset = args$dataset_label,
  n_snps = n_snps,
  n_cases = n_cases,
  n_controls = n_controls,
  lambda = lambda,
  lambda1000 = lambda1000,
  genomewide_sig = genomewide_sig,
  suggestive_sig = suggestive_sig
)
write_json(stats, args$out_stats_json, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("[plot_manhattan] wrote %s\n", args$out_stats_json))

title_line <- sprintf(
  "%s (%s/%s, %s, %.3f/%.3f)",
  args$dataset_name, n_cases_fmt, n_controls_fmt, n_snps_fmt, lambda, lambda1000
)
writeLines(title_line, args$out_title_txt)
cat(sprintf("[plot_manhattan] wrote %s\n", args$out_title_txt))
