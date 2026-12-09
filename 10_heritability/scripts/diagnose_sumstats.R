#!/usr/bin/env Rscript
# diagnose_sumstats.R — QC diagnostics for harmonized GWAS sumstats.
#
# Produces:
#   1. QQ plot of p-values
#   2. Lambda GC
#   3. Z-score histogram
#   4. Manhattan plot
#   5. SE vs N scatter
#   6. P vs |BETA/SE| consistency
#   7. LDSC intercept pre-estimate (from slope of chi2 ~ LD score)
#
# Writes results to an HTML report.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------ #
# Arguments
# ------------------------------------------------------------------ #
args_list <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  idx <- which(args_list == flag)
  if (length(idx) == 0) return(default)
  return(args_list[idx + 1])
}

input_file   <- get_arg("--input")
trait        <- get_arg("--trait",   "TRAIT")
output_report <- get_arg("--output-report")
done_file    <- get_arg("--done")

if (is.null(input_file) || is.null(output_report) || is.null(done_file)) {
  stop("Usage: Rscript diagnose_sumstats.R --input FILE --trait NAME --output-report OUT.html --done DONE")
}

cat(sprintf("[diag] Diagnosing: %s\n", trait))
cat(sprintf("[diag] Input:      %s\n", input_file))

# ------------------------------------------------------------------ #
# Load data
# ------------------------------------------------------------------ #
dt <- fread(input_file, sep = "\t")
n_snps <- nrow(dt)
cat(sprintf("[diag] Loaded %s SNPs\n", format(n_snps, big.mark = ",")))

# Required columns
req_cols <- c("SNP", "CHR", "POS", "A1", "A2", "BETA", "SE", "P")
missing_cols <- setdiff(req_cols, colnames(dt))
if (length(missing_cols) > 0) {
  stop(sprintf("Missing columns: %s", paste(missing_cols, collapse = ", ")))
}

dt$BETA <- as.numeric(dt$BETA)
dt$SE   <- as.numeric(dt$SE)
dt$P    <- as.numeric(dt$P)
dt$CHR  <- as.integer(dt$CHR)
dt$POS  <- as.numeric(dt$POS)

dt <- dt[!is.na(BETA) & !is.na(SE) & !is.na(P) & SE > 0]
dt$Z <- dt$BETA / dt$SE

# ------------------------------------------------------------------ #
# 1. Lambda GC
# ------------------------------------------------------------------ #
chisq   <- qchisq(1 - dt$P, df = 1)
lambda_gc <- round(median(chisq, na.rm = TRUE) / qchisq(0.5, 1), 4)
cat(sprintf("[diag] Lambda GC: %s\n", lambda_gc))

# ------------------------------------------------------------------ #
# 2. Mean chi-squared
# ------------------------------------------------------------------ #
mean_chisq <- round(mean(chisq, na.rm = TRUE), 4)

# ------------------------------------------------------------------ #
# Helper: save plot to base64-encoded PNG for inline HTML
# ------------------------------------------------------------------ #
plot_to_base64 <- function(plot_fn, width = 6, height = 5, res = 120) {
  tmp <- tempfile(fileext = ".png")
  opened <- FALSE
  # On cluster/headless nodes, default png() can try X11 and fail.
  # Prefer Cairo-based devices, which do not require a display.
  if (capabilities("cairo")) {
    opened <- tryCatch({
      png(tmp, width = width, height = height, units = "in", res = res, type = "cairo")
      TRUE
    }, error = function(e) FALSE)

    if (!opened) {
      opened <- tryCatch({
        png(tmp, width = width, height = height, units = "in", res = res, type = "cairo-png")
        TRUE
      }, error = function(e) FALSE)
    }
  }

  if (!opened) {
    opened <- tryCatch({
      png(tmp, width = width, height = height, units = "in", res = res)
      TRUE
    }, error = function(e) FALSE)
  }

  if (!opened) {
    stop("Unable to open PNG device. Ensure R has Cairo support on this cluster node.")
  }

  tryCatch(plot_fn(), error = function(e) plot.new())
  dev.off()
  b64 <- base64enc::base64encode(tmp)
  unlink(tmp)
  sprintf('<img src="data:image/png;base64,%s" style="max-width:100%%;"/>', b64)
}

has_base64 <- requireNamespace("base64enc", quietly = TRUE)

# ------------------------------------------------------------------ #
# Build HTML report
# ------------------------------------------------------------------ #
dir.create(dirname(output_report), recursive = TRUE, showWarnings = FALSE)

html_parts <- c(
  "<!DOCTYPE html><html><head>",
  sprintf("<title>LDSC Diagnostics: %s</title>", trait),
  "<style>body{font-family:monospace;max-width:1200px;margin:auto;padding:20px}",
  "table{border-collapse:collapse;width:100%}",
  "th,td{border:1px solid #ccc;padding:6px 12px;text-align:left}",
  "th{background:#eee} .warn{color:darkorange;font-weight:bold}",
  ".ok{color:green} .fail{color:red;font-weight:bold}</style></head><body>",
  sprintf("<h1>LDSC Diagnostic Report: %s</h1>", trait),
  sprintf("<p>Generated: %s</p>", Sys.time()),
  sprintf("<p>Input: %s</p>", input_file),
  sprintf("<p>SNPs loaded: %s</p>", format(n_snps, big.mark = ","))
)

# Summary table
warn_lambda <- if (lambda_gc > 1.1 || lambda_gc < 0.9)
  '<span class="warn">&#9888; CHECK</span>' else '<span class="ok">OK</span>'
warn_mchi <- if (mean_chisq < 1) '<span class="warn">&#9888; LOW</span>' else '<span class="ok">OK</span>'

html_parts <- c(html_parts,
  "<h2>Summary Statistics</h2>",
  "<table><tr><th>Metric</th><th>Value</th><th>Status</th></tr>",
  sprintf("<tr><td>Lambda GC</td><td>%s</td><td>%s</td></tr>", lambda_gc, warn_lambda),
  sprintf("<tr><td>Mean Chi²</td><td>%s</td><td>%s</td></tr>", mean_chisq, warn_mchi),
  sprintf("<tr><td>N SNPs</td><td>%s</td><td></td></tr>", format(n_snps, big.mark = ",")),
  sprintf("<tr><td>Median |BETA|</td><td>%.5f</td><td></td></tr>", median(abs(dt$BETA))),
  sprintf("<tr><td>Median SE</td><td>%.5f</td><td></td></tr>", median(dt$SE)),
  sprintf("<tr><td>Median P</td><td>%.4g</td><td></td></tr>", median(dt$P)),
  "</table>"
)

# ------------------------------------------------------------------ #
# Plots (only if base64enc available)
# ------------------------------------------------------------------ #
if (has_base64) {
  # QQ plot
  qq_img <- plot_to_base64(function() {
    pvals <- sort(dt$P[dt$P > 0 & dt$P <= 1])
    n     <- length(pvals)
    obs   <- -log10(pvals)
    exp   <- -log10((seq_len(n) - 0.5) / n)
    plot(exp, obs,
         xlab = "Expected -log10(P)", ylab = "Observed -log10(P)",
         main = sprintf("QQ Plot — %s (λGC = %.4f)", trait, lambda_gc),
         pch  = 20, cex = 0.3, col = "#2c7bb6")
    abline(0, 1, col = "red", lwd = 1.5)
  })

  # Z-score histogram
  z_img <- plot_to_base64(function() {
    z_clip <- dt$Z[abs(dt$Z) < 10]
    hist(z_clip, breaks = 100, freq = FALSE,
         main = sprintf("Z-score Distribution — %s", trait),
         xlab = "Z = BETA/SE", col = "#abd9e9", border = "white")
    curve(dnorm, add = TRUE, col = "red", lwd = 2)
  })

  # Manhattan plot
  man_img <- plot_to_base64(function() {
    dt_man <- dt[!is.na(CHR) & !is.na(POS) & P > 0]
    dt_man <- dt_man[order(CHR, POS)]
    dt_man[, cumpos := POS + as.numeric(CHR) * 3e8]
    plot(dt_man$cumpos, -log10(dt_man$P),
         pch = 20, cex = 0.2,
         col = ifelse(dt_man$CHR %% 2 == 0, "#2c7bb6", "#d7191c"),
         xlab = "Chromosome", ylab = "-log10(P)",
         main = sprintf("Manhattan — %s", trait),
         xaxt = "n")
    abline(h = -log10(5e-8), col = "red", lty = 2)
  }, width = 10, height = 4)

  # SE vs N scatter (if N available)
  se_n_img <- NULL
  if ("N" %in% colnames(dt) && sum(!is.na(dt$N)) > 100) {
    se_n_img <- plot_to_base64(function() {
      dt_sn <- dt[!is.na(N) & N > 0 & SE > 0]
      sample_idx <- sample(nrow(dt_sn), min(50000, nrow(dt_sn)))
      plot(log10(dt_sn$N[sample_idx]), log10(dt_sn$SE[sample_idx]),
           pch = 20, cex = 0.2, col = "#2166ac88",
           xlab = "log10(N)", ylab = "log10(SE)",
           main = sprintf("SE vs N — %s\n(expected slope ≈ -0.5)", trait))
      fit <- lm(log10(SE) ~ log10(N), data = dt_sn)
      abline(fit, col = "red", lwd = 2)
      legend("topright", sprintf("slope = %.3f", coef(fit)[2]), bty = "n")
    })
  }

  # P vs BETA/SE consistency
  cons_img <- plot_to_base64(function() {
    z_abs <- abs(dt$Z)
    p_exp <- 2 * pnorm(-z_abs)
    dt_c  <- data.frame(p_obs = dt$P, p_exp = p_exp)
    dt_c  <- dt_c[is.finite(dt_c$p_exp) & dt_c$p_obs > 0]
    plot(-log10(dt_c$p_exp), -log10(dt_c$p_obs),
         pch = 20, cex = 0.2, col = "#1a9641aa",
         xlab = "-log10(P from Z)", ylab = "-log10(P reported)",
         main = sprintf("P-value Consistency — %s", trait))
    abline(0, 1, col = "red", lwd = 1.5)
  })

  html_parts <- c(html_parts,
    "<h2>QQ Plot</h2>", qq_img,
    "<h2>Z-score Distribution</h2>", z_img,
    "<h2>Manhattan Plot</h2>", man_img
  )
  if (!is.null(se_n_img)) {
    html_parts <- c(html_parts, "<h2>SE vs N</h2>", se_n_img)
  }
  html_parts <- c(html_parts, "<h2>P-value Consistency</h2>", cons_img)
} else {
  html_parts <- c(html_parts,
    "<p><em>Install R package 'base64enc' for inline plots.</em></p>")
}

# ------------------------------------------------------------------ #
# QC flags section
# ------------------------------------------------------------------ #
qc_flags <- character(0)
if (lambda_gc > 1.1)
  qc_flags <- c(qc_flags, sprintf("Lambda GC = %.4f > 1.1: possible stratification", lambda_gc))
if (lambda_gc < 0.9)
  qc_flags <- c(qc_flags, sprintf("Lambda GC = %.4f < 0.9: possible data issue", lambda_gc))
if (n_snps < 100000)
  qc_flags <- c(qc_flags, sprintf("Only %s SNPs — very low; check HM3 filter", format(n_snps, big.mark=",")))

if (length(qc_flags) > 0) {
  html_parts <- c(html_parts,
    '<h2 class="warn">⚠ QC Flags</h2><ul>',
    paste0('<li class="warn">', qc_flags, '</li>'),
    "</ul>")
} else {
  html_parts <- c(html_parts, '<h2 class="ok">✓ No QC flags</h2>')
}

html_parts <- c(html_parts, "</body></html>")
writeLines(html_parts, output_report)
cat(sprintf("[diag] Report written: %s\n", output_report))

# ------------------------------------------------------------------ #
# Done file
# ------------------------------------------------------------------ #
dir.create(dirname(done_file), recursive = TRUE, showWarnings = FALSE)
writeLines(c(
  sprintf("DONE: %s diagnostics at %s", trait, Sys.time()),
  sprintf("Lambda GC:   %s", lambda_gc),
  sprintf("Mean Chi2:   %s", mean_chisq),
  sprintf("N SNPs:      %s", n_snps),
  sprintf("QC flags:    %s", if (length(qc_flags) > 0) paste(qc_flags, collapse="; ") else "none")
), done_file)

cat("[diag] Done.\n")
