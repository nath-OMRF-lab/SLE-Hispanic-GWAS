#!/usr/bin/env Rscript
# target_summary.R — Aggregate one target's per-(method,base) .summary files
# (PRSice's own evaluate_prs.R pass, or evaluate_prs.R's output for
# PRS-CS/PRS-CSx/LDpred2 — see rules/02_target_summary.smk) into a single
# comparison table (training data / method / AUC 95% CI / R2 95% CI) plus
# two bar plots (R2 and AUC, each with error bars) across every method x
# base combination.

suppressMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
})

option_list <- list(
  make_option("--target",      type = "character"),
  make_option("--manifest",    type = "character"),   # TSV: method, base, summary
  make_option("--out-table",   type = "character", dest = "out_table"),
  make_option("--out-plot",    type = "character", dest = "out_plot"),      # R2 comparison
  make_option("--out-plot-auc", type = "character", dest = "out_plot_auc"), # AUC comparison
  make_option("--done",        type = "character")
)
argv <- parse_args(OptionParser(option_list = option_list))

manifest <- fread(argv$manifest, data.table = FALSE)
if (nrow(manifest) == 0) {
  stop(sprintf("Manifest '%s' has no rows for target '%s'", argv$manifest, argv$target))
}

# Candidate columns present in a .summary file — every method now goes
# through evaluate_prs.R (PRSice included, via its own evaluated.summary —
# see rules/01_run_prsice.smk), so this schema is uniform across methods.
candidate_cols <- c(
  "Phenotype", "Threshold",
  "AUC", "AUC.Lower", "AUC.Upper",
  "PRS.R2", "PRS.R2.Lower", "PRS.R2.Upper",
  "PRS.R2.adj", "PRS.R2.adj.Lower", "PRS.R2.adj.Upper",
  "Full.R2", "Null.R2", "Prevalence", "Coefficient", "Standard.Error",
  "P", "Num_SNP"
)

rows <- list()
missing_runs <- character(0)

for (i in seq_len(nrow(manifest))) {
  method <- manifest$method[i]
  base   <- manifest$base[i]
  path   <- manifest$summary[i]
  key    <- paste(method, base, sep = ":")
  if (!file.exists(path)) {
    missing_runs <- c(missing_runs, key)
    next
  }
  dt <- fread(path, data.table = FALSE)
  present <- intersect(candidate_cols, colnames(dt))
  dt <- dt[, present, drop = FALSE]
  dt$method <- method
  dt$base <- base   # training data (base GWAS) name
  rows[[key]] <- dt
}

if (length(missing_runs) > 0) {
  warning(sprintf("Missing .summary for method:base runs: %s", paste(missing_runs, collapse = ", ")))
}

if (length(rows) == 0) {
  stop(sprintf("No .summary files found for target '%s' (manifest: %s)", argv$target, argv$manifest))
}

combined <- rbindlist(rows, fill = TRUE)
combined <- combined[order(-combined$PRS.R2), ]
# Put method/target/training-data identity columns first for readability.
# Target is repeated deliberately so tables remain self-describing when
# copied out of the per-target report or concatenated downstream.
combined$Target <- argv$target
method_labels <- c(prsice = "PRSice", prscs = "PRS-CS", prscsx = "PRS-CSx", ldpred2 = "LDpred2")
combined$method <- unname(method_labels[combined$method])
lead_cols <- intersect(c("method", "Target", "base", "AUC", "AUC.Lower", "AUC.Upper",
                          "PRS.R2", "PRS.R2.Lower", "PRS.R2.Upper"), colnames(combined))
combined <- combined[, c(lead_cols, setdiff(colnames(combined), lead_cols)), with = FALSE]
setnames(combined, "base", "Training_Data", skip_absent = TRUE)
setnames(combined, "method", "Method", skip_absent = TRUE)

dir.create(dirname(argv$out_table), recursive = TRUE, showWarnings = FALSE)
fwrite(combined, argv$out_table, sep = "\t")
cat(sprintf("[target_summary] Wrote comparison table: %s (%d method x base runs)\n", argv$out_table, nrow(combined)))

# ------------------------------------------------------------------ #
# Bar plot 1: best-fit R2 (with 95% CI error bars) per (method, training
# data), coloured by method.
# ------------------------------------------------------------------ #
plot_df <- combined
plot_df$label <- paste0(plot_df$Training_Data, " (", plot_df$Method, ")")
plot_df <- plot_df[order(plot_df$PRS.R2), ]
plot_df$label <- factor(plot_df$label, levels = plot_df$label)

p_r2 <- ggplot(plot_df, aes(x = label, y = PRS.R2, fill = Method)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = PRS.R2.Lower, ymax = PRS.R2.Upper), width = 0.25) +
  geom_text(aes(y = pmax(PRS.R2.Upper, PRS.R2, na.rm = TRUE),
                label = sprintf("R2=%.4f\nP=%.2g\nN_SNP=%s", PRS.R2, P, format(Num_SNP, big.mark = ","))),
            hjust = -0.05, size = 3.2) +
  coord_flip(clip = "off") +
  labs(
    title = sprintf("PRS performance for target: %s", argv$target),
    subtitle = "Best-fit PRS.R2 with 95% bootstrap CI, by training data (base GWAS) x method",
    x = "Training data (method)", y = expression("Best-fit PRS " * R^2), fill = "Method"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.margin = margin(10, 90, 10, 10), panel.grid.minor = element_blank()) +
  expand_limits(y = max(plot_df$PRS.R2.Upper, plot_df$PRS.R2, na.rm = TRUE) * 1.2)

dir.create(dirname(argv$out_plot), recursive = TRUE, showWarnings = FALSE)
ggsave(argv$out_plot, plot = p_r2, width = 9.5, height = max(3, 0.5 * nrow(plot_df) + 1.5), dpi = 150)
cat(sprintf("[target_summary] Wrote R2 comparison plot: %s\n", argv$out_plot))

# ------------------------------------------------------------------ #
# Bar plot 2: AUC (with 95% CI error bars) per (method, training data) —
# binary traits only; skipped (with a warning) if AUC is entirely NA
# (quantitative target).
# ------------------------------------------------------------------ #
if (!is.null(argv$out_plot_auc)) {
  if (all(is.na(plot_df$AUC))) {
    # Still write the declared output (Snakemake requires it to exist) —
    # a placeholder rather than a real comparison, since AUC only applies
    # to binary traits (see evaluate_prs.R).
    warning(sprintf("AUC is NA for every run of target '%s' (quantitative trait?) — writing placeholder AUC plot", argv$target))
    p_placeholder <- ggplot() +
      annotate("text", x = 0, y = 0, label = "AUC not applicable (quantitative trait)", size = 5) +
      theme_void()
    dir.create(dirname(argv$out_plot_auc), recursive = TRUE, showWarnings = FALSE)
    ggsave(argv$out_plot_auc, plot = p_placeholder, width = 6, height = 2, dpi = 150)
  } else {
    auc_df <- plot_df[order(plot_df$AUC), ]
    auc_df$label <- factor(auc_df$label, levels = auc_df$label)

    p_auc <- ggplot(auc_df, aes(x = label, y = AUC, fill = Method)) +
      geom_col(width = 0.7) +
      geom_errorbar(aes(ymin = AUC.Lower, ymax = AUC.Upper), width = 0.25) +
      geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
      geom_text(aes(y = pmax(AUC.Upper, AUC, na.rm = TRUE),
                    label = sprintf("AUC=%.3f", AUC)),
                hjust = -0.05, size = 3.2) +
      coord_flip(clip = "off", ylim = c(0, 1)) +
      labs(
        title = sprintf("PRS discrimination (AUC) for target: %s", argv$target),
        subtitle = "AUC with 95% DeLong CI, by training data (base GWAS) x method",
        x = "Training data (method)", y = "AUC", fill = "Method"
      ) +
      theme_minimal(base_size = 13) +
      theme(plot.margin = margin(10, 90, 10, 10), panel.grid.minor = element_blank())

    dir.create(dirname(argv$out_plot_auc), recursive = TRUE, showWarnings = FALSE)
    ggsave(argv$out_plot_auc, plot = p_auc, width = 9.5, height = max(3, 0.5 * nrow(auc_df) + 1.5), dpi = 150)
    cat(sprintf("[target_summary] Wrote AUC comparison plot: %s\n", argv$out_plot_auc))
  }
}

# ------------------------------------------------------------------ #
# Done file
# ------------------------------------------------------------------ #
done_lines <- c(
  sprintf("DONE: target_summary for %s", argv$target),
  sprintf("Timestamp: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
  sprintf("Methods x bases: %s", paste(paste(manifest$method, manifest$base, sep = ":"), collapse = ", ")),
  sprintf("Table: %s", argv$out_table),
  sprintf("R2 plot: %s", argv$out_plot)
)
if (!is.null(argv$out_plot_auc)) done_lines <- c(done_lines, sprintf("AUC plot: %s", argv$out_plot_auc))
writeLines(done_lines, argv$done)
cat(sprintf("[target_summary] Completed: %s\n", argv$target))
