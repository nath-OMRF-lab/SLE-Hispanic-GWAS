#!/usr/bin/env Rscript
# final_report.R — Build the final Excel report across ALL targets: an
# overview sheet (full target x method x training-data results table +
# omnibus R2 and AUC plots) and one sheet per target (its own table + both
# comparison plots embedded as images).

suppressMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(openxlsx)
})

option_list <- list(
  make_option("--targets",     type = "character"),   # comma-separated
  make_option("--summary-dir", type = "character", dest = "summary_dir"),
  make_option("--out-xlsx",    type = "character", dest = "out_xlsx"),
  make_option("--done",        type = "character")
)
argv <- parse_args(OptionParser(option_list = option_list))

targets <- strsplit(argv$targets, ",")[[1]]
targets <- targets[nzchar(targets)]
if (length(targets) == 0) stop("No targets provided")

# ------------------------------------------------------------------ #
# Load every target's summary table (columns: Training_Data, Method, AUC,
# AUC.Lower, AUC.Upper, PRS.R2, PRS.R2.Lower, PRS.R2.Upper, ... — see
# scripts/target_summary.R)
# ------------------------------------------------------------------ #
all_tables <- list()
for (tgt in targets) {
  path <- file.path(argv$summary_dir, paste0(tgt, ".summary_table.tsv"))
  if (!file.exists(path)) {
    warning(sprintf("Missing summary table for target '%s': %s", tgt, path))
    next
  }
  dt <- fread(path, data.table = FALSE)
  # the summary table already has 'Target'; openxlsx tables reject 'Target' + 'target' (names compared
  # case-insensitively), so drop the copy (2026-10-20)
  dt$Target <- NULL
  dt$target <- tgt
  all_tables[[tgt]] <- dt
}
if (length(all_tables) == 0) stop("No target summary tables found — nothing to report")

master <- as.data.frame(rbindlist(all_tables, fill = TRUE))
master <- master[order(master$target, -master$PRS.R2), ]
# Put target/method/training-data/AUC/R2 identifying columns first
lead_cols <- intersect(c("target", "Method", "Training_Data",
                          "AUC", "AUC.Lower", "AUC.Upper",
                          "PRS.R2", "PRS.R2.Lower", "PRS.R2.Upper",
                          "P", "Coefficient", "Standard.Error", "Num_SNP", "Threshold", "Prevalence"),
                        colnames(master))
other_cols <- setdiff(colnames(master), lead_cols)
master <- master[, c(lead_cols, other_cols)]

# ------------------------------------------------------------------ #
# Shared helper: an omnibus bar chart (one metric, with 95% CI error bars),
# every target x method x training-data result, faceted by target and
# coloured by method — a single flat bar chart got unreadable once every
# target picked up to 4 methods' worth of rows.
# ------------------------------------------------------------------ #
make_omnibus_plot <- function(df, metric, lower_col, upper_col, title, ylab, hline = NA) {
  df <- df[!is.na(df[[metric]]), ]
  if (nrow(df) == 0) return(NULL)
  df$label <- paste0(df$Training_Data, " (", df$Method, ")")
  df <- df[order(df$target, df[[metric]]), ]
  df$label <- factor(df$label, levels = unique(df$label))

  p <- ggplot(df, aes(x = label, y = .data[[metric]], fill = Method)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = .data[[lower_col]], ymax = .data[[upper_col]]), width = 0.25) +
    coord_flip() +
    facet_wrap(~target, scales = "free_y") +
    labs(title = title, subtitle = "Faceted by target, 95% CI error bars",
         x = "Training data (method)", y = ylab, fill = "Method") +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank())
  if (!is.na(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")

  n_targets <- length(unique(df$target))
  list(
    plot = p,
    width = 6 * min(n_targets, 3),
    height = max(3, 0.5 * (nrow(df) / n_targets) + 1.5) * ceiling(n_targets / 3)
  )
}

omnibus_r2_path  <- file.path(dirname(argv$out_xlsx), "omnibus_comparison_r2.png")
omnibus_auc_path <- file.path(dirname(argv$out_xlsx), "omnibus_comparison_auc.png")
dir.create(dirname(omnibus_r2_path), recursive = TRUE, showWarnings = FALSE)

r2_omnibus <- make_omnibus_plot(
  master, "PRS.R2", "PRS.R2.Lower", "PRS.R2.Upper",
  "PRS.R2 across all target x method x training-data combinations",
  expression("Best-fit PRS " * R^2)
)
ggsave(omnibus_r2_path, plot = r2_omnibus$plot, width = r2_omnibus$width, height = r2_omnibus$height,
       dpi = 150, limitsize = FALSE)
cat(sprintf("[final_report] Wrote omnibus R2 plot: %s\n", omnibus_r2_path))

auc_omnibus <- make_omnibus_plot(
  master, "AUC", "AUC.Lower", "AUC.Upper",
  "AUC across all target x method x training-data combinations",
  "AUC", hline = 0.5
)
has_auc_omnibus <- !is.null(auc_omnibus)
if (has_auc_omnibus) {
  ggsave(omnibus_auc_path, plot = auc_omnibus$plot, width = auc_omnibus$width, height = auc_omnibus$height,
         dpi = 150, limitsize = FALSE)
  cat(sprintf("[final_report] Wrote omnibus AUC plot: %s\n", omnibus_auc_path))
} else {
  cat("[final_report] AUC is NA for every run (quantitative traits only) — skipping omnibus AUC plot\n")
}

# ------------------------------------------------------------------ #
# Build workbook
# ------------------------------------------------------------------ #
wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "Bottom")

# --- Overview sheet ---
addWorksheet(wb, "Overview")
writeData(wb, "Overview", "PRS Summary Report", startRow = 1, startCol = 1)
addStyle(wb, "Overview", createStyle(textDecoration = "bold", fontSize = 14), rows = 1, cols = 1)
writeData(wb, "Overview", sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
          startRow = 2, startCol = 1)
writeData(wb, "Overview", sprintf("Targets: %s", paste(targets, collapse = ", ")),
          startRow = 3, startCol = 1)
writeDataTable(wb, "Overview", master, startRow = 5, tableStyle = "TableStyleMedium2")
setColWidths(wb, "Overview", cols = 1:ncol(master), widths = "auto")

img_row <- 5 + nrow(master) + 3
insertImage(wb, "Overview", omnibus_r2_path, startRow = img_row, startCol = 1,
            width = r2_omnibus$width, height = r2_omnibus$height, units = "in")
if (has_auc_omnibus) {
  img_row <- img_row + ceiling(r2_omnibus$height * 3) + 2
  insertImage(wb, "Overview", omnibus_auc_path, startRow = img_row, startCol = 1,
              width = auc_omnibus$width, height = auc_omnibus$height, units = "in")
}

# --- Per-target sheets ---
for (tgt in targets) {
  if (is.null(all_tables[[tgt]])) next
  sheet_name <- substr(tgt, 1, 31)  # Excel sheet name limit
  addWorksheet(wb, sheet_name)
  tdf <- all_tables[[tgt]]
  tdf <- tdf[order(-tdf$PRS.R2), setdiff(colnames(tdf), "target")]
  writeData(wb, sheet_name, sprintf("Target: %s", tgt), startRow = 1, startCol = 1)
  addStyle(wb, sheet_name, createStyle(textDecoration = "bold", fontSize = 14), rows = 1, cols = 1)
  writeDataTable(wb, sheet_name, tdf, startRow = 3, tableStyle = "TableStyleMedium2")
  setColWidths(wb, sheet_name, cols = 1:ncol(tdf), widths = "auto")

  img_row <- 3 + nrow(tdf) + 3
  r2_plot_path <- file.path(argv$summary_dir, paste0(tgt, ".base_comparison.png"))
  if (file.exists(r2_plot_path)) {
    insertImage(wb, sheet_name, r2_plot_path, startRow = img_row, startCol = 1,
                width = 9, height = max(3, 0.6 * nrow(tdf) + 1.5), units = "in")
    img_row <- img_row + ceiling(max(3, 0.6 * nrow(tdf) + 1.5) * 3) + 2
  }
  auc_plot_path <- file.path(argv$summary_dir, paste0(tgt, ".auc_comparison.png"))
  if (file.exists(auc_plot_path)) {
    insertImage(wb, sheet_name, auc_plot_path, startRow = img_row, startCol = 1,
                width = 9, height = max(3, 0.6 * nrow(tdf) + 1.5), units = "in")
  }
}

dir.create(dirname(argv$out_xlsx), recursive = TRUE, showWarnings = FALSE)
saveWorkbook(wb, argv$out_xlsx, overwrite = TRUE)
cat(sprintf("[final_report] Wrote workbook: %s\n", argv$out_xlsx))

# ------------------------------------------------------------------ #
# Done file
# ------------------------------------------------------------------ #
done_lines <- c(
  "DONE: final_report",
  sprintf("Timestamp: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
  sprintf("Targets: %s", paste(targets, collapse = ",")),
  sprintf("Workbook: %s", argv$out_xlsx)
)
writeLines(done_lines, argv$done)
cat("[final_report] Completed\n")
