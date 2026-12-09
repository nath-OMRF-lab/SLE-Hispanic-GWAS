#!/usr/bin/env Rscript
# evaluate_prs.R — Shared PRS evaluation, used by ALL FOUR methods (PRSice
# included — see rules/01_run_prsice.smk's evaluated_summary output; its own
# native .summary has a point-estimate R2 only, no AUC or CI).
#
# Input is any per-individual PRS file with FID/IID plus one of SCORESUM
# (PLINK --score ... sum), SCORE (PLINK --score without the sum modifier),
# or PRS (PRSice's own .best file) — auto-detected in that priority order —
# plus the target's .fam. Output is a .summary file using PRSice's own core
# column names (Phenotype/Threshold/PRS.R2/Coefficient/Standard.Error/P/
# Num_SNP/Prevalence) so target_summary.R can treat every method's output
# identically, PLUS the metrics PRSice doesn't natively provide:
#
#  - AUC with a 95% (configurable) DeLong CI (binary traits, via pROC) —
#    computed with a fixed direction ("higher PRS -> more likely case"), not
#    pROC's auto-direction, so an anti-predictive PRS honestly reports
#    AUC < 0.5 instead of being silently flipped.
#  - A percentile bootstrap 95% CI for PRS.R2 (and PRS.R2.adj, holding the
#    observed sample prevalence fixed across resamples — a common
#    simplification for this transform) — Nagelkerke's R2 has no
#    closed-form CI.
#
# Nagelkerke's R2 (binary trait): standard Cox & Snell -> Nagelkerke
# normalization from a null (intercept-only) vs. full (~PRS) logistic fit.
# No covariates are used anywhere in this pipeline (see configs/analysis.yml
# targets — no covariate file is configured).
#
# Liability-scale adjusted R2 (PRS.R2.adj, binary trait only, when a
# population prevalence is configured): Lee, Goddard, Wray & Visscher
# (2012) "A better coefficient of determination for genetic profile
# analysis", Genet Epidemiol 36:214-224 — the h2l_R2 transformation from
# observed-scale R2 to liability-scale R2, the same transformation PRSice
# itself applies when --prevalence is given.

suppressMessages({
  library(optparse)
  library(data.table)
  library(pROC)
})

option_list <- list(
  make_option("--profile",         type = "character"),
  make_option("--fam",             type = "character"),
  make_option("--trait-type",      type = "character", dest = "trait_type", default = "binary"),
  make_option("--prevalence",      type = "character", default = ""),
  make_option("--num-snp",         type = "integer",   dest = "num_snp"),
  make_option("--method",          type = "character"),
  make_option("--base",            type = "character"),
  make_option("--target",          type = "character"),
  make_option("--threshold-label", type = "character", dest = "threshold_label", default = "NA"),
  make_option("--n-boot",          type = "integer",   dest = "n_boot",   default = 1000),
  make_option("--ci-level",        type = "double",    dest = "ci_level", default = 0.95),
  make_option("--seed",            type = "integer",   default = 12345),
  make_option("--out-summary",     type = "character", dest = "out_summary"),
  make_option("--done",            type = "character")
)
argv <- parse_args(OptionParser(option_list = option_list))

if (is.null(argv$profile) || is.null(argv$fam) || is.null(argv$out_summary)) {
  stop("--profile, --fam and --out-summary are required")
}

# ------------------------------------------------------------------ #
# Liability-scale R2 adjustment (Lee et al. 2012 h2l_R2)
# ------------------------------------------------------------------ #
h2l_R2 <- function(k, r2, p) {
  x <- qnorm(1 - k)
  z <- dnorm(x)
  i <- z / k
  C <- k * (1 - k) / z^2 * k * (1 - k) / (p * (1 - p))
  theta <- i * ((p - k) / (1 - k)) * (i * ((p - k) / (1 - k)) - x)
  r2 * C / (1 + r2 * theta * C)
}

nagelkerke_r2 <- function(logLik_null, logLik_full, n) {
  cox_snell <- 1 - exp((logLik_null - logLik_full) * 2 / n)
  cox_snell / (1 - exp(2 * logLik_null / n))
}

# Point-estimate R2 for one (possibly resampled) data frame with y/PRS
# columns. Returns NA (rather than erroring) on a degenerate resample
# (e.g. a bootstrap draw with only one class for a binary trait).
compute_r2 <- function(dat, trait_type) {
  tryCatch({
    if (trait_type == "binary") {
      if (length(unique(dat$y)) < 2) return(NA_real_)
      null_model <- glm(y ~ 1,   data = dat, family = binomial())
      full_model <- glm(y ~ PRS, data = dat, family = binomial())
      nagelkerke_r2(as.numeric(logLik(null_model)), as.numeric(logLik(full_model)), nrow(dat))
    } else {
      full_model <- lm(y ~ PRS, data = dat)
      summary(full_model)$r.squared
    }
  }, error = function(e) NA_real_)
}

# Percentile bootstrap CI for PRS.R2 (and, if prevalence is given, for the
# liability-adjusted PRS.R2.adj — applying h2l_R2 to each bootstrap R2 draw
# while holding the OBSERVED sample prevalence fixed, rather than
# recomputing it per resample; a standard simplification for this
# transform's CI).
bootstrap_r2_ci <- function(dat, trait_type, prevalence, sample_prevalence, ci_level, n_boot, seed) {
  set.seed(seed)
  n <- nrow(dat)
  r2_vals <- vapply(seq_len(n_boot), function(i) {
    idx <- sample.int(n, n, replace = TRUE)
    compute_r2(dat[idx, ], trait_type)
  }, numeric(1))

  alpha <- (1 - ci_level) / 2
  r2_ci <- as.numeric(quantile(r2_vals, probs = c(alpha, 1 - alpha), na.rm = TRUE))

  r2adj_ci <- c(NA_real_, NA_real_)
  if (trait_type == "binary" && !is.na(prevalence) && prevalence > 0 && prevalence < 1 &&
      !is.na(sample_prevalence) && sample_prevalence > 0 && sample_prevalence < 1) {
    r2adj_vals <- suppressWarnings(h2l_R2(prevalence, r2_vals, sample_prevalence))
    r2adj_ci <- as.numeric(quantile(r2adj_vals, probs = c(alpha, 1 - alpha), na.rm = TRUE))
  }

  list(r2_lower = r2_ci[1], r2_upper = r2_ci[2],
       r2adj_lower = r2adj_ci[1], r2adj_upper = r2adj_ci[2])
}

# ------------------------------------------------------------------ #
# Load PRS + phenotype, merge on FID/IID. Score column auto-detected:
# SCORESUM (PLINK --score ... sum) > SCORE (PLINK --score, no sum modifier)
# > PRS (PRSice's own .best file) — covers every per-individual score file
# this pipeline produces across all four methods.
# ------------------------------------------------------------------ #
profile <- fread(argv$profile, data.table = FALSE)
# NOTE: `else` deliberately trails the previous line, not leads the next —
# at a script's top level (unlike inside a {} block) Rscript parses each
# statement as soon as it looks complete, so an `if (...) x` followed by a
# NEWLINE THEN `else` on the next line throws "unexpected 'else'": the
# assignment already looked finished before the parser saw the `else`.
score_col <- if ("SCORESUM" %in% colnames(profile)) "SCORESUM" else
             if ("SCORE" %in% colnames(profile)) "SCORE" else
             if ("PRS" %in% colnames(profile)) "PRS" else
             NA_character_
if (is.na(score_col)) {
  stop(sprintf("No SCORESUM/SCORE/PRS column found in %s (columns: %s)",
               argv$profile, paste(colnames(profile), collapse = ", ")))
}
profile <- profile[, c("FID", "IID", score_col)]
colnames(profile)[3] <- "PRS"

fam <- fread(argv$fam, header = FALSE, data.table = FALSE)
colnames(fam)[1:6] <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
fam <- fam[, c("FID", "IID", "PHENOTYPE")]

dat <- merge(profile, fam, by = c("FID", "IID"))
dat <- dat[is.finite(dat$PRS), ]

prevalence <- suppressWarnings(as.numeric(argv$prevalence))
prevalence_out <- if (is.na(prevalence)) NA_real_ else prevalence

if (argv$trait_type == "binary") {
  # PLINK .fam affection coding: 1 = control, 2 = case, -9/0/NA = missing.
  dat$y <- ifelse(dat$PHENOTYPE == 2, 1, ifelse(dat$PHENOTYPE == 1, 0, NA))
  dat <- dat[!is.na(dat$y), ]
  n <- nrow(dat)

  full_r2 <- compute_r2(dat, "binary")
  null_r2 <- 0
  sample_prevalence <- mean(dat$y)

  r2_adj <- NA_real_
  if (!is.na(prevalence) && prevalence > 0 && prevalence < 1 &&
      sample_prevalence > 0 && sample_prevalence < 1) {
    r2_adj <- h2l_R2(prevalence, full_r2, sample_prevalence)
  }

  ci <- bootstrap_r2_ci(dat, "binary", prevalence, sample_prevalence,
                         argv$ci_level, argv$n_boot, argv$seed)

  roc_obj <- pROC::roc(response = dat$y, predictor = dat$PRS, direction = "<", quiet = TRUE)
  auc_ci <- as.numeric(pROC::ci.auc(roc_obj, conf.level = argv$ci_level))  # (lower, auc, upper)

  full_model <- glm(y ~ PRS, data = dat, family = binomial())
  coefs <- summary(full_model)$coefficients
  coefficient <- coefs["PRS", "Estimate"]
  se          <- coefs["PRS", "Std. Error"]
  pval        <- coefs["PRS", "Pr(>|z|)"]

  out <- data.frame(
    Phenotype       = argv$target,
    Threshold       = argv$threshold_label,
    AUC             = auc_ci[2],
    AUC.Lower       = auc_ci[1],
    AUC.Upper       = auc_ci[3],
    PRS.R2          = full_r2,
    PRS.R2.Lower    = ci$r2_lower,
    PRS.R2.Upper    = ci$r2_upper,
    PRS.R2.adj      = r2_adj,
    PRS.R2.adj.Lower = ci$r2adj_lower,
    PRS.R2.adj.Upper = ci$r2adj_upper,
    Full.R2         = full_r2,
    Null.R2         = null_r2,
    Coefficient     = coefficient,
    Standard.Error  = se,
    P               = pval,
    Num_SNP         = argv$num_snp,
    Prevalence      = prevalence_out
  )
} else {
  dat$y <- dat$PHENOTYPE
  dat <- dat[is.finite(dat$y), ]
  n <- nrow(dat)

  full_r2 <- compute_r2(dat, "quantitative")
  null_r2 <- 0
  ci <- bootstrap_r2_ci(dat, "quantitative", NA_real_, NA_real_, argv$ci_level, argv$n_boot, argv$seed)

  full_model <- lm(y ~ PRS, data = dat)
  coefs <- summary(full_model)$coefficients
  coefficient <- coefs["PRS", "Estimate"]
  se          <- coefs["PRS", "Std. Error"]
  pval        <- coefs["PRS", "Pr(>|t|)"]

  out <- data.frame(
    Phenotype       = argv$target,
    Threshold       = argv$threshold_label,
    AUC             = NA_real_,
    AUC.Lower       = NA_real_,
    AUC.Upper       = NA_real_,
    PRS.R2          = full_r2,
    PRS.R2.Lower    = ci$r2_lower,
    PRS.R2.Upper    = ci$r2_upper,
    PRS.R2.adj      = NA_real_,
    PRS.R2.adj.Lower = NA_real_,
    PRS.R2.adj.Upper = NA_real_,
    Full.R2         = full_r2,
    Null.R2         = null_r2,
    Coefficient     = coefficient,
    Standard.Error  = se,
    P               = pval,
    Num_SNP         = argv$num_snp,
    Prevalence      = NA_real_
  )
}

dir.create(dirname(argv$out_summary), recursive = TRUE, showWarnings = FALSE)
fwrite(out, argv$out_summary, sep = "\t")
cat(sprintf("[evaluate_prs] %s %s vs %s: PRS.R2=%.5f [%.5f, %.5f] AUC=%s (N=%d, Num_SNP=%d) -> %s\n",
            argv$method, argv$target, argv$base, out$PRS.R2, out$PRS.R2.Lower, out$PRS.R2.Upper,
            ifelse(is.na(out$AUC), "NA", sprintf("%.4f [%.4f, %.4f]", out$AUC, out$AUC.Lower, out$AUC.Upper)),
            n, argv$num_snp, argv$out_summary))

if (!is.null(argv$done)) {
  dir.create(dirname(argv$done), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    sprintf("DONE: evaluate_prs for %s (%s vs %s)", argv$method, argv$target, argv$base),
    sprintf("Timestamp: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
    sprintf("N: %d", n),
    sprintf("PRS.R2: %.6f", out$PRS.R2)
  ), argv$done)
}
