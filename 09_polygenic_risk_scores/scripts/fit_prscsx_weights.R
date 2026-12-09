#!/usr/bin/env Rscript

suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
profiles <- character()
fam_file <- trait_type <- population_weights <- out_profile <- out_weights <- out_snp_weights <- NULL
i <- 1
while (i <= length(args)) {
  key <- args[[i]]
  if (key == "--profile") profiles <- c(profiles, args[[i + 1]])
  else if (key == "--fam") fam_file <- args[[i + 1]]
  else if (key == "--trait-type") trait_type <- args[[i + 1]]
  else if (key == "--population-weights") population_weights <- args[[i + 1]]
  else if (key == "--out-profile") out_profile <- args[[i + 1]]
  else if (key == "--out-weights") out_weights <- args[[i + 1]]
  else if (key == "--out-snp-weights") out_snp_weights <- args[[i + 1]]
  else stop(sprintf("Unknown argument: %s", key))
  i <- i + 2
}
if (length(profiles) < 2 || any(vapply(list(fam_file, trait_type, population_weights, out_profile, out_weights, out_snp_weights), is.null, logical(1)))) {
  stop("At least two --profile NAME=FILE values and all output/phenotype arguments are required")
}

scores <- NULL
score_names <- character()
for (spec in profiles) {
  pieces <- strsplit(spec, "=", fixed = TRUE)[[1]]
  name <- pieces[[1]]
  path <- paste(pieces[-1], collapse = "=")
  x <- fread(path)
  score_col <- if ("SCORESUM" %in% names(x)) "SCORESUM" else if ("SCORE" %in% names(x)) "SCORE" else NA_character_
  if (is.na(score_col)) stop(sprintf("No score column in %s", path))
  x <- x[, .(FID, IID, value = get(score_col))]
  setnames(x, "value", name)
  scores <- if (is.null(scores)) x else merge(scores, x, by = c("FID", "IID"))
  score_names <- c(score_names, name)
}

fam <- fread(fam_file, header = FALSE)
setnames(fam, 1:6, c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"))
dat <- merge(scores, fam[, .(FID, IID, PHENOTYPE)], by = c("FID", "IID"))
if (trait_type == "binary") {
  dat[, y := fifelse(PHENOTYPE == 2, 1, fifelse(PHENOTYPE == 1, 0, NA_real_))]
} else dat[, y := as.numeric(PHENOTYPE)]
dat <- dat[is.finite(y)]

means <- vapply(score_names, function(n) mean(dat[[n]], na.rm = TRUE), numeric(1))
sds <- vapply(score_names, function(n) sd(dat[[n]], na.rm = TRUE), numeric(1))
if (any(!is.finite(sds) | sds == 0)) stop("A population-specific PRS has zero or invalid variance")
z_names <- paste0("z_", make.names(score_names))
for (j in seq_along(score_names)) dat[[z_names[[j]]]] <- (dat[[score_names[[j]]]] - means[[j]]) / sds[[j]]
formula <- reformulate(z_names, response = "y")
fit <- if (trait_type == "binary") glm(formula, data = dat, family = binomial()) else lm(formula, data = dat)
coefs <- coef(fit)[z_names]
if (any(!is.finite(coefs))) stop("Could not estimate all PRS-CSx population combination weights")
dat[, SCORESUM := as.numeric(as.matrix(.SD) %*% coefs), .SDcols = z_names]

dir.create(dirname(out_profile), recursive = TRUE, showWarnings = FALSE)
fwrite(dat[, .(FID, IID, SCORESUM)], out_profile, sep = "\t")
fwrite(data.table(BASE = score_names, MEAN = means, SD = sds, COEFFICIENT = unname(coefs)), out_weights, sep = "\t")

# Convert the fitted standardized-score combination back to effective SNP
# weights: sum_j beta_j * coefficient_j / SD_j. The centering means only
# add a constant and therefore do not affect rankings or association tests.
pop_w <- fread(population_weights)
stack <- data.table(BASE = score_names, SD = sds, COEFFICIENT = unname(coefs))
pop_w <- merge(pop_w, stack, by = "BASE")
if (any(pop_w[, uniqueN(A1), by = SNP]$V1 > 1L)) {
  stop("Population posterior files disagree on A1 for at least one SNP")
}
effective <- pop_w[, .(A1 = first(A1), WEIGHT = sum(WEIGHT * COEFFICIENT / SD)), by = SNP]
effective <- effective[is.finite(WEIGHT)]
fwrite(effective[, .(SNP, A1, WEIGHT)], out_snp_weights, sep = "\t", col.names = FALSE)
cat(sprintf("[fit_prscsx_weights] fitted %d validation weights on %d samples -> %s\n", length(coefs), nrow(dat), out_weights))
