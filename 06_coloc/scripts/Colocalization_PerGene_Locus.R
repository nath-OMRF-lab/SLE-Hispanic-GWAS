#!/usr/bin/env Rscript
#========================
# Per-gene colocalization (coloc.abf) for user-defined loci. 2026-09-23.
#
# Runs coloc.abf separately for each locus x eGene on de-duplicated SNPs
# (an earlier locus-level script that pooled all eGenes of a locus into one
# coloc.abf call was superseded and is not part of this repository).
# Priors: coloc defaults p1 = p2 = 1e-4, p12 = 1e-5 (article). Both traits
# entered as type "quant" with sdY = 1. When the eQTL file has no SE column,
# SE = |beta / qnorm(P/2)|. Variants in chr6 28,477,897-33,448,354 (MHC,
# GRCh37) are removed.
#
# Usage: Rscript Colocalization_PerGene_Locus.R <config.yaml> <out.tsv>
#========================
suppressMessages(library(data.table)); suppressMessages(library(coloc)); suppressMessages(library(yaml))
options(datatable.fread.datatable = FALSE)
args <- commandArgs(trailingOnly = TRUE)
config <- yaml::read_yaml(args[1]); outfile <- args[2]
MHC_LB <- 28477897; MHC_UB <- 33448354; p12_val <- 1e-5   # article: HLA region 28.48-33.45 Mb removed; p12 = 1e-5
num <- function(x) { if (is.null(x) || length(x) == 0 || identical(x, "")) integer(0) else as.integer(x) }

g <- data.table::fread(config$GWASFile, header = TRUE)
g <- data.frame(chr = sub("^chr", "", as.character(g[, num(config$GWASchrCol)])), pos = as.numeric(g[, num(config$GWASposCol)]),
                beta = as.numeric(g[, num(config$GWASbetaCol)]), se = as.numeric(g[, num(config$GWASSECol)]), p = as.numeric(g[, num(config$GWASpValCol)]))
g <- g[is.finite(g$beta) & is.finite(g$se) & g$se > 0 & is.finite(g$p), ]
g <- g[order(g$p), ]; g <- g[!duplicated(paste(g$chr, g$pos)), ]      # one row per position (lowest P)

e <- data.table::fread(config$eQTLFile, header = TRUE)
e <- data.frame(chr = sub("^chr", "", as.character(e[, num(config$eQTLchrCol)])), pos = as.numeric(e[, num(config$eQTLposCol)]),
                gene = as.character(e[, num(config$eQTLgeneIDCol)]),
                gname = if (length(num(config$eQTLgeneNameCol))) as.character(e[, num(config$eQTLgeneNameCol)]) else as.character(e[, num(config$eQTLgeneIDCol)]),
                beta = as.numeric(e[, num(config$eQTLbetaCol)]),
                se = if (length(num(config$eQTLSECol))) as.numeric(e[, num(config$eQTLSECol)]) else NA_real_,
                p = as.numeric(e[, num(config$eQTLpValCol)]))
e$p[e$p <= 0] <- 1e-300
if (all(is.na(e$se))) e$se <- abs(e$beta / qnorm(e$p / 2))              # same derivation as the original script
e <- e[is.finite(e$beta) & is.finite(e$se) & e$se > 0 & is.finite(e$p), ]

loci <- data.table::fread(config$LociFile, header = TRUE); colnames(loci)[1:4] <- c("chr", "start", "end", "loci")
loci$chr <- sub("^chr", "", as.character(loci$chr))
res <- list()
for (i in seq_len(nrow(loci))) {
  L <- loci[i, ]
  gl <- g[g$chr == L$chr & g$pos >= L$start & g$pos <= L$end, ]
  el <- e[e$chr == L$chr & e$pos >= L$start & e$pos <= L$end, ]
  if (L$chr == "6") { gl <- gl[!(gl$pos >= MHC_LB & gl$pos <= MHC_UB), ]; el <- el[!(el$pos >= MHC_LB & el$pos <= MHC_UB), ] }
  if (nrow(gl) == 0 || nrow(el) == 0) next
  for (gid in unique(el$gene)) {
    eg <- el[el$gene == gid, ]; eg <- eg[order(eg$p), ]; eg <- eg[!duplicated(eg$pos), ]
    m <- merge(gl, eg, by = c("chr", "pos"), suffixes = c(".g", ".e"))
    if (nrow(m) == 0) next
    m$snp <- paste0(m$chr, ":", m$pos)
    r <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(
           dataset1 = list(snp = m$snp, beta = m$beta.g, varbeta = m$se.g^2, type = "quant", sdY = 1),
           dataset2 = list(snp = m$snp, beta = m$beta.e, varbeta = m$se.e^2, type = "quant", sdY = 1), p12 = p12_val))),
         error = function(err) NULL)
    if (is.null(r)) next
    s <- r$summary; rr <- r$results; top <- rr[which.max(rr$SNP.PP.H4), ]
    ti <- match(top$snp, m$snp)
    res[[length(res) + 1]] <- data.frame(loci = L$loci, region = paste0("chr", L$chr, ":", L$start, "-", L$end), eGeneID = gid, eGeneName = eg$gname[1],
      nsnps = nrow(m), minP_GWAS_overlap = min(m$p.g), minP_eQTL_overlap = min(m$p.e),
      H0 = s[["PP.H0.abf"]], H1 = s[["PP.H1.abf"]], H2 = s[["PP.H2.abf"]], H3 = s[["PP.H3.abf"]], H4 = s[["PP.H4.abf"]],
      top_snp = top$snp, top_SNP.PP.H4 = top$SNP.PP.H4, top_pGWAS = m$p.g[ti], top_peQTL = m$p.e[ti])
  }
  cat(sprintf("locus %s done (%d genes so far)\n", L$loci, length(res)))
}
out <- if (length(res)) do.call(rbind, res) else data.frame()
dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(out, outfile, sep = "\t")
cat("rows:", nrow(out), "\n")
