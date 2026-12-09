#!/usr/bin/env Rscript
#
# Convert Whole_Blood format to colocalization pipeline accepted format
# Input format: chr, pos, Ens_gene_id, rsnumber, pvalue, beta, ref, alt, Mean.TPM, FDR
# Required format: chr, pos, rsID, eGeneID, eGeneName, beta_eQTL, SE_eQTL, pval_eQTL, FDR_eQTL
#

suppressMessages(library(data.table))

load_local_gene_map <- function(output_file) {
    data_dir <- dirname(output_file)
    candidate_files <- c(
        list.files(data_dir, pattern = "_eQTL\\.tsv$", full.names = TRUE),
        file.path(data_dir, "eQTLGen_formatted.tsv"),
        list.files(data_dir, pattern = "^immunex_.*_formatted\\.tsv$", full.names = TRUE)
    )
    candidate_files <- unique(candidate_files[file.exists(candidate_files)])

    mapping_list <- list()
    idx <- 0L
    for (file_path in candidate_files) {
        header <- names(data.table::fread(file_path, nrows = 0, sep = "\t", header = TRUE, showProgress = FALSE))
        if (!all(c("eGeneID", "eGeneName") %in% header)) {
            next
        }

        dt <- data.table::fread(
            file_path,
            sep = "\t",
            header = TRUE,
            select = c("eGeneID", "eGeneName"),
            showProgress = FALSE
        )
        dt <- dt[!is.na(eGeneID) & !is.na(eGeneName) & eGeneName != "" & eGeneName != eGeneID]
        if (nrow(dt) == 0) {
            next
        }

        idx <- idx + 1L
        mapping_list[[idx]] <- unique(dt)
    }

    if (idx == 0L) {
        return(data.table(eGeneID = character(), eGeneName = character()))
    }

    mapping_dt <- unique(rbindlist(mapping_list, fill = TRUE))
    mapping_dt <- mapping_dt[, .SD[1], by = eGeneID]
    mapping_dt
}

convert_whole_blood_fast <- function(input_file, output_file) {
    cat("Reading Whole_Blood file:", input_file, "\n")
    df <- data.table::fread(input_file, header = TRUE)
    
    cat("Original file shape:", nrow(df), "rows x", ncol(df), "columns\n")
    cat("Columns:", colnames(df), "\n\n")
    
    # Map chromosome (add "chr" prefix if not present)
    chr <- as.character(df$chr)
    if (!grepl("^chr", chr[1])) {
        chr <- paste0("chr", chr)
    }
    
    # Estimate SE from Z-score using p-value and beta
    # SE = |beta| / |Z| where Z = qnorm(p/2)
    
    beta_values <- df$beta
    p_values <- df$pvalue
    gene_name_values <- rep(NA_character_, nrow(df))
    if ("gene_name" %in% colnames(df)) {
        gene_name_values <- as.character(df$gene_name)
        gene_name_values[gene_name_values == ""] <- NA_character_
        gene_name_values[gene_name_values == as.character(df$Ens_gene_id)] <- NA_character_
    }

    gene_map <- load_local_gene_map(output_file)
    if (nrow(gene_map) > 0) {
        missing_idx <- which(is.na(gene_name_values) | gene_name_values == "")
        if (length(missing_idx) > 0) {
            mapped_names <- gene_map[match(as.character(df$Ens_gene_id[missing_idx]), gene_map$eGeneID), eGeneName]
            gene_name_values[missing_idx] <- mapped_names
        }
    }
    
    # Calculate Z-scores from p-values and beta
    # SE = |beta| / |Z|
    se_values <- numeric(length(p_values))
    
    for (i in seq_along(p_values)) {
        p <- p_values[i]
        b <- beta_values[i]
        
        if (p >= 1.0 || p < 0) {
            se <- abs(b) / 1.96  # Default fallback
        } else if (p == 0 || p < 1e-300) {
            # For extremely small p-values, use a small SE
            se <- abs(b) / 100
        } else {
            tryCatch({
                z_score <- abs(qnorm(p / 2))
                if (z_score > 0) {
                    se <- abs(b) / z_score
                } else {
                    se <- abs(b) / 1.96
                }
            }, error = function(e) {
                se <<- abs(b) / 1.96
            })
        }
        
        se_values[i] <- se
    }
    
    # Create output data frame
    output_df <- data.table::data.table(
        chr = chr,
        pos = as.numeric(df$pos),
        rsID = df$rsnumber,
        eGeneID = df$Ens_gene_id,
        eGeneName = gene_name_values,
        beta_eQTL = beta_values,
        SE_eQTL = se_values,
        pval_eQTL = p_values,
        FDR_eQTL = if ("FDR" %in% colnames(df)) df$FDR else p_values
    )
    
    cat("Converted file shape:", nrow(output_df), "rows x", ncol(output_df), "columns\n")
    cat("Output columns:", colnames(output_df), "\n\n")
    cat("First few rows:\n")
    print(head(output_df, 3))
    
    cat("\nSample statistics:\n")
    cat("  Beta range: [", min(output_df$beta_eQTL, na.rm=TRUE), ", ", max(output_df$beta_eQTL, na.rm=TRUE), "]\n", sep="")
    cat("  SE range: [", min(output_df$SE_eQTL, na.rm=TRUE), ", ", max(output_df$SE_eQTL, na.rm=TRUE), "]\n", sep="")
    cat("  P-value range: [", min(output_df$pval_eQTL, na.rm=TRUE), ", ", max(output_df$pval_eQTL, na.rm=TRUE), "]\n")
    cat("  Non-missing gene names: ", sum(!is.na(output_df$eGeneName) & output_df$eGeneName != ""), "\n", sep="")
    cat("  Number of SNP-gene pairs:", nrow(output_df), "\n\n")
    
    # Write output file
    data.table::fwrite(output_df, output_file, sep = "\t")
    cat("Converted file saved to:", output_file, "\n")
    
    return(output_df)
}

# Main execution
args <- commandArgs(trailingOnly = TRUE)

# Usage: Rscript convert_gtex_whole_blood.R <GTEx v8 Whole_Blood pairs, GRCh37, P < 0.005> <out.tsv>
# input columns: chr, pos, Ens_gene_id, rsnumber, pvalue, beta, ref, alt, Mean.TPM, FDR (optional gene_name)
if (length(args) < 2) stop("usage: Rscript convert_gtex_whole_blood.R <input.tsv> <output.tsv>")
input_file <- args[1]
output_file <- args[2]

convert_whole_blood_fast(input_file, output_file)
