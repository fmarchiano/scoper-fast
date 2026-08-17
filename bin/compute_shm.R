#!/usr/bin/env Rscript
# Compute SHM metrics and update clonality_measures.tsv
# Usage: Rscript compute_shm.R <clone-pass.tsv> <clonality_measures.tsv> [nproc]

suppressPackageStartupMessages({
    library(shazam)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript compute_shm.R <clone-pass.tsv> <clonality_measures.tsv> [nproc]")
}

clone_file <- args[1]
measures_file <- args[2]
nproc <- if (length(args) >= 3) as.integer(args[3]) else 1L

db <- read.delim(clone_file, stringsAsFactors = FALSE)
measures <- read.delim(measures_file, stringsAsFactors = FALSE)

prod_db <- db[db$productive == TRUE, ]

shm_v_mean  <- NA_real_
shm_cdr_r   <- NA_real_
shm_cdr_s   <- NA_real_
shm_fwr_r   <- NA_real_
shm_fwr_s   <- NA_real_

if ("sequence_alignment" %in% colnames(prod_db) && "germline_alignment" %in% colnames(prod_db)) {
    shm_db <- prod_db[nchar(prod_db$sequence_alignment) == nchar(prod_db$germline_alignment), ]
    message("SHM input: ", nrow(shm_db), "/", nrow(prod_db),
            " sequences with matched alignment lengths")

    if (nrow(shm_db) > 0) {
        mut_db <- observedMutations(shm_db,
            sequenceColumn   = "sequence_alignment",
            germlineColumn   = "germline_alignment",
            regionDefinition = IMGT_V,
            frequency = TRUE, combine = FALSE, nproc = nproc)

        shm_cdr_r  <- mean(mut_db$mu_freq_cdr_r, na.rm = TRUE)
        shm_cdr_s  <- mean(mut_db$mu_freq_cdr_s, na.rm = TRUE)
        shm_fwr_r  <- mean(mut_db$mu_freq_fwr_r, na.rm = TRUE)
        shm_fwr_s  <- mean(mut_db$mu_freq_fwr_s, na.rm = TRUE)
        shm_v_mean <- mean(shm_cdr_r + shm_cdr_s + shm_fwr_r + shm_fwr_s, na.rm = TRUE)
        message("Computed SHM frequencies (V-region, IMGT_V)")
    }
}

measures$shm_freq_v_mean     <- round(shm_v_mean, 6)
measures$shm_freq_cdr_r_mean <- round(shm_cdr_r, 6)
measures$shm_freq_cdr_s_mean <- round(shm_cdr_s, 6)
measures$shm_freq_fwr_r_mean <- round(shm_fwr_r, 6)
measures$shm_freq_fwr_s_mean <- round(shm_fwr_s, 6)

write.table(measures, file = measures_file, sep = "\t", quote = FALSE, row.names = FALSE)
message("Updated ", measures_file, " with SHM metrics")
