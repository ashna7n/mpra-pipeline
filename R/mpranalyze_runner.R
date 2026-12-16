#!/usr/bin/env Rscript
# Run MPRAnalyze on inputs written by mpra/mpranalyze.py.
#
#   Rscript R/mpranalyze_runner.R <work_dir> <mode>
#
# work_dir holds:
#   dna_counts.tsv    rows = plasmid_id, cols = observations, raw counts
#   rna_counts.tsv    same shape, same row and column order
#   col_annot.tsv     one row per column: barcode, batch, condition
#   controls.tsv      plasmid_id + is_control, negative controls flagged
#
# mode is "quantification" (one condition, activity against the controls)
# or "comparative" (two conditions, differential activity).
#
# Writes result.tsv and, on failure, error.txt. Exit code is non-zero only
# for problems the caller can act on; a model that fails to converge is
# reported in result.tsv rather than crashing the pipeline.

suppressWarnings(suppressMessages({
    ok <- requireNamespace("MPRAnalyze", quietly = TRUE)
}))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: mpranalyze_runner.R <work_dir> <mode>")
work_dir <- args[[1]]
mode <- args[[2]]

fail <- function(msg) {
    writeLines(as.character(msg), file.path(work_dir, "error.txt"))
    quit(status = 1)
}

if (!ok) {
    fail(paste("The MPRAnalyze package is not installed. Install it with:",
               '  if (!requireNamespace("BiocManager")) install.packages("BiocManager")',
               '  BiocManager::install("MPRAnalyze")',
               sep = "\n"))
}

suppressPackageStartupMessages(library(MPRAnalyze))

read_matrix <- function(name) {
    path <- file.path(work_dir, name)
    if (!file.exists(path)) fail(paste("missing input:", path))
    df <- read.delim(path, row.names = 1, check.names = FALSE)
    as.matrix(df)
}

dna <- read_matrix("dna_counts.tsv")
rna <- read_matrix("rna_counts.tsv")
annot <- read.delim(file.path(work_dir, "col_annot.tsv"),
                    stringsAsFactors = TRUE, check.names = FALSE)
controls_df <- read.delim(file.path(work_dir, "controls.tsv"),
                          check.names = FALSE)

if (!identical(dim(dna), dim(rna)))
    fail(sprintf("DNA %s and RNA %s matrices differ in shape",
                 paste(dim(dna), collapse = "x"), paste(dim(rna), collapse = "x")))
if (nrow(annot) != ncol(dna))
    fail(sprintf("col_annot has %d rows but the matrices have %d columns",
                 nrow(annot), ncol(dna)))
if (!identical(rownames(dna), rownames(rna)))
    fail("DNA and RNA matrices have different row order")

rownames(annot) <- colnames(dna)
controls <- controls_df$is_control[match(rownames(dna), controls_df$plasmid_id)]
controls[is.na(controls)] <- FALSE
controls <- as.logical(controls)

cat(sprintf("MPRAnalyze: %d sequences x %d observations, %d negative controls\n",
            nrow(dna), ncol(dna), sum(controls)))

result <- tryCatch({
    obj <- MpraObject(dnaCounts = dna, rnaCounts = rna,
                      dnaAnnot = annot, rnaAnnot = annot,
                      controls = controls)

    # lib.factor tells MPRAnalyze which columns came from the same library.
    # In MPRA one library spans many barcodes, so this is not optional:
    # with the default it would treat every barcode as its own library.
    lib_factor <- if ("batch" %in% colnames(annot)) "batch" else NULL
    obj <- estimateDepthFactors(obj, lib.factor = lib_factor,
                                which.lib = "both",
                                depth.estimator = "uq")

    has_barcode <- "barcode" %in% colnames(annot) &&
        nlevels(annot$barcode) > 1
    has_condition <- "condition" %in% colnames(annot) &&
        nlevels(annot$condition) > 1

    if (mode == "comparative") {
        if (!has_condition)
            fail("comparative mode needs at least two levels of `condition`")
        # Barcode goes in the DNA design only. The vignette is explicit that
        # putting it in the RNA design produces a separate transcription
        # rate per barcode and inflates comparative results.
        dna_design <- if (has_barcode) ~ barcode + condition else ~ condition
        obj <- analyzeComparative(obj, dnaDesign = dna_design,
                                  rnaDesign = ~ condition,
                                  reducedDesign = ~ 1)
        res <- testLrt(obj)
        res$plasmid_id <- rownames(res)
        res
    } else {
        dna_design <- if (has_barcode) ~ barcode else ~ 1
        obj <- analyzeQuantification(obj, dnaDesign = dna_design,
                                     rnaDesign = ~ 1)
        alpha <- getAlpha(obj)
        res <- testEmpirical(obj, statistic = alpha[, 1])
        res <- as.data.frame(res)
        res$alpha <- alpha[, 1]
        res$plasmid_id <- rownames(alpha)
        res
    }
}, error = function(e) {
    fail(paste("MPRAnalyze failed:", conditionMessage(e)))
})

out <- file.path(work_dir, "result.tsv")
write.table(result, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("wrote %s (%d rows)\n", out, nrow(result)))
