#!/usr/bin/env Rscript
# Activity of oligos and allelic skew of variants with mpralm (R package mpra, Myint et al. 2019), from the tables of
# `mprasuite export`. Needs nothing but that package.
#
#   mpralm.R --samples OL26_K562.samples.tsv --sums OL26_K562.sums.tsv.gz --oligos OL26.oligos.tsv.gz \
#            --variants OL26.variants.tsv.gz --prefix OL26_K562 [--min-dna 10]

arguments <- commandArgs(trailingOnly = TRUE)
if (identical(arguments, "--version")) {
    cat(as.character(packageVersion("mpra")), "\n", sep = "")
    quit()
}
given <- setNames(as.list(arguments[c(FALSE, TRUE)]), sub("^--", "", arguments[c(TRUE, FALSE)]))
needed <- c("samples", "sums", "oligos", "variants", "prefix")
optional <- c("min-dna")
if (length(arguments) %% 2 || length(setdiff(needed, names(given))) || length(setdiff(names(given), c(needed, optional))))
    stop("usage: mpralm.R ", paste0("--", needed, " VALUE", collapse = " "), " [--min-dna 10]")
# Smallest plasmid count, in every plasmid replicate that is used, of an oligo that mpralm gets.
min_dna <- if (is.null(given[["min-dna"]])) 10 else suppressWarnings(as.numeric(given[["min-dna"]]))
if (is.na(min_dna) || min_dna < 0) stop("--min-dna must be a non-negative number, not ", given[["min-dna"]])
suppressPackageStartupMessages(library(mpra))

read <- function(path) {
    names <- intersect(strsplit(readLines(path, 1), "\t")[[1]], c("ID", "oligo", "ref", "alt", "replicate"))
    read.delim(path, check.names = FALSE, quote = "", comment.char = "", colClasses = sapply(names, function(name) "character"))
}
samples <- read(given$samples)
sums <- read(given$sums)
oligos <- read(given$oligos)
variants <- read(given$variants)

# mpralm models the ratio of RNA to DNA in each replicate. Plasmid and RNA replicates do not belong together, so they are paired by
# number: that way the differences between the plasmid replicates count as well. MPRASet needs one plasmid column per RNA column, so
# where there are more plasmid replicates the surplus is left out, and where there are fewer they serve several RNA replicates.
dna <- samples$replicate[samples$material == "DNA"]
rna <- samples$replicate[samples$material == "RNA"]
replicates <- length(rna)
if (length(dna) > replicates) {
    # Adding the surplus up instead would leave one column resting on half the plasmid depth of the others, while the model treats
    # the columns as exchangeable. So drop them: the replicates with the fewest detected barcodes, ties and missing counts by the
    # order of the file, which keeps a run reproducible. Plasmid depth is the cheapest thing to lose.
    quality <- if ("detected_barcodes" %in% names(samples)) suppressWarnings(as.numeric(samples$detected_barcodes[match(dna, samples$replicate)])) else NA_real_
    if (length(quality) != length(dna) || anyNA(quality)) quality <- rev(seq_along(dna))
    left_out <- dna[order(quality, seq_along(dna))][seq_len(length(dna) - replicates)]
    message("mpralm: ", length(left_out), " plasmid replicate(s) left out for a 1:1 pairing with ", replicates,
            " RNA replicate(s): ", paste(left_out, collapse = ", "))
    dna <- setdiff(dna, left_out)
}
if (length(dna) < replicates) {
    message("mpralm: ", length(dna), " DNA replicate(s) reused across ", replicates, " RNA replicates; plasmid variance may be underestimated.")
}
number <- max(length(dna), replicates)
partner <- split(rep_len(dna, number), rep_len(seq_len(replicates), number))
sum_cols <- function(columns) {
    m <- vapply(columns, function(names) rowSums(sums[names]), numeric(nrow(sums)))
    if (is.null(dim(m))) matrix(m, nrow = nrow(sums), ncol = length(columns)) else m
}
counts <- list(DNA = sum_cols(partner), RNA = sum_cols(as.list(rna)))
# Few plasmid reads in any replicate make the ratio useless: an oligo with none has a log ratio of log2(RNA + 1) with nothing
# subtracted. The filter is on the replicates that are kept, and leaving elements in would also bend the lowess curve that sets
# the precision weights of the elements that stay.
measured <- rowSums(sums[dna] >= min_dna) == length(dna) & rowSums(counts$RNA) > 0

# The size factors of MPRAmodel, so that an activity of 0 means the same: that of most oligos, not the average of the library
depth <- setNames(samples$size_factor, samples$replicate)
scale <- function(counts, columns) {
    counts <- t(t(counts) / sapply(columns, function(names) sum(depth[names])))
    dimnames(counts) <- list(sums$oligo, NULL)
    counts
}
dna <- scale(counts$DNA, partner)
rna <- scale(counts$RNA, as.list(rna))

estimate <- function(dna, rna, design, coefficient, ...) {
    # mpralm derives its weights from a curve over all rows, which a single one does not give
    if (nrow(dna) < 2) return(data.frame(estimate = numeric(), se = numeric(), stat = numeric(), pvalue = numeric(), padj = numeric()))
    colnames(dna) <- colnames(rna) <- paste0("s", seq_len(ncol(dna)))
    set <- MPRASet(DNA = dna, RNA = rna, eid = rownames(dna), eseq = NULL, barcode = NULL)
    fit <- suppressWarnings(mpralm(set, design, aggregate = "none", normalize = FALSE, plot = FALSE, ...))
    fit <- fit[match(rownames(dna), rownames(fit)), ]  # mpralm sorts the rows by name
    data.frame(
        estimate = fit$coefficients[, coefficient],
        se = fit$stdev.unscaled[, coefficient] * sqrt(fit$s2.post),
        stat = fit$t[, coefficient],
        pvalue = fit$p.value[, coefficient],
        padj = p.adjust(fit$p.value[, coefficient], "BH"),
        row.names = NULL
    )
}

save <- function(ids, result, name, kind) {
    names(result)[1] <- name
    path <- paste0(given$prefix, ".mpralm.", kind, ".tsv")
    part <- paste0(path, ".part.", Sys.getpid())
    on.exit(if (file.exists(part)) unlink(part), add = TRUE)
    write.table(cbind(ID = ids, result), part, sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(file.rename(part, path))  # nobody finds a table that is half written
}

message(sum(measured), " of ", length(measured), " oligos have ", min_dna, " plasmid read(s) or more in every replicate that is used. mpralm gets these.")
activity <- estimate(dna[measured, , drop = FALSE], rna[measured, , drop = FALSE], matrix(1, replicates, 1), 1)
save(oligos$ID, activity[match(oligos$oligo, rownames(dna)[measured]), ], "log2FoldChange", "activity")

# One line per variant and allele
if (nrow(variants)) {
    first <- variants[!duplicated(variants$variant), ]
    first <- first[measured[match(first$ref, rownames(dna))] & measured[match(first$alt, rownames(dna))], ]
    alleles <- function(counts) {
        both <- cbind(counts[first$ref, , drop = FALSE], counts[first$alt, , drop = FALSE])
        rownames(both) <- first$variant
        both
    }
    alternative <- rep(0:1, each = replicates)
    # The replicate is a block, because both alleles were measured in it. The correlation in blocks can be estimated from three or more.
    blocks <- list(model_type = "corr_groups", block = rep(seq_len(replicates), 2))
    if (replicates < 3) {
        message("With fewer than three RNA replicates, mpralm compares the alleles as independent groups.")
        blocks <- list(model_type = "indep_groups")
    }
    skew <- do.call(estimate, c(list(alleles(dna), alleles(rna), cbind(1, alternative), 2), blocks))
    save(variants$ID, skew[match(variants$variant, first$variant), ], "Log2Skew", "skew")
}
