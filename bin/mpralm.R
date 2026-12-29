#!/usr/bin/env Rscript
# Activity of oligos and allelic skew of variants with mpralm (R package mpra, Myint et al. 2019), from the tables of
# `mprasuite export`. Needs nothing but that package.
#
#   mpralm.R --samples OL26_K562.samples.tsv --sums OL26_K562.sums.tsv.gz --oligos OL26.oligos.tsv.gz \
#            --variants OL26.variants.tsv.gz --prefix OL26_K562

arguments <- commandArgs(trailingOnly = TRUE)
if (identical(arguments, "--version")) {
    cat(as.character(packageVersion("mpra")), "\n", sep = "")
    quit()
}
given <- setNames(as.list(arguments[c(FALSE, TRUE)]), sub("^--", "", arguments[c(TRUE, FALSE)]))
needed <- c("samples", "sums", "oligos", "variants", "prefix")
if (length(arguments) %% 2 || !setequal(names(given), needed)) stop("usage: mpralm.R ", paste0("--", needed, " VALUE", collapse = " "))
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
# number: that way the differences between the plasmid replicates count as well. If there are more of one kind, plasmid replicates are
# added up, or serve several RNA replicates.
dna <- samples$replicate[samples$material == "DNA"]
rna <- samples$replicate[samples$material == "RNA"]
replicates <- length(rna)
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
# Few plasmid reads in any replicate make the ratio useless. Apply the >= 10 filter symmetrically to each DNA replicate.
measured <- rowSums(sums[dna] >= 10) == length(dna) & rowSums(counts$RNA) > 0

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

message(sum(measured), " of ", length(measured), " oligos have 10 plasmid reads or more in every replicate. mpralm gets these.")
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
