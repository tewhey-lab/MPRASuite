#!/usr/bin/env Rscript
# Activity of oligos and allelic skew of variants with MPRAnalyze (Ashuach et al. 2019), from the tables of
# `mprasuite export --barcodes`. Needs nothing but that package.
#
#   mpranalyze.R --samples OL26_K562.samples.tsv --sums OL26_K562.sums.tsv.gz --pools OL26_K562.pools.tsv.gz \
#                --oligos OL26.oligos.tsv.gz --variants OL26.variants.tsv.gz --prefix OL26_K562 --replicates separate --threads 16
#
# MPRAnalyze models the plasmid and RNA reads of every barcode, and leaves out counts of 0. Of the RNA counts of single barcodes,
# more than half can be 0. So the "barcodes" here are groups of barcodes, whose reads `mprasuite export` has added up.
#
# --replicates summed adds up the RNA replicates for the test of the skew. MPRAnalyze takes the replicates of a barcode for
# independent, but a barcode that is always high or low is so in all of them, which makes p-values too small.

arguments <- commandArgs(trailingOnly = TRUE)
if (identical(arguments, "--version")) {
    cat(as.character(packageVersion("MPRAnalyze")), "\n", sep = "")
    quit()
}
given <- setNames(as.list(arguments[c(FALSE, TRUE)]), sub("^--", "", arguments[c(TRUE, FALSE)]))
needed <- c("samples", "sums", "pools", "oligos", "variants", "prefix", "replicates", "threads")
if (length(arguments) %% 2 || !setequal(names(given), needed)) stop("usage: mpranalyze.R ", paste0("--", needed, " VALUE", collapse = " "))
if (!given$replicates %in% c("separate", "summed")) stop("--replicates must be separate or summed, not ", given$replicates)
threads <- suppressWarnings(as.integer(given$threads))
if (is.na(threads) || threads < 0L) stop("--threads must be a non-negative integer, not ", given$threads)
if (threads == 0L) threads <- max(1L, parallel::detectCores(logical = FALSE), na.rm = TRUE)
suppressPackageStartupMessages(library(MPRAnalyze))

read <- function(path) {
    names <- intersect(strsplit(readLines(path, 1), "\t")[[1]], c("ID", "oligo", "ref", "alt", "replicate"))
    read.delim(path, check.names = FALSE, quote = "", comment.char = "", colClasses = sapply(names, function(name) "character"))
}
save <- function(result, kind) {
    path <- paste0(given$prefix, ".mpranalyze.", kind, ".tsv")
    part <- paste0(path, ".part.", Sys.getpid())
    on.exit(if (file.exists(part)) unlink(part), add = TRUE)
    write.table(result, part, sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(file.rename(part, path))  # nobody finds a table that is half written
}
samples <- read(given$samples)
sums <- read(given$sums)
oligos <- read(given$oligos)
variants <- read(given$variants)
replicates <- list(DNA = samples$replicate[samples$material == "DNA"], RNA = samples$replicate[samples$material == "RNA"])
# The size factors of MPRAmodel, so that an activity of 0 means the same
depth <- setNames(samples$size_factor, samples$replicate)

# An object for the rows `test` of a matrix whose columns are the places 1..places of every replicate, all of the first one first.
# `annotate` turns places into the variables of the design. Places that a test does not have stay 0, which MPRAnalyze leaves out.
mpra_object <- function(test, place, counts, tests, places, annotate) {
    parts <- lapply(replicates, function(names) {
        columns <- data.frame(replicate = rep(names, each = places), annotate(rep(seq_len(places), length(names))))
        rownames(columns) <- paste0("c", seq_len(nrow(columns)))
        reads <- matrix(0, tests, nrow(columns), dimnames = list(seq_len(tests), rownames(columns)))
        for (i in seq_along(names)) reads[cbind(test, (i - 1) * places + place)] <- counts[[names[i]]]
        list(counts = reads, columns = columns)
    })
    object <- MpraObject(dnaCounts = parts$DNA$counts, rnaCounts = parts$RNA$counts, dnaAnnot = parts$DNA$columns, rnaAnnot = parts$RNA$columns)
    setDepthFactors(object, dnaDepth = depth[parts$DNA$columns$replicate], rnaDepth = depth[parts$RNA$columns$replicate])
}

# Applies `fit` to `work`, cut into pieces of tests of similar size, and binds the tables that it returns
in_pieces <- function(work, size, pieces_of, fit) {
    pieces <- split(work[order(size)], (seq_along(work) - 1) %/% pieces_of)
    quiet <- function(piece) tryCatch(suppressMessages(suppressWarnings(fit(piece))), error = function(e) conditionMessage(e))
    done <- tryCatch(parallel::mclapply(rev(pieces), quiet, mc.cores = threads, mc.preschedule = FALSE),
                     error = function(e) list(conditionMessage(e)))
    failed <- !vapply(done, is.data.frame, TRUE)
    if (!any(failed)) return(do.call(rbind, done))
    # The system ends a process that needs too much memory, and nothing is left of its piece. The exit status is that of a job that
    # was killed for memory, which the workflow repeats with more.
    reasons <- vapply(done[failed], function(reason) if (is.character(reason)) reason[1] else "a process was killed", "")
    if (any(grepl("was killed|cannot allocate|unable to fork", reasons))) {
        message("MPRAnalyze: probably out of memory: ", reasons[1])
        quit(save = "no", status = 137)
    }
    stop("MPRAnalyze: ", reasons[1])
}

# --- activity: one plasmid level and one factor between RNA and plasmid for every oligo, as the authors advise. With that, sums over
# all barcodes are as good as single ones, and none of them is 0
measured <- rowSums(sums[replicates$DNA]) > 0 & rowSums(sums[replicates$RNA]) > 0
if (any(measured)) {
    activity <- in_pieces(which(measured), which(measured), 200, function(rows) {
        object <- mpra_object(seq_along(rows), 1, sums[rows, ], length(rows), 1, function(place) data.frame(pool = place))
        alpha <- getAlpha(analyzeQuantification(object, dnaDesign = ~ 1, rnaDesign = ~ 1))
        data.frame(
            oligo = sums$oligo[rows[as.integer(rownames(alpha))]],
            log2FoldChange = ifelse(alpha$alpha > 0, log2(alpha$alpha), NA_real_)
        )
    })
} else {
    activity <- data.frame(oligo = character(), log2FoldChange = numeric())
}
# The test asks whether an oligo is one of the negative controls: MPRAnalyze gives no error for a single one
activity[c("mad.score", "pvalue", "padj")] <- NA_real_
control <- activity$oligo %in% sums$oligo[as.logical(sums$control)]
if (sum(control) > 2) {
    one <- matrix(1, nrow(activity), 1, dimnames = list(activity$oligo, "x"))
    # controls must be TRUE and FALSE. MPRAnalyze takes 0 and 1 for the numbers of rows, which makes the first oligo the only control
    all <- MpraObject(one, one, colAnnot = data.frame(x = 1, row.names = "x"), controls = control)
    test <- testEmpirical(all, statistic = setNames(activity$log2FoldChange, activity$oligo), twoSided = TRUE)
    activity$mad.score <- test$mad.score
    activity$pvalue <- test$pval.mad
    activity$padj <- p.adjust(test$pval.mad, "BH")
} else message("fewer than 3 negative controls: no p-values for the activities")
save(cbind(ID = oligos$ID, activity[match(oligos$oligo, activity$oligo), -1]), "activity")

# --- skew: does it help to give each allele a factor of its own? Every pool belongs to one allele.
pools <- read(given$pools)
# MPRAnalyze estimates the plasmid level of a pool from two or more plasmid replicates with reads. A pool that has one of them gets the
# level of another pool, without a message. So such pools are left out, and with a single plasmid replicate, all pools of an allele share a level.
seen <- min(2, length(replicates$DNA))
pools <- pools[rowSums(pools[replicates$DNA] > 0) >= seen & pools$oligo %in% sums$oligo[measured], ]
if (given$replicates == "summed") {
    pools$all <- rowSums(pools[replicates$RNA])
    depth["all"] <- sum(depth[replicates$RNA])
    replicates$RNA <- "all"
}
# After filtering DNA pools, drop any oligo whose surviving pools have 0 total RNA reads so a single allele does not abort a chunk
if (nrow(pools)) {
    rna_by_oligo <- tapply(rowSums(pools[replicates$RNA]), pools$oligo, sum)
    has_rna <- names(rna_by_oligo)[rna_by_oligo > 0]
    pools <- pools[pools$oligo %in% has_rna, ]
}
pools$place <- ave(pools$pool, pools$oligo, FUN = seq_along)  # without the ones that were left out
rows_of <- split(seq_len(nrow(pools)), pools$oligo)
size <- lengths(rows_of)
tests <- variants[!duplicated(variants$variant) & variants$ref %in% names(size) & variants$alt %in% names(size), ]
skew <- data.frame(variant = integer(), Log2Skew = numeric(), stat = numeric(), pvalue = numeric())
if (nrow(tests)) {
    larger <- pmax(size[tests$ref], size[tests$alt])
    skew <- in_pieces(seq_len(nrow(tests)), larger, 20, function(piece) {
        places <- max(larger[piece])
        alleles <- lapply(c(ref = "ref", alt = "alt"), function(allele) {
            names <- tests[piece, allele]
            list(test = rep(seq_along(piece), size[names]), rows = unlist(rows_of[names], use.names = FALSE))
        })
        rows <- c(alleles$ref$rows, alleles$alt$rows)
        shift <- rep(c(0, places), c(length(alleles$ref$rows), length(alleles$alt$rows)))
        object <- mpra_object(c(alleles$ref$test, alleles$alt$test), pools$place[rows] + shift, pools[rows, ], length(piece), 2 * places,
            function(place) data.frame(barcode = factor(place), allele = factor(ifelse(place > places, "alt", "ref"), c("ref", "alt"))))
        # Plasmid and RNA replicates do not belong together, so that the replicate has no place in the design of the plasmid
        fit <- analyzeComparative(object, dnaDesign = if (places > 1 && seen > 1) ~ barcode else ~ allele, rnaDesign = ~ allele,
                                  reducedDesign = ~ 1, correctControls = FALSE)
        result <- testLrt(fit)
        # A test without degrees of freedom has a p-value of 0 or 1. logFC is a natural logarithm.
        useless <- is.na(result$logFC) | result$df.test < 1
        result[useless, c("logFC", "statistic", "pval")] <- NA
        data.frame(variant = tests$variant[piece[as.integer(rownames(result))]], Log2Skew = result$logFC / log(2), stat = result$statistic, pvalue = result$pval)
    })
}
if (nrow(variants)) {
    skew$padj <- p.adjust(skew$pvalue, "BH")
    untested <- length(unique(variants$variant)) - sum(!is.na(skew$pvalue))
    if (untested) message(untested, " variants have no p-value, because the groups of barcodes of an allele are too few",
                          if (given$replicates == "summed") ". With --replicates summed, an allele needs at least two barcode pools")
    save(cbind(ID = variants$ID, skew[match(variants$variant, skew$variant), -1]), "skew")
}
