# Reference ("oracle") values for mprasuite.deseq, written with 17 significant digits.
#
# Run it in the container that produced the ENCODE model files (R 4.1.2, DESeq2 1.34.0, locfit 1.5-9.4,
# OpenBLAS 0.3.8), on a processor with AVX-512 and with
#   OPENBLAS_CORETYPE=SkylakeX OPENBLAS_NUM_THREADS=4
# Both settings change the last digits, and through the dispersion search up to the fourth. These are the
# ones that reproduce the released files of OL26.
#
# Fit one model and dump every intermediate:
#   Rscript stats_oracle.R mode=deseq out=DIR counts=counts.tsv samples=samples.tsv formula='~ condition' \
#           [only=condition,A549[,N]] [size_factors=X] [dispersions=X] [fit_type=mean] \
#           [pair='condition,A549,DNA;condition,K562,DNA'] [name=COEF] [versus=COEF1,COEF2]
#     counts        genes x samples, row names in the first column
#     samples       one row per column of counts; every column is a factor, levels in order of appearance
#     only          use the samples with this level of this factor, or the first N of them
#     size_factors  a file with one number per line, or numbers separated by commas (recycled); estimated
#                   when absent
#     dispersions   likewise; the Wald test then uses them instead of the estimates
#     fit_type      trend of the dispersions, "local" if absent
#     pair          results(contrast = c(factor, level, reference)), several separated by ';'
#     name          results(name = COEF)
#     versus        results(contrast = list(COEF1, COEF2))
#
# Dump the R functions that DESeq2 and MPRAmodel rely on, evaluated on fixed inputs:
#   Rscript stats_oracle.R mode=numerics out=DIR
args <- commandArgs(trailingOnly = TRUE)
opt <- setNames(as.list(sub("^[^=]*=", "", args)), sub("=.*$", "", args))
stopifnot(!is.null(opt$mode), !is.null(opt$out))
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)

num <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", as.numeric(x)))
write_columns <- function(columns, file) {
  text <- lapply(columns, function(x) if (is.character(x)) x else num(x))
  write.table(as.data.frame(text, check.names = FALSE, stringsAsFactors = FALSE),
              file.path(opt$out, file), sep = "\t", quote = FALSE, row.names = FALSE)
}

numbers <- function(x, n) {
  rep_len(if (file.exists(x)) scan(x, quiet = TRUE) else as.numeric(strsplit(x, ",")[[1]]), n)
}

deseq <- function() {
  suppressMessages(library(DESeq2))
  counts <- as.matrix(read.delim(opt$counts, row.names = 1, check.names = FALSE))
  samples <- read.delim(opt$samples, colClasses = "character")
  if (!is.null(opt$only)) {
    level <- strsplit(opt$only, ",")[[1]]
    keep <- which(samples[[level[1]]] == level[2])
    if (length(level) == 3) keep <- head(keep, as.integer(level[3]))
    counts <- counts[, keep]
    samples <- samples[keep, , drop = FALSE]
  }
  for (column in colnames(samples)) {
    samples[[column]] <- factor(samples[[column]], levels = unique(samples[[column]]))
  }
  stopifnot(nrow(samples) == ncol(counts))
  dds <- DESeqDataSetFromMatrix(counts, samples, as.formula(opt$formula))
  if (is.null(opt$size_factors)) {
    dds <- estimateSizeFactors(dds)
  } else {
    sizeFactors(dds) <- numbers(opt$size_factors, ncol(dds))
  }
  write_columns(list(size_factor = sizeFactors(dds)), "size_factors.tsv")
  design <- stats::model.matrix(design(dds), as.data.frame(colData(dds)))
  write_columns(as.data.frame(design, check.names = FALSE), "design.tsv")

  if (is.null(opt$dispersions)) {
    fit_type <- if (is.null(opt$fit_type)) "local" else opt$fit_type
    dds <- estimateDispersions(dds, fitType = fit_type)
    if (fit_type == "local") {
      trend <- environment(dispersionFunction(dds))$fit
      vertices <- trend$eva$xev
      write_columns(list(log_mean = vertices, log_dispersion = predict(trend, data.frame(logMeans = vertices))),
                    "trend_vertices.tsv")
    }
    write_columns(list(prior_var = attr(dispersionFunction(dds), "dispPriorVar"),
                       var_log_disp_ests = attr(dispersionFunction(dds), "varLogDispEsts")), "globals.tsv")
    m <- mcols(dds)
    write_columns(list(base_mean = m$baseMean, base_var = m$baseVar, gene_est = m$dispGeneEst,
                       gene_iterations = m$dispGeneIter, fit = m$dispFit, map = m$dispMAP,
                       map_iterations = m$dispIter, final = m$dispersion, outlier = m$dispOutlier),
                  "dispersions.tsv")
  } else {
    dds <- DESeq2:::getBaseMeansAndVariances(dds)
    dispersions(dds) <- numbers(opt$dispersions, nrow(dds))
  }

  dds <- nbinomWaldTest(dds)
  m <- mcols(dds)
  coefs <- resultsNames(dds)
  columns <- list(dispersion = m$dispersion, iterations = m$betaIter, converged = m$betaConv)
  for (j in seq_along(coefs)) {
    columns[[paste0("beta_", j - 1)]] <- m[[coefs[j]]]
    columns[[paste0("se_", j - 1)]] <- m[[paste0("SE_", coefs[j])]]
  }
  write_columns(columns, "wald.tsv")
  writeLines(coefs, file.path(opt$out, "coefficients.txt"))

  dump_results <- function(label, ...) {
    res <- results(dds, ..., cooksCutoff = FALSE, independentFiltering = FALSE)
    write_columns(list(lfc = res$log2FoldChange, se = res$lfcSE, stat = res$stat, pvalue = res$pvalue,
                       padj = res$padj), paste0("results_", label, ".tsv"))
  }
  if (!is.null(opt$pair)) for (pair in strsplit(strsplit(opt$pair, ";")[[1]], ",")) {
    dump_results(pair[2], contrast = pair)
  }
  if (!is.null(opt$name)) dump_results("name", name = opt$name)
  if (!is.null(opt$versus)) {
    dump_results("versus", contrast = as.list(strsplit(opt$versus, ",")[[1]]))
  }
}

numerics <- function() {
  # special functions, over the ranges the model visits (dispersions 1e-9..30, counts to 1e6)
  x <- c(1e-9, 1e-4, 0.033, 0.1, 0.5, 0.75, 1, 1.5, 2, 3.3, 7.999, 9.5, 10, 10.0001, 12.7, 55, 171, 1234.5,
         98765.4321, 4934720, 4934721.5, 1e8, 1e8 + 17, 1e9 + 0.25, 1e12, 3e15)
  write_columns(list(x = x, lgamma = lgamma(x), digamma = digamma(x), trigamma = trigamma(x)), "gamma.tsv")
  # the last two lines of arguments are rounded differently by glibc 2.31, which this R uses, and by later versions
  x <- c(-1 + 1e-12, -0.9999999, -0.75, -0.5, -0.4999999, -0.29, -1e-10, -1e-20, 1e-10, 0.41, 0.42, 1, 1.0000001, 7.3, 1e9,
         -0.9190823, -0.625321, -0.3672769, -0.3191347, -0.2974378, -0.2717515, -0.2283332, -0.1944275,
         0.1754298, 0.2801531, 0.3836064, 0.4348324, 0.4425393)
  write_columns(list(x = x, log1p = log1p(x)), "log1p.tsv")
  set.seed(4)
  x <- c(1, 2, 0.5, 1e-300, 1e300, 1 - 2^-53, 1 + 2^-52, 0.9576, 0.95761, 1.04427, 1.04428, 1:20, runif(400, 0.9, 1.1), 2^runif(1000, -8, 8))
  write_columns(list(x = x, log2 = log2(x)), "log2.tsv")
  z <- c(0, 1e-20, 0.3, 0.67448975, 0.6745, 1.96, 5.6, 5.7, 12.3, 30, 37.5, 38.4, 40)
  write_columns(list(z = z, upper = pnorm(z, lower.tail = FALSE)), "pnorm.tsv")
  p <- c(1e-300, 1e-20, 1e-12, 2e-11, 1e-5, 0.02, 0.0749, 0.075, 0.3, 0.5, 0.77, 0.925, 0.9251, 0.999999)
  write_columns(list(p = p, q = qnorm(p)), "qnorm.tsv")
  nb <- expand.grid(x = c(0, 1, 2, 7, 150, 30000, 2e6), size = c(1/30, 0.1, 1, 33.3, 1e4, 1e8),
                    mu = c(0.5, 1, 3.7, 149, 29000.5, 1e6))
  nb$log_density <- dnbinom(nb$x, size = nb$size, mu = nb$mu, log = TRUE)
  write_columns(nb, "dnbinom.tsv")
  # R has five ways to compute it, and the choice depends on both arguments
  st <- expand.grid(t = -c(0, 1e-8, 0.01, 10^seq(-1.5, 2, by = 0.07), 2.0001, 1e3, 1e8), df = c(1:12, 15, 16, 20, 29:32, 40, 100, 400))
  st$lower <- pt(st$t, st$df)
  write_columns(st, "pt.tsv")

  # the random stream of estimateDispersionsPriorVar: every 997th value of each block
  every <- seq(1, 1e4, by = 997)
  streams <- list()
  for (df in 1:3) {
    set.seed(2)
    for (block in 1:3) {
      chi <- rchisq(1e4, df = df)
      normal <- rnorm(1e4, 0, sqrt((block - 1) / 3))
      streams[[length(streams) + 1]] <-
        data.frame(df = df, block = block, index = every - 1, chisq = chi[every], normal = normal[every])
    }
  }
  write_columns(do.call(rbind, streams), "random.tsv")

  # loess as used there: 200 equally spaced points, span 0.2, predicted on 1000
  grid <- seq(from = 0, to = 8, length = 200)
  y <- (grid - 3.1)^2 / 10 + 0.05 * sin(17 * grid)
  fine <- seq(from = 0, to = 8, length = 1000)
  write_columns(list(x = fine, fitted = predict(loess(y ~ grid, span = .2), fine)), "loess.tsv")

  # density(): location of the maximum, on samples that exercise each bandwidth branch
  set.seed(11)
  samples <- list(normal = rnorm(500), skewed = rexp(300)^2, wide = c(rnorm(400, 0.2, 0.3), 17.2),
                  missing = c(NA, rnorm(50), NA), tied = c(rep(0, 60), 1, 2), three = c(-1, 3, 3.5))
  set.seed(157) # two almost equal peaks, so that the spacing of the kernel decides
  samples$two_peaks <- rnorm(80)
  modes <- sapply(samples, function(s) {
    d <- density(s, na.rm = TRUE)
    d$x[which.max(d$y)]
  })
  bandwidths <- sapply(samples, function(s) density(s, na.rm = TRUE)$bw)
  write_columns(list(sample = rep(names(samples), lengths(samples)), value = unlist(samples, use.names = FALSE)),
                "density_input.tsv")
  write_columns(list(sample = names(samples), bandwidth = bandwidths, mode = modes), "density.tsv")

  # L-BFGS-B without and with active bounds (the examples of ?optim), and with a first step that is too short
  rosenbrock <- function(x) 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
  chained <- function(x) sum(c(1, rep(4, length(x) - 1)) * (x - c(1, x[-length(x)])^2)^2)
  flat <- function(x) sum(0.01 * (x - c(3, -2))^2 + 1e-4 * (x^2)^2)
  minimum <- function(start, f, lower, upper) {
    solution <- optim(start, f, method = "L-BFGS-B", lower = lower, upper = upper)
    stopifnot(solution$convergence == 0)
    solution$par
  }
  solutions <- list(free = minimum(c(-1.2, 1), rosenbrock, -30, 30), bounded = minimum(rep(3, 25), chained, 2, 4),
                    flat = minimum(c(0, 0), flat, -30, 30))
  write_columns(list(problem = rep(names(solutions), lengths(solutions)), x = unlist(solutions, use.names = FALSE)),
                "optim.tsv")

  # multiple testing with ties and missing values; paired t test
  pv <- c(0.01, NA, 0.01, 0.2, 0.04, 1, 0.5, 3e-9, 0.04, NA, 0.03)
  write_columns(list(p = pv, BH = p.adjust(pv, "BH"), bonferroni = p.adjust(pv, "bonferroni")), "p_adjust.tsv")
  set.seed(5)
  a <- matrix(rnorm(40, 1, 1), 8)
  b <- a - matrix(rnorm(40, rep(c(0, .1, 1, 5), 2), .3), 8)
  b[3, 2] <- NA
  tests <- lapply(1:8, function(i) t.test(a[i, ], b[i, ], var.equal = FALSE, paired = TRUE))
  columns <- as.list(as.data.frame(cbind(a, b)))
  names(columns) <- c(paste0("a", 1:5), paste0("b", 1:5))
  columns$statistic <- sapply(tests, function(t) t$statistic)
  columns$pvalue <- sapply(tests, function(t) t$p.value)
  write_columns(columns, "t_test.tsv")
}

switch(opt$mode, deseq = deseq(), numerics = numerics(), stop("unknown mode ", opt$mode))
version <- function(package) paste0(package, "=", packageVersion(package))
writeLines(c(args[!grepl("^out=", args)], paste0("R=", getRversion()), version("DESeq2"), version("locfit"),
             paste0("BLAS=", basename(extSoftVersion()[["BLAS"]])),
             paste0(c("OPENBLAS_CORETYPE", "OPENBLAS_NUM_THREADS"), "=",
                    Sys.getenv(c("OPENBLAS_CORETYPE", "OPENBLAS_NUM_THREADS")))), file.path(opt$out, "run.txt"))
