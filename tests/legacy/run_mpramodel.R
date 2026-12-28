# Run a frozen MPRAmodel.R on oligo- or barcode-level counts, exactly as the lab's
# *_analysis_sub.R wrappers did, for use as a reference ("oracle") in the test suite.
#
#   Rscript run_mpramodel.R script=MPRAmodel.R counts=counts.tsv attributes=attr.tsv \
#           condition=cond.txt proj=OL26 neg=Ctrl_neg pos=Ctrl_exp paired=T prior=F
#
# counts may be a barcode-level .count table or an oligo-level *_counts.out table. The latter is
# given one dummy barcode per oligo, for which MPRAmodel's per-oligo sum is the identity.
args <- commandArgs(trailingOnly = TRUE)
kv <- do.call(rbind, strsplit(args, "=", fixed = TRUE))
opt <- setNames(as.list(kv[, 2]), kv[, 1])
flag <- function(x, default) if (is.null(opt[[x]])) default else as.logical(opt[[x]])

attr_proj <- read.delim(opt$attributes, stringsAsFactors = F)
count_proj <- read.delim(opt$counts, stringsAsFactors = F)
if (!"Barcode" %in% colnames(count_proj)) {
  count_proj <- data.frame(Barcode = paste0("BC", seq_len(nrow(count_proj))),
                           Oligo = rownames(count_proj), count_proj, stringsAsFactors = F)
}
cond_proj <- read.delim(opt$condition, stringsAsFactors = F, row.names = 1, header = F)
colnames(cond_proj) <- "condition"

source(opt$script)
call_args <- list(count_proj, attr_proj, cond_proj, filePrefix = opt$proj,
                  negCtrlName = opt$neg, posCtrlName = opt$pos, projectName = opt$proj,
                  prior = flag("prior", F), cSkew = F, plotSave = flag("plots", T))
if (!is.null(opt$paired)) call_args$paired <- as.logical(opt$paired)
if (!is.null(opt$method)) call_args$method <- opt$method
proj_out <- do.call(MPRAmodel, call_args)
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
cat("LEGACY_MODEL_DONE\n")
