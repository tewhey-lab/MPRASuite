# Run a frozen MPRAmodel.R on the golden input with a fixed date in the file names.
#   Rscript run_legacy.R MPRAmodel.R attributes.tsv 'extra = arguments, of = MPRAmodel' [replicates,to,leave,out]
# Unlike tests/legacy/run_mpramodel.R this accepts every argument of MPRAmodel, and it keeps the
# tables of runs that stop in the plotting code (exclList does).
args <- commandArgs(trailingOnly = TRUE)
input <- file.path(Sys.getenv("GOLDEN"), "input")
counts <- read.delim(gzfile(file.path(input, "library.count.gz")), stringsAsFactors = F)
attributes <- read.delim(file.path(input, args[2]), stringsAsFactors = F)
condition <- read.delim(file.path(input, "condition.txt"), stringsAsFactors = F, row.names = 1, header = F)
colnames(condition) <- "condition"
condition <- condition[!rownames(condition) %in% strsplit(paste(args[4]), ",")[[1]], , drop = F]
source(args[1])
fileDate <- function() "20000101"
extra <- if (length(args) > 2) eval(parse(text = paste0("list(", args[3], ")"))) else list()
result <- try(do.call(MPRAmodel, c(list(counts, attributes, condition, filePrefix = "LIB", projectName = "LIB",
                                        prior = F, cSkew = F), extra)))
if (inherits(result, "try-error")) message("stopped after writing: ", paste(list.files("results"), collapse = " "))
