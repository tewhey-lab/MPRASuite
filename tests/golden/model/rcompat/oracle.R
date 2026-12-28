# What R makes of doubles.txt, ids.txt and columns.tsv. Run in this directory:  Rscript oracle.R
x <- as.numeric(readLines("doubles.txt"))
dir.create("expected", showWarnings = FALSE)
write.table(data.frame(x), "expected/doubles.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
ids <- readLines("ids.txt")
writeLines(ids[order(ids)], "expected/ids.txt")
write.table(read.delim("columns.tsv", stringsAsFactors = FALSE), "expected/columns.tsv", quote = FALSE, sep = "\t",
            row.names = FALSE)
