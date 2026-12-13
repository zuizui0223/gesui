#!/usr/bin/env Rscript
# Verify raw package source (not transformed), export native matrix to runner temp.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
e <- new.env(parent=emptyenv())
load(args[1],envir=e)
stopifnot(exists("lakeWAplanktonRaw",envir=e,inherits=FALSE))
x <- get("lakeWAplanktonRaw",envir=e)
stopifnot(is.matrix(x)||is.data.frame(x),nrow(x)==396,ncol(x)>=10)
stopifnot(!is.null(colnames(x)),!anyDuplicated(colnames(x)))
cat("RAW_COLUMNS ",paste(colnames(x),collapse=" | "), "\n")
cat("RAW_DIM ",paste(dim(x),collapse=" x "), "\n")
print(sapply(as.data.frame(x),function(z) sum(is.na(z))))
write.csv(x,args[2],row.names=FALSE,na="NA")
