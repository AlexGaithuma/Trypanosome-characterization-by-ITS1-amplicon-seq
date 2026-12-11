args <- commandArgs(TRUE)
stopifnot(length(args)==3)
library(lulu)
x <- read.delim(args[1], row.names=1, check.names=FALSE)
m <- read.delim(args[2], header=FALSE, stringsAsFactors=FALSE)
if(nrow(x)<2 || nrow(m)==0) {write.table(x,args[3],sep="\t",quote=FALSE,col.names=NA); quit(save="no")}
z <- lulu(x,m,minimum_match=97,minimum_relative_cooccurence=0.95,minimum_ratio=1,minimum_ratio_type="min")
write.table(z$curated_table,args[3],sep="\t",quote=FALSE,col.names=NA)
