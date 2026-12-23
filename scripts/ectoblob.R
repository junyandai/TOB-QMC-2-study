# Run in a separate output directory. Each run returns both selection rules.
suppressPackageStartupMessages(library(ape))
suppressPackageStartupMessages(library(MSCquartets))
stopifnot(as.character(packageVersion("MSCquartets")) == "3.3")
a <- commandArgs(trailingOnly=TRUE)
measure <- length(a)==6 && a[6]=="--measure"
stopifnot(length(a)==5 || measure, a[3] %in% c("Bon","BBC"), a[5] %in% c("camus","level2"))
beta <- as.numeric(a[4])
stopifnot(beta %in% c(0.95,1))
set.seed(42)
genes <- read.tree(a[1])
guide <- read.tree(a[2])
guide$edge.length <- rep(1,nrow(guide$edge))
qt <- quartetTableResolved(quartetTable(genes,progressbar=FALSE),omit=FALSE)
ans <- ECToBlob(qt,guide,qType="mul",testCorrection=a[3],alpha=0.01,beta=beta,
    plot=0,omit=FALSE,lambda=0,method="MLest",smallsample="precomputed",
    smallcounts="precomputed",bootstraps=10000)
if (measure) {
    star <- ans$treeList[[2]]$numEdgeCon
    if (beta==1) stopifnot(star==0)
}
selections <- lapply(c("Early","Late"), function(rule) {
    i <- ans[[paste0("index",rule)]]
    ok <- length(i)==1 && !is.na(i) && i>=1 && i<=length(ans$treeList)
    if (ok) {
        write.tree(read.tree(text=ans$treeList[[i]]$tree),file=paste0(tolower(rule),".nwk"))
    }
    if (measure) {
        data.frame(tree_rule=tolower(rule), available=as.integer(ok), index=if(ok) i else NA_integer_,
                   alpha=0.01, beta=beta, correction=a[3], star_contracted_edges=star,
                   input_gene_trees=length(genes), package_version=as.character(packageVersion("MSCquartets")))
    }
})
if (measure) {
    # Include the original benchmark's two reports in the timed process.
    write.table(do.call(rbind,selections),"selections.tsv",sep="\t",row.names=FALSE,quote=FALSE,na="")
    writeLines(capture.output(sessionInfo()),"R-sessionInfo.txt")
}
