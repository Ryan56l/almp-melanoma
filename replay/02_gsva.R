# 在原始矩阵上用 R 官方实现独立计算所有列。只读匿名数值，保持矩阵原行序。
suppressPackageStartupMessages(library(GSVA))
stopifnot(packageVersion("GSVA") == "2.6.6")
set.seed(191101)
work <- file.path("private", "gsva_audit", "raw")
sets <- strsplit(readLines(file.path(work,"sets.tsv")), "\t", fixed=TRUE)
members <- setNames(lapply(sets,function(g) g[-1]), vapply(sets, "[", "", 1L))
stopifnot(length(members)==50L)
run <- function(project, v) {
  d <- file.path(work, project)
  u2 <- readLines(file.path(d,"u2.txt"))
  u3 <- readLines(file.path(d,"u3.txt"))
  gene <- readLines(file.path(d,paste0(v, ".genes")))
  f <- file.path(d,paste0(v,".bin"))
  vals <- readBin(f, what="numeric", n=file.size(f)/8L, size=8L, endian="little")
  stopifnot(length(vals) %% length(gene) == 0L)
  mat <- matrix(vals, nrow=length(gene), byrow=TRUE)
  stopifnot(all(is.finite(mat)), all(u2 %in% gene), all(u3 %in% u2))
  names <- paste0("row", seq_along(gene))
  rownames(mat) <- names
  colnames(mat) <- paste0("col", seq_len(ncol(mat)))
  runone <- function(state) {
    universe <- switch(state, A=u2,B=u2,C=u3,N=gene)
    fixed <- if (state=="A") u2 else u3
    genes <- lapply(members,function(g) names[match(intersect(g,fixed),gene)])
    x <- mat[gene %in% universe,,drop=FALSE]
    stopifnot(min(lengths(genes))>=15, all(unlist(genes) %in% rownames(x)))
    s <- gsva(ssgseaParam(x, genes, alpha=.25, normalize=FALSE), verbose=FALSE, BPPARAM=BiocParallel::SerialParam())
    stopifnot(identical(names(members),rownames(s)), identical(colnames(mat),colnames(s)), all(is.finite(s)))
    k <- paste0(state,if (v=="x") "1" else "2")
    out <- file.path(d,paste0(k,".raw"))
    stopifnot(!file.exists(out))
    writeBin(as.double(as.matrix(s)),out, size=8L,endian="little")
    message(project, " ", k, " rows=", nrow(x), " scores=",length(s))
    invisible(NULL)
  }
  for (state in c("A","B","C","N")) runone(state)
}
for(project in c("P","K","R")) for(v in c("x","y")) run(project,v)
data <- file.path(work,"packages.txt")
stopifnot(!file.exists(data))
writeLines(capture.output(sessionInfo()),data)
