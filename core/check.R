# 在工程目录下核对预设位置的官方原始分值
suppressPackageStartupMessages(library(GSVA))
check <- function(study,key) {
  d <- file.path('input',paste0('R_',study),key)
  readm <- function(n) as.matrix(read.table(file.path(d,n),colClasses='numeric'))
  x <- readm("matrix.txt")
  rownames(x) <- paste0('r',seq_len(nrow(x)))
  colnames(x) <- paste0('s',seq_len(ncol(x)))
  G <- strsplit(readLines(file.path(d,'sets.txt')), ' ',fixed=TRUE)
  g <- setNames(lapply(G,function(v) v[-1]),vapply(G,function(v) v[1],character(1)))
  expected <- readm('expected.txt')
  res <- gsva(ssgseaParam(x,g,normalize=FALSE,alpha=0.25),verbose=FALSE)
  err <- abs(as.matrix(res[names(g),colnames(x)])-expected)
  data.frame(cohort=study,key=key,rows=nrow(x),version=as.character(packageVersion("GSVA")),n=length(err),max_abs=max(err),above_tol=sum(err>1e-6))
}
for (study in commandArgs(trailingOnly=TRUE)) {
  out <- file.path(study,'gsva.tsv')
  stopifnot(!file.exists(out))
  tab <- do.call(rbind,lapply(c('a','b','a2','b2','a3','b3'),function(key) check(study,key)))
  print(tab)
  stopifnot(all(tab$above_tol==0))
  write.table(tab,out,quote=FALSE,row.names=FALSE,sep='\t')
}
