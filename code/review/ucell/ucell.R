# 用官方实现核对评分及患者层面检验。只输出汇总量，无样本标识。
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(2L,3L,4L,5L))
s <- args[1]; dest <- args[2]
stopifnot(!file.exists(dest),dir.create(dest, recursive=TRUE))
if(length(args)==5) .libPaths(c(args[5],.libPaths()))
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
set.seed(20261216)
options(digits=17)
tol <- 1e-12
readS <- function(i) fread(file.path(s,paste0('S',i,'.tsv')),sep='\t')
z <- readS(11); ref <- readS(12)
ku <- 2*(22*1500-253); ka <- 1185*22-253
stopifnot(nrow(z)==124,uniqueN(z$patient)==19,!anyDuplicated(z[,.(patient,celltype)]),sum(z$cells)==4645)
# 每个中位数都可以还原为分子的半整数，避免文本小数误差改变并列秩。
restore <- function(v,den) {
 x <- round(2*v*den)/2
 stopifnot(max(abs(x/den-v))<tol)
 x
}
z[,u:=restore(U,ku)]
z[,a:=restore(A,ka)]
res <- list()
add <- function(item,value) res[[item]] <<- if(is.numeric(value)) sprintf('%.17g',value) else as.character(value)
add('absolute_tolerance',tol)
if(length(args)>=3){
 stopifnot(as.character(packageVersion('UCell'))=='2.16.0')
 add('UCell_version',as.character(packageVersion('UCell')))
 p <- args[3]
 con <- gzfile(p,'rt'); ann <- strsplit(readLines(con,n=4),'\t'); close(con)
 d <- data.table(cell=ann[[1]][-1],patient=ann[[2]][-1],mal=as.integer(ann[[3]][-1]),subtype=as.integer(ann[[4]][-1]))
 d[,celltype:=ifelse(mal==2,'Malignant',ifelse(mal==0,'Unresolved',c('other_0','T','B','Macrophage','Endothelial','CAF','NK')[subtype+1]))]
 stopifnot(nrow(d)==4645,uniqueN(d$patient)==19,!anyDuplicated(d$cell),!anyNA(d))
 m <- fread(p,skip=4,header=FALSE,sep='\t',showProgress=FALSE)
 genes <- toupper(m[[1]]); X <- as.matrix(m[,-1]);rm(m);invisible(gc())
 rownames(X) <- genes;colnames(X) <- d$cell
 o <- order(-rowMeans(X))
 X <- X[sort(o[!duplicated(genes[o])]),,drop=FALSE]
 core <- readS(1)[grepl('^core($|\\+)',segment),symbol]
 stopifnot(identical(dim(X),c(23684L,4645L)),all(is.finite(X)),length(core)==22,!anyDuplicated(core),all(core %in% rownames(X)))
 add('gene_rows',nrow(X));add('genes_in_signature',length(core));add('cells',ncol(X))
 add('patients',uniqueN(d$patient));add('CAF_cells',sum(d$celltype=='CAF'))
 # 与原版 cells.R 相同的全矩阵秩和定义。参考分数以冻结整数分子为准。
 ix <- match(core,rownames(X))
 impl <- apply(X,2,function(x)1-(sum(pmin(frank(-x,ties.method='average')[ix],1500))-253)/(22*1500-253))
 nums <- round(impl*ku)
 stopifnot(max(abs(impl-nums/ku))<tol)
 if(length(args)>=4){
  old <- fread(args[4],sep='\t',colClasses=c(cell='character',patient='character'))
  stopifnot(!anyDuplicated(old$cell),setequal(old$cell,d$cell))
  old <- old[match(d$cell,old$cell)]
  stopifnot(all(old$patient==d$patient),all(old$celltype==d$celltype),all(old$U_den==ku),all(old$U_num==nums))
  add('archived_numerators_matched',sum(old$U_num==nums))
 }
 cat("Calling official UCell for",ncol(X),"cells\n")
 pkg <- UCell::ScoreSignatures_UCell(matrix=X,features=list(core=core),maxRank=1500,
     name='_UCell',chunk.size=100,missing_genes='impute',ties.method='average',
     ncores=1,BPPARAM=BiocParallel::SerialParam())
 stopifnot(!anyDuplicated(rownames(pkg)),setequal(rownames(pkg),d$cell),ncol(pkg)==1)
 score <- as.numeric(pkg[match(d$cell,rownames(pkg)),1])
 stopifnot(all(is.finite(score)))
 diff <- abs(score-nums/ku)
 add('scores_within_tolerance',sum(diff<=tol)); add('max_abs_vs_frozen_fraction',max(diff))
 add('mean_abs_vs_frozen_fraction',mean(diff));add('max_abs_vs_direct_formula',max(abs(score-impl)))
 add('matching_integer_numerators',sum(round(score*ku)==nums))
 add('spearman_rho',cor(score,nums,method='spearman'))
 print(unlist(res))
 stopifnot(all(diff<=tol),all(round(score*ku)==nums))
 d[,id:=sprintf('P%02d',match(patient,unique(patient)))]
 d[,official:=score]
 med <- d[,.(n=.N,raw=median(official),nu=median(round(official*ku))),by=.(patient=id,celltype)]
 j <- merge(z,med,by=c('patient','celltype'),sort=FALSE)
 stopifnot(nrow(j)==nrow(z),all(j$n==j$cells),all(j$nu==j$u),max(abs(j$raw-j$U))<=tol)
 add('S11_medians_matched',nrow(j));add('max_abs_vs_printed_S11',max(abs(j$raw-j$U)))
 z <- j[,u:=nu]
}
# A 组沿用 S11 的 AUCell 中位数。对非零患者内差值穷举符号，两个方法共享一次 BH 校正。
b <- rbindlist(lapply(c("U","A"),function(k){
 den <- if(k=='U')ku else ka
 rbindlist(lapply(setdiff(unique(z$celltype),'Malignant'),function(ct){
   pair <- merge(z[celltype=="Malignant"],z[celltype==ct],by='patient')
   v <- pair[[paste0(tolower(k),'.x')]]-pair[[paste0(tolower(k),'.y')]]
   keep <- pair$cells.x>=5 & pair$cells.y>=5
   w <- v[v!=0];r <- rank(abs(w),ties.method="average")
   null <- Reduce(function(x,y)c(x+y,x-y),r,init=0)
   data.table(method=k,comparator=ct,paired=length(v),nonzero=length(w),difference=median(v)/den,
      p=mean(abs(null)>=abs(sum(r*sign(w)))),min5_n=sum(keep),min5_difference=median(v[keep])/den)
 }))
}))
b[,q:=p.adjust(p,'BH')]
setkey(b,method,comparator);setkey(ref,method,comparator)
stopifnot(nrow(b)==16,nrow(ref)==16,identical(ref$method,b$method),identical(b$comparator,ref$comparator))
for(n in setdiff(names(ref),c("method","comparator"))){
 stopifnot(identical(is.na(b[[n]]),is.na(ref[[n]])))
 err <- max(abs(b[[n]]-ref[[n]]),na.rm=TRUE)
 add(paste0('max_abs_vs_printed_S12_',n),err)
 stopifnot(err<=tol)
}
add('S12_U_tests',sum(b$method=='U'));add('S12_BH_family',nrow(b))
for(n in c("paired","difference","p","q","min5_n","min5_difference"))add(paste0('U_CAF_',n),b[method=='U' & comparator=='CAF'][[n]])
out <- data.table(metric=names(res),value=unname(unlist(res)))
fwrite(out,file.path(dest,'metrics.tsv'),sep='\t')
fwrite(b,file.path(dest,'replayed_S12.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(dest,'session.txt'))
print(b[comparator=='CAF'])
cat("PASS\n")
