# 单细胞表达矩阵分块计算，保留提交者注释
library(data.table)
setDTthreads(3)
dest=commandArgs(TRUE)[1]
out=function(x,n){
 p=file.path(dest,paste0(n,'.tsv'))
 stopifnot(!file.exists(p))
 fwrite(x,p,sep='\t',na='NA')
}
readgmt=function(p)lapply(strsplit(readLines(p),'\t'),function(v)v[-c(1,2)])
suppressPackageStartupMessages(library(AUCell))
set.seed(20261213)
p='inputs/GSE72056.txt.gz'
con=gzfile(p,'rt'); ann=strsplit(readLines(con,n=4),'\t');close(con)
d=data.table(cell=ann[[1]][-1],patient=ann[[2]][-1],mal=as.integer(ann[[3]][-1]),subtype=as.integer(ann[[4]][-1]))
d[,celltype:=ifelse(mal==2,'Malignant',ifelse(mal==0,'Unresolved',c('other_0','T','B','Macrophage','Endothelial','CAF','NK')[subtype+1]))]
stopifnot(nrow(d)==4645,uniqueN(d$patient)==19,!anyDuplicated(d$cell),!anyNA(d))
m=fread(p,skip=4,header=FALSE,sep='\t',showProgress=FALSE)
genes=toupper(m[[1]]);X=as.matrix(m[,-1]);rm(m);invisible(gc())
rownames(X)=genes;colnames(X)=d$cell
print(c(dim(X),sum(duplicated(genes)),min(colSums(X>0))))
stopifnot(all(is.finite(X)),ncol(X)==nrow(d))
# 重复符号保留行均值较高者
if(anyDuplicated(genes)){
 o=order(-rowMeans(X));X=X[sort(o[!duplicated(genes[o])]),,drop=FALSE]
}
a=readgmt('inputs/ALMP_gene_set_v1.gmt')
gs=list(core=a[[1]])
sig=lapply(gs,intersect,rownames(X));print(lengths(sig))
out(data.table(set=rep(names(gs),lengths(gs)),symbol=unlist(gs,use.names=FALSE),included=unlist(gs,use.names=FALSE)%in%rownames(X)),'sc_coverage')
ix=lapply(sig,match,table=rownames(X))
# 独立实现正向 UCell 秩和公式，按平均秩处理并列值
u=function(v){
 ranks=pmin(frank(-v,ties.method='average'),1500)
 vapply(ix,function(i){n=length(i);low=n*(n+1)/2;1-(sum(ranks[i])-low)/(n*1500-low)},0.0)
}
u1=matrix(apply(X,2,u),ncol=1,dimnames=list(NULL,'core'))
auc=do.call(cbind,lapply(split(seq_len(ncol(X)),ceiling(seq_len(ncol(X))/400)),function(ii){
 ranks=AUCell_buildRankings(X[,ii,drop=FALSE],plotStats=FALSE,verbose=FALSE)
 getAUC(AUCell_calcAUC(sig,ranks,aucMaxRank=ceiling(.05*nrow(X)),verbose=FALSE))
}))
stopifnot(identical(colnames(auc),d$cell))
for(k in names(gs)){
 d[[paste0('U_',k)]]=u1[,k];d[[paste0('A_',k)]]=as.numeric(auc[k,])
}

stopifnot(length(sig$core)==22)
# 整数分子保存离散评分，避免输出精度干扰并列秩
ku=2*(1500*22-253);ka=ceiling(nrow(X)*.05)*22-253
d[,U_num:=round(U_core*ku)]
d[,A_num:=round(A_core*ka)]
stopifnot(max(abs(d$U_num/ku-d$U_core))<1e-12,max(abs(d$A_num/ka-d$A_core))<1e-12)
out(d[,.(cell,patient,celltype,U_num,A_num,U_den=ku,A_den=ka)],'cells')
z=d[,.(cells=.N,U_num=median(U_num),A_num=median(A_num)),by=.(patient,celltype)]
out(z[,.(patient,celltype,cells,U=U_num/ku,A=A_num/ka)],'tables/S11')
tests=list()
for(k in c('U_num','A_num')){
 den=if(k=='U_num')ku else ka
 for(ct in setdiff(unique(z$celltype),'Malignant')){
  v=merge(z[celltype=='Malignant'],z[celltype==ct],by='patient')
  s=v[[paste0(k,'.x')]]-v[[paste0(k,'.y')]]
  ix=v$cells.x>=5 & v$cells.y>=5
  w=s[s!=0];r=rank(abs(w));D=abs(sum(r*sign(w)));null=0
  for(t in r)null=c(null+t,null-t)
  tests[[paste(k,ct)]]=data.table(method=substr(k,1,1),comparator=ct,paired=length(s),nonzero=length(r),difference=median(s)/den,p=mean(abs(null)>=D),min5_n=sum(ix),min5_difference=median(s[ix])/den)
 }
}
b=rbindlist(tests)
stopifnot(nrow(b)==16)
b[,q:=p.adjust(p,'BH')]
out(b,'tables/S12')
print(b)
print(sessionInfo())
