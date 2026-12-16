# 从冻结输入独立核对 TCGA 评分，用 GSVA 和显式患者抽样。
suppressPackageStartupMessages({library(data.table);library(GSVA)})
setDTthreads(3)
args=commandArgs(TRUE)
stopifnot(length(args)==3,!file.exists(args[3]))
i=file.path(args[1],"inputs"); o=args[2]
r=function(f)fread(file.path(i,f),showProgress=FALSE)
m=r('full_mrna_data.tsv')
s=unique(m$sampleId);g=as.character(unique(m$entrezGeneId))
x=matrix(NA_real_,length(g),length(s),dimnames=list(g,s))
x[cbind(match(m$entrezGeneId,g),match(m$sampleId,s))]=m$value
stopifnot(length(s)==472,length(g)==20339,all(is.finite(x)))
rm(m);invisible(gc());x=log2(1+x)
cv=fread(file.path(args[1],'expected/tables/S1.tsv'))[tcga==TRUE]
sets=list(core=as.character(cv[grepl('core',segment),id]),full=as.character(cv[segment!='marker',id]))
k=as.character(cv[segment=='marker',id])
map=fread(file.path(o,"background_map.tsv"),colClasses=c(entrez="character"))
en=setNames(map$ensembl,map$entrez)
t=fread(file.path(o,"S15_TCGA.tsv"))
res=list()
test=function(label,mat,ref,sets){
 a=gsva(ssgseaParam(mat,sets,normalize=FALSE,alpha=0.25,ondisk="no",verbose=FALSE),verbose=FALSE)
 avg=function(z)colMeans(mat[z,,drop=FALSE])
 std=function(z){
  w=mat[z,,drop=FALSE]
  v=matrixStats::rowSds(w)>0
  rowMeans(scale(t(w[v,,drop=FALSE])))
 }
 compute=function(w)as.numeric(cor(t(w),ref,method="spearman"))
 calc=rbind(compute(a),compute(t(sapply(sets,avg))),compute(t(sapply(sets,std))))
 target=as.matrix(t[design==label & method%in%c("ssGSEA","mean","z"),.(core,parent)])
 print(list(label,calc,max(abs(calc-target))))
 stopifnot(max(abs(calc-target))<1e-9)
 res[[label]]<<-data.table(design=label,method=c('ssGSEA','mean','z'),core=calc[,1],parent=calc[,2],max_error=apply(abs(calc-target),1,max))
 rbind(a,ref)
}
a=colMeans(x[k,])
cc=test('C_C',x,a,sets)
h=map[shared_variable==TRUE,entrez];ss=lapply(sets,intersect,h)
test1=test("shared_C_C",x[h,],a,ss)
rm(x);invisible(gc())
y=r('TCGA-SKCM.star_tpm.tsv.gz')
ind=match(s,substr(names(y),1,15))
stopifnot(!anyNA(ind),!anyDuplicated(ind))
keys=y[[1]]
Y=as.matrix(y[,..ind])
rm(y);invisible(gc())
rownames(Y)=keys
lk=setNames(keys,sub("\\..*$","",keys))
genes=function(z)unname(lk[en[z]])
mk=genes(k)
stopifnot(all(sub("\\..*$","",mk)==r("MCPcounter_genes.txt")[get("Cell population")=="Fibroblasts",get("ENSEMBL ID")]))
b=colMeans(Y[mk,])
cx=cc;cx[3,]=b
xx=test("X_X",Y,b,lapply(sets,genes))
test2=test("shared_X_X",Y[genes(h),],b,lapply(ss,genes))
rm(Y);invisible(gc())
# 以单独的随机数种子和显式重复抽样核查主要区间。
set.seed(20261216)
cl=split(seq_along(s),substr(s,1,12))
stopifnot(length(cl)==469)
delta=function(z,id){v=cor(t(z[1:2,id]),z[3,id],method="spearman");v[1]-v[2]}
bb=replicate(5000,{
 id=unlist(cl[sample.int(length(cl),length(cl),replace=TRUE)],use.names=FALSE)
 z=vapply(list(cx,cc,xx,test1,test2),delta,numeric(1),id=id)
 c(z,z[2]-z[1],z[3]-z[1])
})
q=t(apply(bb,1,quantile,probs=c(.025,.975)))
labs=c("C_X","C_C","X_X","shared_C_C","shared_X_X")
v=t[match(labs,design)]
target=rbind(as.matrix(v[,.(estimate_low,estimate_high)]),as.matrix(v[2:3,.(change_low,change_high)]))
print(q);print(max(abs(target-q)))
stopifnot(max(abs(target-q))<0.015)
dir.create(args[3])
fwrite(rbindlist(res),file.path(args[3],"GSVA.tsv"),sep="\t")
fwrite(data.table(design=c(labs,"C_C minus C_X","X_X minus C_X"),lower=q[,1],upper=q[,2],max_error=apply(abs(q-target),1,max)),file.path(args[3],"bootstrap.tsv"),sep="\t")
writeLines(capture.output(sessionInfo()),file.path(args[3],"R_environment.txt"))

