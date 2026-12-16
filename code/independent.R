# 独立验证走 R 的原生 GSVA 路径，直接从 Xena 表达表取八行
suppressPackageStartupMessages({library(data.table);library(GSVA)})
setDTthreads(3)
O=commandArgs(TRUE)[1];stopifnot(dir.exists(O))
rd=function(n)fread(file.path(O,paste0(n,'.tsv')),showProgress=FALSE)
test=list()
check=function(key,x,y,tol=1e-10){
 stopifnot(length(x)>0,length(x)==length(y))
 err=max(abs(x-y));print(list(key,err))
 stopifnot(is.finite(err),err<tol)
 test[[key]]=data.table(check=key,n=length(x),max_error=err,tolerance=tol)
 assign("test",test,envir=.GlobalEnv)
}
d=rd('main_scores')
key=c(COL1A1='ENSG00000108821',COL3A1='ENSG00000168542',COL6A1='ENSG00000142156',COL6A2='ENSG00000142173',DCN='ENSG00000011465',GREM1='ENSG00000166923',PAMR1='ENSG00000149090',TAGLN='ENSG00000149591')
a=rd('tables/S2')
stopifnot(identical(a$ensembl,unname(key[a$symbol])),all(a$matched))
x=fread('inputs/TCGA-SKCM.star_tpm.tsv.gz')
k=sub('\\..*$','',x[[1]])
stopifnot(all(table(factor(k[k%in%key],levels=key))==1))
v=d$vial
y=as.matrix(x[match(key,k),..v])
check('marker_values',t(y),as.matrix(rd('marker_values')[,names(key),with=FALSE]))
check('mean',colMeans(y),d$fib)
set.seed(1602)
o=sample.int(length(k))
check('shuffle',colMeans(as.matrix(x[o[match(rev(key),k[o])],..v])),d$fib)
rm(x);invisible(gc())
m=fread('inputs/full_mrna_data.tsv')
s=unique(m$sampleId);g=as.character(unique(m$entrezGeneId))
X=matrix(NA_real_,length(g),length(s),dimnames=list(g,s))
X[cbind(match(m$entrezGeneId,g),match(m$sampleId,s))]=m$value
stopifnot(identical(s,d$sample),all(is.finite(X)))
rm(m);invisible(gc());X=log2(1+X)
readgmt=function(f)lapply(strsplit(readLines(f),'\t'),function(x)x[-c(1,2)])
mp=fread('inputs/map_symbol2entrez_all.tsv',colClasses='character')
map=setNames(mp$entrez,mp$gene_symbol)
gs=readgmt('inputs/ALMP_gene_set_v1.gmt')
l=lapply(gs, function(i)intersect(map[i],g))
pos=lapply(readgmt('inputs/positive_controls_MSigDB_2025.1.Hs.gmt'),intersect,g)
markers=as.character(a$entrez)
q=list(core=l[[1]],full=l[[6]],noncore=setdiff(l[[6]],l[[1]]),pathway=l[[2]],effectors=l[[3]],core_pathway=union(l[[1]],l[[2]]),core_effectors=union(l[[1]],l[[3]]),EMT=pos[[1]],ECM=pos[[2]],EMT_clean=setdiff(pos[[1]],markers),ECM_clean=setdiff(pos[[2]],markers))
for(z in gs[[1]])q[[paste0('omit_',z)]]=setdiff(q$core,map[z])
q$omit_pair=setdiff(q$core,map[c('RARRES2','SERPINE1')])
b=rd('modules')
stopifnot(identical(names(q),names(b)[-1]))
refs=rd('reference_sets');refd=rd('reference_draws')
stopifnot(all(refs$pool==refd$pool),all(refs$draw==refd$draw))
for(j in seq_len(nrow(refs))){
 ids=strsplit(refs$drawn_entrez[j],' ',fixed=TRUE)[[1]]
 inside=refs$pool[j]=='within'
 stopifnot(!anyDuplicated(ids),!any(ids%in%markers),if(inside)all(ids%in%q$noncore) else !any(ids%in%q$full))
 if(refs$pool[j]=='expanded')ids=c(q$core,ids)
 stopifnot(length(ids)==refd$size[j])
 if(j%%500==1)q[[paste0('ref',j)]]=ids
}
S=gsva(ssgseaParam(X,q,normalize=FALSE),verbose=FALSE)
check('GSVA_raw',S[names(b)[-1],],t(as.matrix(b[,-1])),1e-6)
check('GSVA_ranks',t(apply(S[names(b)[-1],],1,rank)),t(apply(as.matrix(b[,-1]),2,rank)))
j=seq(1,nrow(refs),500)
check('reference_subset',apply(S[paste0('ref',j),],1,cor,y=d$fib,method='spearman'),refd$rho[j])
for(tag in c('GSE46517','GSE65904')){
 f=rd(paste0(tag,'_scores'))[startsWith(cohort,'TCGA')]
 bg=as.character(rd(paste0(tag,'_universe'))$entrez)
 cv=rd('tables/S1');use=cv[[paste0(tag,'_used')]]
 ii=as.character(cv$id[use]);m=X[bg,f$sample];h=lapply(q[1:2],intersect,ii)
 sc=gsva(ssgseaParam(m,h,normalize=FALSE),verbose=FALSE)
 check(paste0(tag,'_TCGA'),sc,t(as.matrix(f[,.(core,full)])),1e-6)
 check(paste0(tag,'_markers'),colMeans(m[markers,]),f$fib)
}
stat=function(x,i=seq_len(nrow(x))){
 a=cor(x$core[i],x$fib[i],method='spearman');b=cor(x$full[i],x$fib[i],method='spearman')
 c(a,b,a-b)
}
groups=split(seq_len(nrow(d)),d$patient)
set.seed(161234)
draws=replicate(5000,stat(d,unlist(groups[sample.int(length(groups),replace=TRUE)])))
main=rd('tables/S3')[1:3]
check('primary',stat(d),main$estimate)
check('new_seed_CI',apply(draws,1,quantile,c(.025,.975)),rbind(main$low,main$high),.015)
for(i in c(9,10)){
 b=rd(paste0('tables/S',i));z=rd(if(i==9)'GSE65904_scores' else 'GSE46517_scores')
 for(n in unique(z$cohort)){
  lab=if(startsWith(n,'TCGA'))if(i==9)'TCGA 06' else 'TCGA 06+07' else n
  check(n,stat(z[cohort==n]),b[group==lab & method=='ssGSEA',estimate])
 }
}
pu=merge(d,rd('purity_link')[is.finite(purity)],by=c('sample','vial'))
res=qr.resid(qr(cbind(1,rank(pu$purity))),sapply(pu[,.(core,full,fib)],rank))
aa=cor(res)[1:2,3]
check('purity',c(aa,aa[1]-aa[2]),rd('tables/S4')[method=='adjusted',estimate])
s=rd('tables/S12')
check('BH',p.adjust(s$p,'BH'),s$q)

# 重新独立使用 R 显式抽取患者，并在同一序列上计算方法差
ext=rd('GSE65904_scores')
a=ext[cohort=='TCGA_GSE65904'];b=ext[cohort=='GSE65904']
stopifnot(!anyDuplicated(a$patient),!anyDuplicated(b$patient))
mstat=function(x,idx){
 v=as.matrix(x[idx,.(core,full,core_log,full_log,core_z,full_z,fib)])
 r=as.numeric(cor(v[,1:6],v[,7],method='spearman'))
 delta=r[c(1,3,5)]-r[c(2,4,6)]
 delta[1]-delta[2:3]
}
joint=function()mstat(a,sample.int(nrow(a),replace=TRUE))-mstat(b,sample.int(nrow(b),replace=TRUE))
set.seed(17092)
boots=replicate(5000,joint())
int=rd('tables/S9')[metric=='interaction']
check('paired_method_interaction',mstat(a,seq_len(nrow(a)))-mstat(b,seq_len(nrow(b))),int$estimate)
check('paired_method_interval_new_seed',apply(boots,1,quantile,c(.025,.975)),rbind(int$low,int$high),.015)
check('main_methods',mstat(d,seq_len(nrow(d))),rd('tables/S3')[metric=='method difference',estimate])
# 检查所有匹配分层和回填
st=rd('strata')
stopifnot(uniqueN(st[positive==1,primary%%100])==1,all(st[,.(z=uniqueN(primary%%100)),by=positive]$z==1))
for(r in c('primary','pooled','variance')){
 v=refd[rule==r & pool=='expanded']
 w=rd('tables/S8')[rule==r & pool=='expanded']
 check(paste0('tail_',r),sum(v$rho<=main$estimate[2]),w$count)
}

stopifnot(!file.exists(file.path(O,'independent.tsv')))
fwrite(rbindlist(test),file.path(O,'independent.tsv'),sep='\t')
print(sessionInfo())
