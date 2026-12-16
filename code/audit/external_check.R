# 独立复核两个 GEO 队列，从探针强度重新聚合，成员与共同背景读取冻结表
suppressPackageStartupMessages({library(data.table);library(GSVA)})
setDTthreads(3);dest=commandArgs(TRUE)[1]
rd=function(k)fread(file.path(dest,paste0(k,'.tsv')))
cv=rd('tables/S1')
rows=list()
for(tag in c('GSE65904','GSE46517')){
 a=rd(paste0(tag,'_scores'))[cohort==tag];ids=a$sample
 con=gzfile(if(tag=='GSE65904')'inputs/geo.gz' else 'inputs/GSE46517_series_matrix.txt.gz','rt')
 repeat{ln=readLines(con,n=1);stopifnot(length(ln)==1);if(startsWith(ln,'!series_matrix_table_begin'))break}
 ll=readLines(con);close(con)
 x=fread(text=paste(ll[seq_len(which(startsWith(ll,'!series_matrix_table_end'))[1]-1)],collapse='\n'),sep='\t',header=TRUE)
 setnames(x,1,'probe')
 if(tag=='GSE65904')p=fread('inputs/platform.tsv',colClasses='character') else {
  v=readLines('inputs/GPL96_platform.txt',warn=FALSE)
  p=fread(text=paste(v[(which(v=='!platform_table_begin')+1):(which(v=='!platform_table_end')-1)],collapse='\n'),quote='',sep='\t',select=c('ID','Gene Symbol','ENTREZ_GENE_ID'),colClasses='character')
  setnames(p,c('probe','symbol','entrez'))
 }
 p=p[grepl('^[0-9]+$',entrez)&!is.na(symbol)&nzchar(symbol)&symbol!='---'&!grepl('///',symbol,fixed=TRUE)]
 if(tag=='GSE65904')p=p[symbol%in%p[,.(n=uniqueN(entrez)),by=symbol][n==1,symbol]]
 g=merge(x,p,by='probe',sort=FALSE);y=as.matrix(g[,..ids]);ok=rowSums(!is.finite(y))==0
 if(tag=='GSE65904')ok=ok & apply(y,1,function(v)max(v)>min(v))
 g=g[ok];y=y[ok,,drop=FALSE]
 if(tag=='GSE46517'){
  g[,avg:=rowMeans(y)]
  r=g[,.(i=.I[which.max(avg)]),by=entrez]$i
  Y=round(log2(1+y[r,]),6);rownames(Y)=g$entrez[r]
 }else{
  Y=rowsum(y,g$entrez)
  Y=log2(1+sweep(Y,1,as.numeric(table(g$entrez)[rownames(Y)]),'/'))
 }
 bg=as.character(rd(paste0(tag,'_universe'))$entrez)
 Y=Y[bg,];s=cv[cv[[paste0(tag,'_used')]]==TRUE]
 m=as.character(s[segment=='marker',id]);stopifnot(length(m)==8)
 sets=list(core=as.character(s[grepl('core',segment),id]),full=as.character(s[segment!='marker',id]))
 S=gsva(ssgseaParam(Y,sets,normalize=FALSE),verbose=FALSE)
 err=c(max(abs(t(S)-as.matrix(a[,.(core,full)]))),max(abs(colMeans(Y[m,])-a$fib)))
 v=as.matrix(a[,.(core,full)])
 rank_error=max(abs(apply(t(S),2,rank)-apply(v,2,rank)))
 Y0=as.matrix(read.delim(file.path(dest,paste0(tag,'_python.tsv')),check.names=FALSE))
 rownames(Y0)=bg;stopifnot(identical(colnames(Y0),ids))
 delta=max(abs(Y-Y0))
 SS=gsva(ssgseaParam(Y0,sets,normalize=FALSE),verbose=FALSE)
 common=max(abs(t(SS)-v))
 print(c(tag,err,rank_error,delta,common))
 stopifnot(rank_error==0,err[2]<1e-10,delta<1e-10,common<1e-6)
 rows[[tag]]=data.table(cohort=tag,n=nrow(a),independent_raw_error=err[1],scores_changed=sum(abs(t(S)-v)>1e-6),rank_error=rank_error,gene_error=delta,shared_input_error=common,marker_error=err[2])
}
stopifnot(!file.exists(file.path(dest,'geo_rank_check.tsv')))
fwrite(rbindlist(rows),file.path(dest,'geo_rank_check.tsv'),sep='\t')