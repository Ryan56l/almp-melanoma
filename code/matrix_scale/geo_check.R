# 独立复核两个 GEO 队列，从探针强度重新聚合，成员与共同背景读取冻结表
suppressPackageStartupMessages({library(data.table);library(GSVA)})
setDTthreads(3)
arg=commandArgs(TRUE)
stopifnot(length(arg)==3,!file.exists(arg[3]))
dest=file.path(arg[1],"expected")
est=fread(file.path(arg[2],"S17_GEO.tsv"))
inp=function(n)file.path(arg[1],"inputs",n)

rd=function(k)fread(file.path(dest,paste0(k,'.tsv')))
cv=rd('tables/S1')
rows=list()
for(tag in c('GSE65904','GSE46517')){
 a=rd(paste0(tag,'_scores'))[cohort==tag];ids=a$sample
 con=gzfile(if(tag=='GSE65904')inp('geo.gz') else inp('GSE46517_series_matrix.txt.gz'),'rt')
 repeat{ln=readLines(con,n=1);stopifnot(length(ln)==1);if(startsWith(ln,'!series_matrix_table_begin'))break}
 ll=readLines(con);close(con)
 x=fread(text=paste(ll[seq_len(which(startsWith(ll,'!series_matrix_table_end'))[1]-1)],collapse='\n'),sep='\t',header=TRUE)
 setnames(x,1,'probe')
 if(tag=='GSE65904')p=fread(inp('platform.tsv'),colClasses='character') else {
  v=readLines(inp('GPL96_platform.txt'),warn=FALSE)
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
  Y=y[r,];rownames(Y)=g$entrez[r]
 }else{
  Y=rowsum(y,g$entrez)
  Y=sweep(Y,1,as.numeric(table(g$entrez)[rownames(Y)]),'/')
 }
 bg=as.character(rd(paste0(tag,'_universe'))$entrez)
 Y=Y[bg,];s=cv[cv[[paste0(tag,'_used')]]==TRUE]
 m=as.character(s[segment=='marker',id]);stopifnot(length(m)==8)
 sets=list(core=as.character(s[grepl('core',segment),id]),full=as.character(s[segment!='marker',id]))

 # 三种尺度下从探针重新计算参照和评分
 plans=list(v17=log2(1+Y),log2x=log2(Y),deposited=Y)
 if(tag=='GSE46517'){
   plans$log2p1_unrounded=plans$v17
   plans$v17=round(plans$v17,6)
 }
 for (sc in names(plans)){
  z=plans[[sc]]
  ref=colMeans(z[m,])
  ss=gsva(ssgseaParam(z,sets,normalize=FALSE,verbose=FALSE),verbose=FALSE)
  cc=function(w) as.numeric(cor(w,ref,method='spearman'))
  avg=function(k) colMeans(z[k,])
  std=function(k) rowMeans(scale(t(z[k,])))
  test=rbind(cc(t(ss)),cc(sapply(sets,avg)),cc(sapply(sets,std)))
  key=paste(tag,sc,sep='_')
  target=as.matrix(est[design==key & method%in%c('ssGSEA','mean','z'),.(core,parent)])
  print(c(key,max(abs(test-target))))
  stopifnot(max(abs(test-target))<1e-9)
  rows[[key]]=data.table(design=key,method=c('ssGSEA','mean','z'),core=test[,1],parent=test[,2],max_error=apply(abs(test-target),1,max))
 }
}
fwrite(rbindlist(rows),arg[3],sep='\t')
