# 根据本次重算表重新绘图
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
o=commandArgs(TRUE)[1];path=file.path(o,'figures');stopifnot(!dir.exists(path));dir.create(path)
getd=function(n)fread(file.path(o,paste0(n,'.tsv')))
tab=function(i)getd(paste0('tables/S',i))
navy='#162E46';blue='#006996';green='#007F71';rust='#B44719';grey='#546A7B'
theme_set(theme_minimal(base_size=11,base_family='Arial')+theme(text=element_text(colour=navy),axis.text=element_text(colour=navy,size=9.2),panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour='#DCE6EB',linewidth=.34),plot.title=element_text(size=12,face='bold'),plot.subtitle=element_text(size=9.5,colour=grey),plot.title.position='plot',plot.margin=margin(9,12,8,9),legend.position='bottom',legend.title=element_blank()))
save=function(g,id,h){
 f=file.path(path,paste0('Fig',id))
 ggsave(paste0(f,'.pdf'),g,device=grDevices::cairo_pdf,width=if(id %in% c(2,4)) 170/25.4 else 7.4,height=h,bg='white')
}
rho='Spearman correlation';delta='Core minus programme correlation'
forest=function(a,n,tt,x=delta,lim=c(-.2,.8),col=blue,ref=NULL){
 stopifnot(nrow(a)==length(n))
 z=copy(a);z[,y:=.N:1];z[,txt:=sprintf('%.3f   [%.3f, %.3f]',estimate,low,high)]
 l=lim[2]-lim[1]
 g=ggplot(z,aes(estimate,y))+geom_vline(xintercept=0,colour=grey,linetype=3)+geom_segment(aes(x=low,xend=high,yend=y),colour=col,linewidth=.85)+geom_point(colour=col,size=2.6)+geom_text(aes(x=lim[2]+l*.04,label=txt),hjust=0,size=3.18,colour=navy)+scale_x_continuous(breaks=seq(lim[1],lim[2],.2),limits=c(lim[1],lim[2]+l*.64),expand=c(0,0))+scale_y_continuous(breaks=z$y,labels=n,limits=c(.5,nrow(z)+.5),expand=c(0,0))+labs(title=tt,y=NULL,x=x)
 if(!is.null(ref))g=g+geom_vline(xintercept=ref,colour=rust,linetype=2)
 g
}
d=getd('main_scores');a=tab(3);b=tab(4);e=tab(9)
scatter=function(k,title,col)ggplot(d,aes(.data[[k]],fib))+geom_point(size=1.2,alpha=.49,colour=col)+labs(title=title,x='Raw ssGSEA score',y='Fibroblast RNA score')+theme(panel.grid.major.y=element_line(colour='#E2EBF0',linewidth=.3))
p=scatter('core','A   Adipokine core  (22)',blue);q=scatter('full','B   Programme  (305)',rust)
r=forest(a[1:3],c('Core','Programme','Paired difference'),'C   TCGA melanoma     /     472 specimens from 469 patients','Correlation or difference',c(-.2,.6),c(blue,rust,navy))
save(((p|q)/r)+plot_layout(heights=c(1.45,1)),1,5.85)
# 仅图 2 和图 4 按整页宽度紧凑排版，为图注预留空间。
standard_theme=theme_get()
compact_theme=theme_minimal(base_size=9.5,base_family='Arial')+theme(text=element_text(colour=navy),axis.text=element_text(colour=navy,size=8.5),panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour='#DCE6EB',linewidth=.34),plot.title=element_text(size=10.5,face='bold'),plot.subtitle=element_text(size=8.6,colour=grey),plot.title.position='plot',plot.margin=margin(4,8,3,6),legend.position='bottom',legend.title=element_blank())
theme_set(compact_theme)
dd=getd('reference_draws');s=tab(8)
histog=function(k,tt,col){
 u=s[pool==k & rule=='primary']
 ggplot(dd[pool==k & rule=='primary'],aes(rho))+geom_histogram(binwidth=.02,fill=col,colour='white',linewidth=.18)+geom_vline(xintercept=u$observed,colour=rust,linewidth=.85,linetype=2)+scale_x_continuous(breaks=seq(-.4,.6,.2))+coord_cartesian(xlim=c(-.48,.71))+labs(x=rho,y='Sets',title=tt,subtitle=sprintf('%d of %s %s %.3f',u$count,format(u$sets,big.mark=','),u$tail,u$observed))
}
p=histog('outside','A   Outside ALMP  (22)',blue)
q=histog('within','B   Within ALMP  (22)',blue)
r=histog('expanded','C   Fixed core plus 283 external genes',green)
z=tab(5)
u=forest(z,paste0(c('Core','Programme','Non-core','Pathways','Effectors','Core + pathways','Core + effectors'),'  (',z$genes,')'),'E   Module comparisons',rho,c(-.2,.6))
sens=s[pool=='expanded'][match(c('primary','pooled','variance'),rule)]
sens[,txt:=sprintf('%d / %d   (%.2f%%)',count,sets,100*count/sets)]
sens[,lab:=factor(c('Complete detection separate','Pooled detection ranks','Expression SD'),levels=rev(c('Complete detection separate','Pooled detection ranks','Expression SD')))]
t2=ggplot(sens,aes(count/sets,lab))+geom_col(fill=green,width=.46)+geom_text(aes(label=txt),hjust=-.08,colour=navy,size=3.2)+scale_x_continuous(limits=c(0,max(sens$count/sens$sets)*2.5),breaks=c(0,.05,.10,.15,.20),labels=function(x)paste0(round(x*100),'%'),expand=c(0,0))+labs(title='D   Fraction at or below the programme correlation',x=NULL,y=NULL)
save(((p|q)/r/t2/u)+plot_layout(heights=c(1,.94,.63,1.35)),2,7.35)
theme_set(standard_theme)
p=forest(a[metric=='delta' & method=='ssGSEA'],c('All  472/469','Primary  103/103','Metastatic  368/368'),'A   TCGA by specimen type')
q=forest(b[metric=='delta'],c('Unadjusted  460/458','Adjusted  460/458'),'B   DNA purity subset')
z=rbind(tab(5)[1],tab(6))
r=forest(z,c('Core','EMT','ECM','EMT, markers removed','ECM, markers removed'),'C   Stromal controls',rho,c(0,1),c(blue,rep(green,4)))
save((p/q/r)+plot_layout(heights=c(1,.85,1.32)),3,7)
theme_set(compact_theme)
p=forest(a[group=='All' & metric=='delta'],c('ssGSEA','Mean log expression','Mean z score'),'A   TCGA, all specimens     /     22 and 305 genes')
q=forest(e[metric=='delta' & group!='Nodes' & method!='Entrez only'],rep(c('ssGSEA','Mean log','Mean z'),2) |> paste(rep(c('GSE65904','TCGA 06'),each=3),sep='    '),'B   Matched background     /     22 and 272 genes',col=rep(c(green,blue),each=3))
r=forest(e[metric=='difference' & method!='Entrez only'],c('ssGSEA','Mean log expression','Mean z score'),'C   Difference between cohorts','TCGA 06 minus GSE65904 contrast',c(-.4,.6),rust)
u=forest(tab(10)[metric=='delta'],c('GSE46517  52/40','TCGA 06 + 07  369/368'),'E   Exploratory comparison     /     17 and 230 genes',col=c(green,blue))
v4=forest(e[metric=='interaction'],c('ssGSEA minus log mean','ssGSEA minus z mean'),'D   Paired differences between the contrasts in C','Difference of cohort contrasts',c(-.2,.6),navy)
save((p/q/r/v4/u)+plot_layout(heights=c(1,1.48,1,.86,.86)),4,7.25)
theme_set(standard_theme)
z=tab(7);z[,':='(estimate=set_minus_full,low=set_minus_full_low,high=set_minus_full_high)];setorder(z,estimate)
save(forest(z,ifelse(z$group=='omit_pair','RARRES2 + SERPINE1',sub('omit_','',z$group)),'Influence of omitting core genes',lim=c(0,.8),ref=a$estimate[3]),'S1',8.6)
set.seed(1616)
cc=tab(11);tt=tab(12)
sc=function(key,head){
 data=rbindlist(lapply(tt[method==key,comparator],function(c1){
 u=merge(cc[celltype=='Malignant'],cc[celltype==c1],by='patient')
 data.table(ct=c1,d=u[[paste0(key,'.x')]]-u[[paste0(key,'.y')]],enough=ifelse(pmin(u$cells.x,u$cells.y)>=5,'Both at least five','Either below five'))
 }))
 t1=tt[method==key]
 labs1=paste0(t1$comparator,'   ',t1$paired,' / ',t1$min5_n)
 ggplot(data,aes(d,ct))+geom_vline(xintercept=0,colour=grey,linetype=2)+geom_point(aes(shape=enough,colour=enough),position=position_jitter(height=.16,width=0),size=2.2,alpha=.85)+geom_point(data=t1,aes(difference,comparator),inherit.aes=FALSE,shape=18,size=3.4,colour=rust)+scale_colour_manual(values=c(blue,grey))+scale_shape_manual(values=c(16,1))+scale_y_discrete(limits=rev(t1$comparator),labels=setNames(labs1,t1$comparator))+labs(title=head,subtitle='Patient pairs shown as all / both with at least five cells. Diamonds mark medians.',x='Within-patient median score difference, malignant minus comparator',y=NULL)
}
save((sc('U','A   UCell formula')/sc('A','B   AUCell'))+plot_layout(guides='collect') & theme(legend.position='bottom'),5,7.8)
print(sessionInfo())
