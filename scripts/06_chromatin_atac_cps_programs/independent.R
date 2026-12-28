options(digits=17)
tab=list(); null=read.csv('module6_background.csv.gz'); checks=list()
run=function(cohort,model,outcome,family,y,v,C,lib=NULL){
  X=cbind(1,v,as.matrix(C))
  if(is.null(lib)){
    fit=lm.fit(X,y); w=rep(1,length(y)); div=1
  }else{
    fit=glm.fit(X,y,offset=log(lib),family=quasipoisson(),control=glm.control(epsilon=1e-14,maxit=100))
    stopifnot(fit$converged)
    w=fit$fitted.values; div=log(2)
  }
  r=y-fit$fitted.values
  bread=solve(crossprod(X,w*X))
  h=rowSums(qr.Q(qr(sqrt(w)*X))^2)
  meat=crossprod(X*(r/(1-h)))
  se=sqrt((bread%*%meat%*%bread)[2,2])/div
  beta=unname(fit$coefficients[2])/div
  df=fit$df.residual
  ci=qt(.975,df)*se
  data.frame(cohort,model,outcome,family,beta,se,low=beta-ci,high=beta+ci,p=2*pt(-abs(beta/se),df))
}
plan=readLines('PLAN.md',encoding='UTF-8',warn=FALSE)
sets=grep('^- ',plan,value=TRUE)
targets=c('ZNF335','ANKLE2')
for(co in c('MTG','PFC')){
 mt=co=='MTG'
 pr=if(mt)'../AD_link_followup_v1/MTG_GABAergic' else '../GSE183068_broad_v1/Inhibitory_neurons__primary'
 meta=read.csv(paste0(pr,'_metadata.csv'))
 ids=if(mt)meta$sample_id else meta$GSM
 y=as.matrix(read.delim(gzfile(paste0(pr,'_counts.tsv.gz')),row.names=1,check.names=FALSE)[,ids])
 lib=colSums(y)
 ann=if(mt) read.csv('../AD_link_followup_v1/genes.csv',na.strings='') else read.delim(gzfile('../../data/source/GSE183068/GSM5550450_Gan_1.features.tsv.gz'),header=FALSE,na.strings='')
 sy=ann[match(rownames(y),ann[,1]),2]
 sub=!is.na(sy)
 cnt=t(rowsum(y[sub,],sy[sub]))
 L=log2(1+cnt*1e6/lib)
 if(mt){
  cp=as.data.frame(readxl::read_xlsx(Sys.glob('../../data/source/SEA_AD/phenotypes/*local_cps*xlsx'),sheet='Gabitto 2024')); rownames(cp)=cp[[1]]
  cps=cp[meta$donor,'CPS']
  C=cbind(scale(meta[,c('age','pmi','rin')]),meta$sex=='Male')
  fr=scale(meta[,grep('^fraction__',names(meta))[1:8]])
  for(mod in c('QP','OLS','QP_comp','OLS_comp'))for(g in targets){
    qp=startsWith(mod,'QP')
    tab[[length(tab)+1]]=run(co,mod,g,mod,if(qp)cnt[,g] else L[,g],cps,if(grepl('comp',mod))cbind(C,fr) else C,if(qp)lib else NULL)
  }
 }else C=cbind(scale(meta$age),meta$sex=='M',meta$genotype=='WT')
 C=cbind(C,scale(log(lib)))
 z=scale(L[,apply(L,2,sd)>1e-12])
 pred=cbind(z[,targets],AxisScore=rowMeans(z[,targets]))
 for(line in sets){
   nm=sub('^- ([^:]+):.*','\\1',line)
   genes=strsplit(sub('^.*: ','',gsub('NUP358','RANBP2',line)),' ')[[1]]
   score=rowMeans(z[,intersect(genes,colnames(z)),drop=FALSE])
   for(a in (if(nm=='E14_5')'ZNF335' else colnames(pred))){
     subs=null[null$cohort==co & null$program==nm,];ids=strsplit(subs[['genes']],';',fixed=TRUE);Y=vapply(ids,function(k)rowMeans(z[,k]),numeric(nrow(z)));bg=lm.fit(cbind(1,pred[,a],C),Y)[['coefficients']][2,];checks[[length(checks)+1]]=data.frame(co,nm,a,draws=length(bg),maxdiff=max(abs(bg-subs[[a]])))
     tab[[length(tab)+1]]=run(co,a,nm,if(nm=='E14_5')nm else paste(co,a,sep='_'),score,pred[,a],C)
   }
 }
}
r=do.call(rbind,tab);r$holm=ave(r$p,r$family,FUN=function(x)p.adjust(x,'holm'))
write.csv(r,'independent_R.csv',row.names=FALSE)
ix=names(r)
py=rbind(read.csv('module5_seaad_cps_results.csv')[ix],read.csv('module6_programs.csv')[ix])
out=merge(py,r,by=ix[1:4],suffixes=c('_python','_R'))
for(k in ix[5:10])out[[paste0('abs_',k)]]=abs(out[[paste0(k,'_python')]]-out[[paste0(k,'_R')]])
out$max_abs_diff=apply(out[,grep('^abs_',names(out))],1,max)
write.csv(out,'crosscheck_python_vs_R.csv',row.names=FALSE)
print(c(n=nrow(out),maxdiff=max(out$max_abs_diff)))

write.csv(do.call(rbind,checks),'crosscheck_background.csv',row.names=FALSE)
