if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","Chinese_China.utf8"))
options(digits=17,stringsAsFactors=FALSE,warn=1)
stopifnot(getRversion()=="4.6.1")
hash=function(f) digest::digest(file=f,algo="sha256")
stopifnot(hash("PLAN.md")==strsplit(readLines("PLAN.sha256"),"  ")[[1]][1],
 hash("PLAN.md")=="a9aae7e1487e9c18b192c9afc064efa557aa62a933a01af9d5e7dd2033a1b07d")
manifest=readLines("inputs.sha256")
stopifnot(identical(tail(readLines("PLAN.md",encoding="UTF-8"),12),manifest))
for (line in manifest) stopifnot(hash(substring(line,67))==substr(line,1,64))
h="../drylab_light_recon_v1_20261215/"
rawfile=function(f) paste0(h,"raw/",f)
filein=function(f) paste0("data/mathys2023_in_",f)
d=read.csv(filein("donor_counts.csv"),row.names=1)
ids=rownames(d)
g=c("ZNF335","ANKLE2");keys=c("n_nuclei","library_raw_sum",paste0(g,"_UMI"))
pb=as.matrix(read.delim(gzfile(filein("donor_pseudobulk_full.tsv.gz")),check.names=FALSE,
 row.names=1,colClasses=c("character",rep("integer",423)),na.strings="")[,ids])
stopifnot(all(dim(pb)==c(33538,423)),min(pb)>=0,all(colSums(pb)==d$library_raw_sum),all(pb[g,]==t(d[,keys[3:4]])))
u=read.csv(filein("donor_celltype_counts.csv"))
map=readxl::read_excel(rawfile("Inhibitory_neuron_subclass_assignment_PFC.xlsx"))
u$class=map$subclass[match(u$cell_type_high_resolution,map[[1]])]
classes=c("VIP","SST","PVALB","LAMP5","PAX6")
stopifnot(!anyNA(u$class),length(unique(u$cell_type_high_resolution))==25)
subs=lapply(classes,function(cl){
 a=u[u$class==cl,]; y=rowsum(a[,keys],a$subject)
 z=d[,keys]*0;z[rownames(y),]=y;z
})
stopifnot(all(Reduce("+",subs)==d[,keys]))
md=read.delim(rawfile("individual_metadata_deidentified.tsv"),row.names=1)[ids,]
ov=read.csv(rawfile("Study_Participant_Overlap_deidentified.csv"),row.names=1)
bt=read.delim(rawfile("batch.tsv"))
batches=tapply(bt$batch,bt$subject,function(b){if(length(unique(b))==1)b[1] else NA_character_})
md$batch=batches[ids]
md$AD=as.integer(md$Pathologic_diagnosis_of_AD=="yes")
md$age=factor(md$age_death)
for(i in 2:5) md[[classes[i]]]=subs[[i]]$n_nuclei/d$n_nuclei
A=which(d$n_nuclei>=20 & complete.cases(md[,c("age","AD","pmi","msex")]))
stopifnot(length(A)==416,sum(md$AD[A])==231,
 sum(!is.na(ov[ids[A],"Mathys_Nature_2024"]))==48,sum(is.na(md$batch[A]))==50)
base=function(i)model.matrix(~AD+age+msex+pmi,md[i,])
infer=function(b,s,df){
 q=qt(.975,df)*s
 data.frame(beta=unname(b),SE=unname(s),df=df,lo=unname(b-q),hi=unname(b+q),P=unname(2*pt(-abs(b/s),df)))
}
reg=function(X,Y,lib=NULL){
 n=nrow(X);p=ncol(X)
 if(is.null(lib)){
  cf=lm.fit(X,Y)$coefficients;mu=drop(X%*%cf);w=rep(1,n);scale=1
 }else{
  fit=glm.fit(X,Y,family=quasipoisson(),offset=log(lib),control=glm.control(epsilon=1e-12,maxit=100))
  stopifnot(fit$converged,fit$rank==p)
  cf=fit$coefficients
  for(iter in 1:2){
   mu=exp(log(lib)+drop(X%*%cf))
   cf=cf+drop(solve(crossprod(X,X*mu),crossprod(X,Y-mu)))
  }
  mu=lib*exp(drop(X%*%cf));w=mu;scale=log(2)
 }
 bread=solve(crossprod(X,X*w))
 hat=rowSums((X%*%bread)*X)*w
 scores=X*as.vector(Y-mu)
 cov=bread%*%crossprod(scores/(1-hat))%*%bread
 list(cf=cf,F=scores%*%bread,summary=cbind(infer(cf[2]/scale,sqrt(cov[2,2])/scale,n-p),max_hat=max(hat)))
}
run=function(k,z){
 i=intersect(A,which(z$n_nuclei>=20))
 if(k=="S1")i=which(z$n_nuclei>=20)
 if(k=="S4")i=i[is.na(ov[ids[i],"Mathys_Nature_2024"])]
 if(k=="S5")i=i[!is.na(md$batch[i])]
 X=switch(k,S1=model.matrix(~AD+age+msex,md[i,]),
 S3=model.matrix(~AD+age+msex+pmi+SST+PVALB+LAMP5+PAX6,md[i,]),
 S5=model.matrix(~AD+age+msex+pmi+factor(batch),md[i,]),base(i))
 lib=z$library_raw_sum[i]
 lapply(g,function(gene){
  y=z[i,paste0(gene,"_UMI")]
  ans=if(k=="S2")reg(X,log2(y/lib*1e6+1)) else reg(X,y,lib)
  ans$summary=cbind(data.frame(model=k,gene=gene,n=length(i),AD=sum(md$AD[i]),nonAD=sum(1-md$AD[i]),nuclei=sum(z$n_nuclei[i])),ans$summary)
  ans
 })
}
join=function(rows)do.call(rbind,rows)
collect=function(a)join(lapply(a,function(two)join(lapply(two,"[[","summary"))))
adj=function(x)p.adjust(x,"holm")
primary=collect(lapply(c("A",paste0("S",1:5)),run,z=d))
primary$Holm2=ave(primary$P,primary$model,FUN=adj)
blocks=Map(run,classes,subs)
extra=function(tab){
 tab$Holm10=adj(tab$P);tab$Holm5=ave(tab$P,tab$gene,FUN=adj);tab
}
subde=extra(collect(blocks))
loso=extra(collect(Map(function(k,s)run(paste0("omit_",k),d[,keys]-s),classes,subs)))
H=S=list()
weights=sapply(subs,function(z)sum(z$n_nuclei))/sum(d$n_nuclei)
for(j in 1:2){
 f=lapply(blocks,"[[",j);coef=unlist(lapply(f,"[[","cf"),use.names=FALSE)
 X=base(A);q=ncol(X)
 J=matrix(0,nrow(d),5*q);tot=0;ia=c()
 for(k in 1:5){
  W=f[[k]]$F
  J[rownames(d)%in%rownames(W),((k-1)*q+1):(k*q)]=W
  tot=tot+nrow(W);ia=union(ia,rownames(W))
 }
 G=length(ia);stopifnot(G>0)
 V=crossprod(J)*G/(G-1)*(tot-1)/(tot-5*q)
 cols=seq(2,5*q,q)
 B=contr.helmert(5)
 diff=crossprod(B,coef[cols])
 stat=drop(t(diff)%*%solve(t(B)%*%V[cols,cols]%*%B,diff))
 H[[j]]=data.frame(gene=g[j],N=tot,G=G,Wald=stat,df=4,P=pchisq(stat,4,lower.tail=FALSE))
 pred=function(ad){
  X[,2]=ad;U=exp(X%*%matrix(coef,nrow=q))*1e6
  meanval=mean(U%*%weights)
  gr=as.vector(sweep(crossprod(X,U),2,weights,"*"))/nrow(X)/meanval/log(2)
  list(val=meanval,grad=gr)
 }
 a=pred(0);b=pred(1);grad=b$grad-a$grad
 S[[j]]=cbind(data.frame(gene=g[j],G=G,CPM0=a$val,CPM1=b$val),infer(log2(b$val/a$val),sqrt(drop(t(grad)%*%V%*%grad)),G-1))
}
het=join(H);std=join(S)
het$Holm2=adj(het$P);std$Holm2=adj(std$P)
cv=read.csv(paste0(h,"module6_coverage.csv"));cv=cv[cv$cohort=="MTG",]
stopifnot(all(cv$gene%in%rownames(pb)),length(unique(cv$gene))==59)
E=list()
for(level in c("All","AD","nonAD")){
 i=switch(level,All=A,AD=A[md$AD[A]==1],nonAD=A[md$AD[A]==0])
 Z=scale(log2(1+t(pb[c(g,cv$gene),i])/d$library_raw_sum[i]*1e6))
 C=if(level=="All")base(i) else model.matrix(~age+msex+pmi,md[i,])
 Z=cbind(Z,AxisScore=rowMeans(Z[,g]))
 for(pr in unique(cv$program)){
  members=cv$gene[cv$program==pr]
  allmem=members
  members=members[apply(Z[,members,drop=FALSE],2,function(x) all(is.finite(x)))]
  stopifnot(length(members)>=length(allmem)*(if(pr=="E14_5")1 else .8))
  Y=rowMeans(Z[,members,drop=FALSE])
  for(v in c("AxisScore",g)){
   X=cbind(1,Z[,v],C[,-1])
   E[[length(E)+1]]=cbind(data.frame(group=level,program=pr,predictor=v,n=length(i),members=length(members)),reg(X,Y)$summary)
  }
 }
}
e=join(E);e$Holm3=ave(e$P,e$group,ifelse(e$program=="E14_5","E14",e$predictor),FUN=adj)
# Compare only after the independent estimates have been computed.
compare=function(name,ref,keys){
 py=read.csv(paste0("mathys2023_",name,".csv"))
 id=function(a)do.call(paste,c(a[,keys,drop=FALSE],sep="/"))
 stopifnot(!anyDuplicated(id(py)),!anyDuplicated(id(ref)),setequal(id(py),id(ref)))
 py=py[match(id(ref),id(py)),]
 join(lapply(setdiff(names(ref),keys),function(k){
  stopifnot(is.numeric(py[[k]]),is.numeric(ref[[k]]))
  data.frame(table=name,id=id(ref),field=k,Python=py[[k]],R=ref[[k]],abs_diff=abs(py[[k]]-ref[[k]]))
 }))
}
keys=c("model","gene")
audit=rbind(compare("primary_de",primary,keys),compare("subclass_de",subde,keys),
 compare("subclass_loso",loso,keys),compare("subclass_heterogeneity",het,"gene"),
 compare("subclass_standardization",std,"gene"),compare("mechanism_programs",e,c("group","program","predictor")))
write.csv(audit,"crosscheck_python_vs_R.csv",row.names=FALSE)
print(R.version.string);print(aggregate(abs_diff~table,audit,max));print(nrow(audit));print(max(audit$abs_diff))
stopifnot(all(is.finite(audit$abs_diff)),max(audit$abs_diff)<1e-10)
