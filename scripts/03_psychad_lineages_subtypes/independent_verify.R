options(warn=1,digits=17)
library(sandwich)
h <- digest::digest(file="PLAN.md",algo="sha256")
stopifnot(h==strsplit(readLines("PLAN.sha256")," ")[[1]][1],h=="ca0aeb6da2e8b00e402aa8e751f1f53be6f9b99418e3caeae8b672cb7befb7d3")
cat(R.version.string,as.character(packageVersion("sandwich")),h,"\n")
L=c("IN","EN","Micro","Astro","Oligo","OPC")
S=paste0("IN_",c("ADARB2","LAMP5_LHX6","LAMP5_RELN","PVALB","PVALB_CHC","SST","VIP"))
genes=c("ZNF335","ANKLE2")
a=read.csv("data/psychad_596_donor_lineage_counts.csv")
b=read.csv("data/psychad_596_donor_in_subclass_counts.csv")
z=read.csv(gzfile("data/psychad_596_in_nuclei_with_subclass.csv.gz"))
stopifnot(nrow(z)==344503)
md=subset(a,lineage=="IN",select=c(donor_id,group,age,sex))
prep=function(x) {
 x$ad=as.integer(x$group=="AD")
 x$male=as.integer(x$sex=="male")
 x$agec=x$age-mean(x$age)
 x[x$n_nuclei>=20,]
}
A=prep(a);B=prep(b)
cells=c(split(A,A$lineage),split(B,B$subclass))
for(k in S){
 # Independent LOSO reconstruction: sum all non-omitted nuclear rows.
 sub=z[z$subclass!=k,]
 r=rowsum(cbind(n_nuclei=1,library_raw_sum=sub$raw_sum,ZNF335_UMI=sub$ZNF335_UMI,ANKLE2_UMI=sub$ANKLE2_UMI),sub$donor_id)
 cells[[paste0("drop",k)]]=prep(merge(md,data.frame(donor_id=rownames(r),r)))
}
out=list()
add=function(file,key,values,fams=character()){
 out[[length(out)+1]]<<-list(file=file,key=paste(key,collapse=":"),values=values,fams=fams)
}
stat=function(est,se,df,metric) {
 w=qt(.975,df)*se
 setNames(c(est,se,df,est-w,est+w,2*pt(-abs(est/se),df)),c(metric,"SE","df","CI_low","CI_high","P"))
}
counts=function(x)c(n=nrow(x),n_AD=sum(x$ad),n_Control=sum(1-x$ad))
cpm=function(x,g)log2(1+x[[paste0(g,"_UMI")]]*1e6/x$library_raw_sum)
# Refresh IRLS weights at converged coefficients for robust covariance.
qfit=function(form,x){
 f=glm(form,data=x,family=quasipoisson(),control=glm.control(epsilon=1e-12,maxit=100))
 f=glm(form,data=x,family=quasipoisson(),start=coef(f),control=glm.control(epsilon=1e-12,maxit=100))
 stopifnot(f$converged,all(is.finite(coef(f))))
 f
}
single=function(x,g,m){
 if(m=="QP_HC3"){
  x$y=x[[paste0(g,"_UMI")]]
  f=qfit(y~ad+agec+male+offset(log(library_raw_sum)),x)
  scale=log(2)
 }else{
  x$y=cpm(x,g)
  f=lm(y~ad+agec+male,x)
  scale=1
 }
 c(counts(x),stat(coef(f)[2]/scale,sqrt(vcovHC(f,type="HC3")[2,2])/scale,df.residual(f),"log2FC"),max_hat=max(hatvalues(f)))
}
stack=function(x,k,labels,g){
 x$t=factor(x[[k]],levels=labels)
 x$y=x[[paste0(g,"_UMI")]]
 f=qfit(y~0+t+t:ad+t:male+t:agec+offset(log(library_raw_sum)),x)
 ix=grep(":ad$",names(coef(f)))
 stopifnot(length(ix)==length(labels))
 V=vcovCL(f,cluster=x$donor_id,type="HC1",cadjust=TRUE)
 list(b=coef(f)[ix]/log(2),v=V[ix,ix]/log(2)^2,G=length(unique(x$donor_id)))
}
contrast=function(f,w)stat(sum(w*f$b),sqrt(drop(t(w)%*%f$v%*%w)),f$G-1,"delta_beta")
for(g in genes){
 for(m in c("QP_HC3","OLS_HC3")){
  for(k in L)add("lineage_de_results",c(k,g,m),single(cells[[k]],g,m),c(paste0("12L",m),if(k=="IN")paste0("2L",m)))
  for(k in S)add("in_subclass_de_results",c(k,g,m),single(cells[[k]],g,m),c(paste0("14S",m),paste0("7S",g,m)))
 }
 for(k in S){
  x=cells[[paste0("drop",k)]]
  add("in_subclass_standardization_and_loso",c(k,g,"QP_HC3"),c(single(x,g,"QP_HC3"),total_nuclei=sum(x$n_nuclei)),"14drop")
 }
 for(k in L[-1])for(m in c("paired_CR1","six_common_CR1","paired_OLS_HC3")){
  use=if(m=="six_common_CR1") L else c("IN",k)
  ids=Reduce(intersect,lapply(cells[use],function(x)x$donor_id))
  x=cells$IN[match(ids,cells$IN$donor_id),]
  y=cells[[k]][match(ids,cells[[k]]$donor_id),]
  if(m=="paired_OLS_HC3"){
   x$diff=cpm(x,g)-cpm(y,g)
   f=lm(diff~ad+agec+male,x)
   val=stat(coef(f)[2],sqrt(vcovHC(f,type="HC3")[2,2]),df.residual(f),"delta_beta")
   slopes=sapply(list(x,y),function(t)coef(lm(cpm(t,g)~ad+agec+male,t))[2])
  }else{
   fit=stack(rbind(x,y),"lineage",c("IN",k),g)
   val=contrast(fit,c(1,-1));slopes=fit$b
  }
  add("lineage_interaction_results",c(k,g,m),c(counts(x),val,setNames(slopes,c("beta_IN","beta_other"))),paste0(if(k %in% L[2:3])"4I" else "6I",m))
 }
 fit=stack(B,"subclass",S,g)
 D=diff(diag(7));e=D%*%fit$b
 w=drop(t(e)%*%solve(D%*%fit$v%*%t(D),e))
 base=c(G=fit$G,N=nrow(B))
 add("in_subclass_heterogeneity",c("all_equal",g,"global"),c(base,Wald=w,df=6,P=pchisq(w,6,lower.tail=FALSE)),"2global")
 for(i in c(6,4)){
  r=rep(-1/6,7);r[i]=1
  add("in_subclass_heterogeneity",c(paste0(S[i],"-other6"),g,"mean6"),c(base,contrast(fit,r)),"4mean")
  for(j in setdiff(1:7,c(i,if(i==4)6)))add("in_subclass_heterogeneity",c(paste(S[i],S[j],sep="-"),g,"pair"),c(base,contrast(fit,diag(7)[i,]-diag(7)[j,])),"22pair")
 }
}
for(fam in unique(unlist(lapply(out,function(x)x$fams)))){
 ix=which(sapply(out,function(x)fam %in% x$fams))
 stopifnot(length(ix)==as.integer(sub("[^0-9].*","",fam)))
 adj=p.adjust(sapply(out[ix],function(x)x$values["P"]),"holm")
 for(i in seq_along(ix))out[[ix[i]]]$values[paste0("Holm",length(ix))]=adj[i]
}
# Only now read Python estimates, keyed rather than ordered.
check=list()
for(file in unique(sapply(out,function(x)x$file))){
 py=read.csv(paste0(file,".csv"))
 if("method"%in%names(py))py=subset(py,method=="LOSO")
 typ=intersect(c("lineage","subclass","other","contrast","omitted"),names(py))
 mod=if("test"%in%names(py))"test" else "model"
 keys=paste(py[[typ]],py$gene,py[[mod]],sep=":")
 rows=Filter(function(x)x$file==file,out)
 stopifnot(!anyDuplicated(keys),length(rows)==length(keys),setequal(keys,sapply(rows,function(x)x$key)))
 for(r in rows){
  val=r$values
  p=as.numeric(py[match(r$key,keys),names(val)])
  check[[length(check)+1]]=data.frame(table=file,key=r$key,metric=names(val),Python=p,R=as.numeric(val),abs_diff=abs(p-as.numeric(val)))
 }
}
res=do.call(rbind,check)
write.csv(res,"crosscheck_python_vs_R.csv",row.names=FALSE)
print(aggregate(abs_diff~table,res,max))
cat(nrow(res),"checks;",length(out),"models/tests; max_abs_diff",max(res$abs_diff),"\n")
stopifnot(all(is.finite(res$abs_diff)),max(res$abs_diff)<1e-10)