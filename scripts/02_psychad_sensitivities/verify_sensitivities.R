args <- commandArgs(trailingOnly=TRUE)
d <- args[1]
stopifnot(length(d)==1)
P <- function(x) file.path(d,x)
rd <- function(x) read.csv(P(x),check.names=FALSE,na.strings=c("","nan","NaN"))
cfg <- jsonlite::fromJSON(P("frozen_design.json"))
a <- rd("donor_analysis.csv")
ps <- rd("sensitivity_summary.csv")
bo <- rd("bootstrap_draws.csv")
pu <- rd("loo.csv")
mp <- rd("matched_pairs.csv")
cs <- rd("D2_seed_correlations.csv")
gs <- rd("D2_seed_B.csv")
thi <- read.csv(gzfile(P("thinned_inputs.csv.gz")))
Q <- function(t,s) as.matrix(read.table(gzfile(P(paste0("boot_",t,"_",s,".csv.gz"))),sep=",",header=FALSE))
ad <- which(a$group==1); co <- which(a$group==0)
keep <- a$age>=cfg$age_window[1] & a$age<=cfg$age_window[2]
u <- mp$AD_index; v <- mp$Control_index
stopifnot(length(ad)==332,length(co)==264,length(u)>=cfg$min_pairs,!anyDuplicated(u),!anyDuplicated(v),
          all(a$group[u]==1),all(a$group[v]==0),all(a$male[u]==a$male[v]),all(keep[c(u,v)]))
mat <- cbind(a$age,log(a$lib),log(a$nuclei))
zs <- sweep(sweep(mat,2,colMeans(mat[keep,]),"-"),2,apply(mat[keep,],2,sd),"/")
dist0 <- sqrt(rowSums((zs[u,]-zs[v,])^2))
stopifnot(max(abs(dist0-mp$distance))<1e-10,all(dist0<=cfg$caliper+1e-12))
K <- setdiff(cfg$subclasses,cfg$reference)
Y <- as.matrix(a[,c("ZNF335","ANKLE2","lib")])
bigerr <- list()
compare <- function(n,x,y) {
  stopifnot(length(x)==length(y),all(is.na(x)==is.na(y)),
            all(is.finite(x)==is.finite(y)),
            !any(is.infinite(x)|is.infinite(y)|is.nan(x)|is.nan(y)))
  g <- is.finite(x)&is.finite(y)
  err <- if(any(g)) max(abs(x[g]-y[g])) else 0
  bigerr[[n]] <<- max(c(err,bigerr[[n]]))
}
standard <- function(x) {
  c0 <- sweep(as.matrix(x),2,colMeans(x),"-")
  s <- sqrt(colMeans(c0^2));s[s==0]<-1
  cbind(1,sweep(c0,2,s,"/"))
}
X <- function(i,mode,L,group=FALSE) {
  base <- cbind(a$age[i],a$male[i],if(group) a$group[i] else log(L))
  if(mode %in% c("subclass","source"))base<-cbind(base,as.matrix(a[i,K,drop=FALSE]))
  if(mode=="source") {
    vv <- sapply(cfg$source_levels[-1],function(z) as.numeric(a$Source[i]==z))
    base <- cbind(base,vv)
  }
  standard(base)
}
cor0 <- function(i,mode,M) {
  L<-M[i,3];if(any(L<=0))return(NA_real_)
  z<-X(i,mode,L)
  qr0 <- qr(z,tol=1e-9)
  if(qr0$rank!=ncol(z) || nrow(z)-ncol(z)<10 || kappa(z,exact=TRUE)>1e8)return(NA_real_)
  y<-apply(log2(1e6*M[i,1:2,drop=FALSE]/L+.5),2,rank,ties.method="average")
  r<-qr.resid(qr0,y)
  if(any(sqrt(colSums(r^2))<=1e-10))return(NA_real_)
  cor(r[,1],r[,2])
}
triple <- function(i,j,mode="",M=Y) {
  x<-cor0(i,mode,M);y<-cor0(j,mode,M);c(x,y,x-y)
}
ci0 <- function(x) {
  x <- x[is.finite(x)]
  if(length(x)<cfg$min_valid)return(c(NA_real_, NA_real_))
  as.numeric(quantile(x,c(.025,.975),type=7))
}
fits <- list()
core <- function(name,mode,tag,i,j) {
  k<-c("r_AD","r_Control","delta_r")
  valid<-ps[ps$model==name,]
  pts<-triple(i,j,mode)
  compare("correlation_points",pts,valid$estimate[match(k,valid$stat)])
  xa<-Q(tag,"AD"); xb<-Q(tag,"Control");stopifnot(nrow(xa)==5000,nrow(xb)==5000)
  if(tag=="matched") stopifnot(identical(match(xa,u),match(xb,v)))
  rr<-t(vapply(seq_len(5000),function(idx)triple(xa[idx,],xb[idx,],mode),numeric(3)))
  ref<-as.matrix(bo[bo$model==name,k]);stopifnot(nrow(ref)==5000)
  compare("bootstrap_5000_draws",as.numeric(rr),as.numeric(ref))
  joint_ok <- sum(apply(is.finite(rr), 1, all)) >= cfg$min_valid
  for (w in 1:3) {
    got<-if(joint_ok) ci0(rr[,w]) else c(NA_real_, NA_real_)
    t0<-valid[valid$stat==k[w],]
    compare("bootstrap_CI",got,c(t0$CI_low_or_min,t0$CI_high_or_max))
    stopifnot(sum(is.finite(rr[,w]))==t0$valid)
  }
  fits[[name]]<<-list(points=pts,stars=rr)
}
de <- function(ix,mode="",M=Y) {
  missing <- matrix(NA_real_,2,5)
  lib <- M[ix,3]
  counts <- M[ix,1:2,drop=FALSE]
  totals <- colSums(counts)
  if(!all(is.finite(lib)&lib>0) || !all(is.finite(totals)&totals>0))return(missing)
  z <- X(ix,mode,lib,TRUE); k <- ncol(z); df <- nrow(z)-k
  eligible <- tryCatch(df>=10 && qr(z,tol=max(dim(z))*.Machine$double.eps)$rank==k &&
                       kappa(z,exact=TRUE)<=1e8,error=function(e) FALSE)
  if(!isTRUE(eligible))return(missing)
  loglib <- log(lib)
  scales<-log(2)*sqrt(mean((a$group[ix]-mean(a$group[ix]))^2))
  if(!is.finite(scales) || !(scales>0))return(missing)
  work <- matrix(NA_real_,2,4)
  for(j in 1:2) {
    value <- tryCatch({
      yf<-counts[,j]
      fit<-glm.fit(z,yf,offset=loglib,family=quasipoisson(link="log"),control=glm.control(epsilon=1e-12,maxit=80))
      if(!isTRUE(fit$converged) || !isTRUE(fit$rank==k))return(missing)
      mu<-fit$fitted.values
      ib<-solve(crossprod(z,mu*z))
      if(!all(is.finite(ib)))return(missing)
      v<-(z%*%ib)[,4]
      hat<-rowSums((z%*%ib)*z)*mu
      if(!all(is.finite(hat)) || !all(1-hat>0))return(missing)
      if(!isTRUE(max(abs(yf-mu))>1e-10))return(missing)
      se<-sqrt(sum((v*(yf-mu)/(1-hat))^2))
      if(!is.finite(se) || !(se>1e-12))return(missing)
      b<-unname(fit$coefficients[4]);cr<-qt(.975,df)
      c(b/scales,(b-cr*se)/scales,(b+cr*se)/scales,2*pt(-abs(b/se),df))
    },error=function(e) NULL)
    if(is.null(value) || !all(is.finite(value)))return(missing)
    work[j,] <- value
  }
  cbind(work,p.adjust(work[,4],method="holm"))
}
g1<-c("ZNF335","ANKLE2"); decols<-c("estimate","CI_low_or_min","CI_high_or_max","P","Holm2")
chkde<-function(name,i,mode="") {
  q<-ps[ps$model==name,];q<-q[match(g1,q$stat),]
  compare("quasi_poisson_HC3_Holm",as.numeric(de(i,mode)),as.numeric(as.matrix(q[,decols])))
}
core("Full_base","","full",ad,co)
core("A_subclass","subclass","full",ad,co)
core("D1_window","","window",ad[keep[ad]],co[keep[co]])
core("D1_matched","","matched",u,v)
for (type in c("subclass", if(cfg$source) "source")) {
  tag<-if(type=="source") "A_subclass_source" else "A_subclass"
  if(type=="source")core(tag,type,"full",ad,co)
  q<-ps[ps$model==tag & ps$stat=="r_base_minus_r_adjusted_AD",]
  x<-fits$Full_base$stars[,1]-fits[[tag]]$stars[,1]
  compare("paired_composition_difference",c(fits$Full_base$points[1]-fits[[tag]]$points[1],ci0(x)),c(q$estimate,q$CI_low_or_min,q$CI_high_or_max))
  loo<-pu[pu$model==tag,]
  stopifnot(nrow(loo)==596)
  rr<-vapply(seq_len(nrow(loo)),function(j) {
    ids<-if(loo$group[j]=="AD") ad else co
    cor0(setdiff(ids,loo$id[j]),type,Y)
  },0)
  compare("LOO",rr,loo$r)
  chkde(if(type=="source") "B_subclass_source" else "B_subclass",seq_len(596),type)
}
chkde("D1_matched_B",c(u,v))
cap<-floor(quantile(Y[ad,3],.25,type=7))
pr<-rep(1,nrow(a))
pr[u]<-pmin(Y[u,3],Y[v,3])/Y[u,3]
pr[v]<-pmin(Y[u,3],Y[v,3])/Y[v,3]
for(mode in c("D2a","D2b")) {
  callb<-list(); zall<-list()
  aa<-if(mode=="D2a")u else ad
  bb<-if(mode=="D2a")v else co
  for(s in cfg$thin_seeds) {
    w<-thi[thi$mode==mode&thi$seed==s,]; i<-w$id
    stopifnot(!anyDuplicated(i),setequal(i,c(aa,bb)))
    Xs<-as.matrix(w[,c("ZNF335","ANKLE2","lib")])
    stopifnot(all(Xs>=0),all(Xs==floor(Xs)), all(Xs<=Y[i,]),
              all(Xs[,3]-rowSums(Xs[,1:2])>=0),
              all(Xs[,3]-rowSums(Xs[,1:2])<=Y[i,3]-rowSums(Y[i,1:2])))
    p<-if(mode=="D2a") pr[i] else pmin(1,cap/Y[i,3])
    compare("thinning_probability",p,w$p)
    stopifnot(all(Xs[p==1,,drop=FALSE]==Y[i[p==1],,drop=FALSE]))
    M<-Y;M[i,]<-Xs
    tg<-cs[cs$mode==mode&cs$seed==s,]
    er<-triple(aa,bb,"",M);compare("thinned_seed_correlations",er,as.numeric(tg[1,c("r_AD","r_Control","delta_r")]))
    zall[[length(zall)+1]]<-er
    if(mode=="D2b") {
      expected<-gs[gs$mode==mode & gs$seed==s,]
      m<-de(c(aa,bb),"",M)
      callb[[length(callb)+1]]<-m[,1]
      compare("thinned_seed_HC3_Holm",as.numeric(m),as.numeric(as.matrix(expected[match(g1,expected$gene),c("estimate","CI_low","CI_high","P","Holm2")])))
    }
  }
  zz<-do.call(rbind,zall)
  ss<-ps[ps$model==mode,]
  for(x in 1:3) compare("seed_summary",c(median(zz[,x]),range(zz[,x])),as.numeric(ss[x,c("estimate","CI_low_or_min","CI_high_or_max")]))
  if(mode=="D2b") {
    bb0<-do.call(rbind,callb)
    ss0<-ps[ps$model=="D2b_B",]
    for(x in 1:2) {
      vals <- bb0[,x]
      expected <- if(all(is.finite(vals))) c(median(vals),range(vals)) else rep(NA_real_,3)
      compare("seed_log2FC_summary",expected,as.numeric(ss0[match(g1[x],ss0$stat),c("estimate","CI_low_or_min","CI_high_or_max")]))
    }
  }
}
stopifnot(max(unlist(bigerr)) < 2e-6)
jsonlite::write_json(list(status="PASS",n_full=length(ad)+length(co),pairs=length(u),cap=unname(cap),
     independent_language="R glm.fit + QR; shared frozen bootstrap indices and thinned UMI to verify estimate, not RNG",
     bootstrap_attempts=5000L,max_abs=bigerr),P("implementation_review.json"),pretty=TRUE,auto_unbox=TRUE,digits=15)
cat("Independent R PASS\n"); print(bigerr)
