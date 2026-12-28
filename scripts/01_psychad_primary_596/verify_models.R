args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
out <- args[1]
options(digits=17)
input <- file.path(dirname(out), "PsychAD_two_gene_counts_v1_20261125", "donor_counts.csv")
x <- read.csv(input, check.names=FALSE, fileEncoding="UTF-8-BOM")
genes <- c("ZNF335", "ANKLE2")
y <- as.matrix(x[paste0(genes,"_UMI")])
colnames(y) <- genes
ad <- x$group=="AD"
stopifnot(nrow(x)==596L, sum(ad)==332L, sum(x$n_inhibitory)==344503L,
          sum(rowSums(y)==0 & ad)==1L, !anyDuplicated(x$donor))
center <- function(t) t-mean(t)
logL <- log(x$library_raw_sum)
logN <- center(log(x$n_inhibitory))
a <- center(x$age)
sex <- as.integer(x$sex=="male")
cp <- log2(1e6*sweep(y,1,x$library_raw_sum,"/")+.5)
sp <- splines::ns(x$age,knots=c(75,88),Boundary.knots=c(20,105),intercept=FALSE)
inwin <- x$age>=64.55 & x$age<=96.85
stopifnot(sum(ad & inwin)==286L, sum(!ad & inwin)==171L)
nuis <- cbind(1,a,sex,center(logL))
fitcorr <- function(v, z) {
  dec <- qr(z)
  stopifnot(dec$rank==ncol(z))
  e <- qr.resid(dec,apply(v,2,rank,ties.method="average"))
  r <- as.numeric(cor(e[,1],e[,2]))
  df <- nrow(v)-dec$rank-1L
  c(r=r,P=2*pt(abs(r)*sqrt(df/(1-r*r)),df,lower.tail=FALSE),df=df)
}
write <- function(data,name) write.csv(data,file.path(out,name),row.names=FALSE)
grp <- list(AD=which(ad),Control=which(!ad))
co <- list()
rr <- list()
loo <- list()
for (nm in names(grp)) {
  ids <- grp[[nm]]
  yy <- cp[ids,,drop=FALSE]
  zz <- nuis[ids,,drop=FALSE]
  f <- gzfile(file.path(out,paste0("bootstrap_indices_",nm,".csv.gz")),"rt")
  i <- as.matrix(read.table(f,sep=",",header=FALSE,colClasses="integer"))
  close(f)
  stopifnot(nrow(i)==5000L,ncol(i)==length(ids), min(i)>=1L,max(i)<=length(ids))
  bs <- vapply(seq_len(nrow(i)),function(k){
    choose <- i[k,]
    fitcorr(yy[choose,,drop=FALSE],zz[choose,,drop=FALSE])[["r"]]
  },numeric(1))
  ll <- t(vapply(seq_along(ids),function(k){
    fitcorr(yy[-k,,drop=FALSE],zz[-k,,drop=FALSE])
  }, c(r=0,P=0,df=0)))
  ci <- as.numeric(quantile(bs,c(.025,.975),type=7))
  cc <- fitcorr(yy,zz)
  co[[nm]] <- data.frame(group=nm,estimate=cc[["r"]],P=cc[["P"]],df=cc[["df"]],
                          CI_low=ci[1],CI_high=ci[2],loo_min=min(ll[,"r"]),loo_max=max(ll[,"r"]))
  rr[[nm]] <- bs
  loo[[nm]] <- data.frame(group=nm,omitted_donor=x$donor[ids],ll, row.names=NULL)
}
dd <- rr$AD-rr$Control
ci <- as.numeric(quantile(dd,c(.025,.975),type=7))
co$Delta <- data.frame(group="AD - Control",estimate=co$AD$estimate-co$Control$estimate,
                       P=NA_real_,df=NA_real_,CI_low=ci[1],CI_high=ci[2],loo_min=NA_real_,loo_max=NA_real_)
write(do.call(rbind,co),"R_correlations.csv")
write(do.call(rbind,loo),"R_loo_verification.csv")
write(data.frame(iteration=seq_along(dd),AD=rr$AD,Control=rr$Control,delta=dd),"R_bootstrap_verification.csv")
hc3 <- function(v, X, off, linear) {
  if (linear) {
    fit <- lm.fit(X,v)
    f <- as.vector(X %*% fit$coefficients)
    w <- rep(1,length(v))
  } else {
    fit <- glm.fit(x=X,y=v,family=quasipoisson(),offset=off,
                   control=glm.control(epsilon=1e-12,maxit=200))
    stopifnot(fit$converged)
    f <- fit$fitted.values
    w <- f
  }
  stopifnot(fit$rank==ncol(X))
  # Solve weighted QR of the design for bread and diagonal leverages.
  weighted <- X * sqrt(w)
  U <- qr.R(qr(weighted))
  V <- chol2inv(U)
  h <- rowSums((weighted %*% V)*weighted)
  stopifnot(max(h)<1)
  infl <- (X %*% V)[,2]*(v-f)/(1-h)
  scale <- if(linear) 1 else log(2)
  b <- unname(fit$coefficients[2])/scale
  se <- sqrt(sum(infl^2))/scale
  df <- length(v)-fit$rank
  q <- qt(.975,df)
  c(estimate=b,SE=se,CI_low=b-q*se,CI_high=b+q*se,P=2*pt(-abs(b/se),df),df=df)
}
base <- cbind(1,as.integer(ad),a,sex)
designs <- list(B_primary=base,G1=base,G2=cbind(1,as.integer(ad),sp,sex),
                G3=cbind(base,logN),G4=base)
bb <- lapply(names(designs),function(nm) {
  keep <- if(nm=="G4") inwin else rep(TRUE,nrow(x))
  k <- t(vapply(seq_along(genes),function(g)
    hc3(if(nm=="G1") cp[keep,g] else y[keep,g],
        designs[[nm]][keep,,drop=FALSE],logL[keep],nm=="G1"),numeric(6)))
  cl <- c("estimate","SE","CI_low","CI_high","P","df")
  colnames(k) <- cl
  data.frame(model=nm,gene=genes,k,Holm2=p.adjust(k[,"P"],method="holm",n=2L))
})
write(do.call(rbind,bb),"R_group_verification.csv")
sr <- lapply(seq_along(genes),function(g) {
  f <- glm.fit(cbind(1,a,sex)[ad,,drop=FALSE],y[ad,g],family=quasipoisson(),offset=logL[ad],
     control=glm.control(epsilon=1e-12,maxit=200))
  stopifnot(f$converged)
  (y[ad,g]-f$fitted.values)/sqrt(f$fitted.values)
})
s <- rbind(S1=fitcorr(do.call(cbind,sr),matrix(1,sum(ad),1)),
           S2=fitcorr(cp[ad,,drop=FALSE],cbind(nuis,logN)[ad,,drop=FALSE]),
           S3=fitcorr(cp[ad,,drop=FALSE],cbind(1,sp,sex,center(logL))[ad,,drop=FALSE]),
           S4=fitcorr(cp[ad & inwin,,drop=FALSE],nuis[ad & inwin,,drop=FALSE]))
write(data.frame(model=rownames(s),estimate=s[,"r"],P=s[,"P"],row.names=NULL),"R_sensitivity_verification.csv")
cat(R.version.string,"\n")
cat("R checks produced estimates from donor CSV; 10,000 re-ranks and all 596 LOO rows.\n")

