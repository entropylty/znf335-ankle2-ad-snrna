## Independent from donor counts and the frozen specification, not Python design matrices.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L)
setwd(args[1])
read <- function(f, ...) read.csv(f, check.names=FALSE, stringsAsFactors=FALSE, ...)
d <- read("psychad_cross_disease_counts.csv", colClasses=c(donor_id="character"))
stopifnot(!anyDuplicated(d$donor_id), all(d$n_inhibitory >= 20))
genes <- c("ZNF335", "ANKLE2")
groups <- c("AD","tauopathy","LBD","VaD","Control")
subclass <- c("IN_ADARB2","IN_LAMP5_LHX6","IN_LAMP5_RELN","IN_PVALB_CHC","IN_SST","IN_VIP")
for (x in subclass) d[[x]] <- d[[x]] / d$n_inhibitory
d$Male <- as.integer(d$sex=="male")
d$log_depth <- log(d$library_raw_sum)
for (g in genes) d[[paste0("C_",g)]] <- log2(1e6*d[[paste0(g,"_UMI")]]/d$library_raw_sum + 0.5)
released <- sapply(split(d,d$group), function(a) {
    all(is.finite(a$age), a$sex %in% c("male","female"), is.finite(a$log_depth)) &&
    all(sapply(genes,function(g) {
        h <- sum(a[[paste0(g,"_UMI")]]>0)
        h>=5 && h/nrow(a)>=0.8
    }))
})
core <- d[d$group %in% groups,]
lims <- sapply(split(core$age,core$group),quantile,probs=c(.05,.95),type=7,names=FALSE)
lo <- max(lims[1,]); hi <- min(lims[2,])
window <- core[core$age>=lo & core$age<=hi,]
ftd <- d[d$group %in% c("FTD","Control"),]
checks <- function(X) {
    if (!nrow(X)) return(NULL)
    z <- X
    for (i in seq_len(ncol(X))) {
        if(i>1) z[,i] <- z[,i]-mean(z[,i])
        size <- sqrt(sum(z[,i]^2))
        if(size>0) z[,i] <- z[,i]/size
    }
    v <- svd(z, nu=0, nv=0)$d
    rank <- sum(v>max(dim(z))*max(v)*.Machine$double.eps)
    df <- nrow(X)-rank
    cond <- max(v)/min(v)
    if(rank<ncol(X) || df<10 || cond>1e8) return(NULL)
    c(rank=rank,df=df,condition=cond,smallest_singular=min(v))
}
fit <- function(x,y,off,ols,df) {
    if (ols) {
        f <- lm.fit(x,y)
        mu <- f$fitted.values; w <- rep(1,length(y)); k <- 1
    } else {
        f <- glm.fit(x,y,offset=off,family=poisson(),control=glm.control(epsilon=1e-13,maxit=200))
        if (!f$converged) return(NULL)
        mu <- f$fitted.values; w <- mu; k <- log(2)
    }
    wx <- sqrt(w)*x
    bread <- chol2inv(chol(crossprod(wx)))
    h <- rowSums((wx %*% bread)*wx)
    if (any(!is.finite(h)) || max(h)>=1-1e-10) return(NULL)
    S <- x*((y-mu)/(1-h))
    list(beta=f$coefficients/k,V=bread %*% crossprod(S) %*% bread/k^2,df=df)
}
compute_model <- function(name, source, terms, ols=FALSE, exploratory=FALSE) {
    gset <- if (exploratory) c("FTD","Control") else groups
    tests <- data.frame(a=setdiff(gset,"Control"),b="Control")
    if(!exploratory) tests <- rbind(tests,data.frame(a="AD",b=c("tauopathy","LBD","VaD")))
    active <- gset[released[gset] & gset %in% source$group]
    t <- source[source$group %in% active,]
    z <- NULL
    if("Control" %in% active && nrow(t)) {
        t$Age <- t$age-mean(t$age)
        X <- matrix(1,nrow(t),1,dimnames=list(NULL,"Intercept"))
        for(k in setdiff(active,"Control")) X <- cbind(X,setNames(data.frame(as.numeric(t$group==k)),k))
        X <- as.matrix(cbind(X,t[terms]))
        z <- checks(X)
    }
    out <- list(); at <- 0
    for(g in genes) {
        f <- if (is.null(z)) NULL else fit(X,t[[if (ols) paste0("C_",g) else paste0(g,"_UMI")]],t$log_depth,ols,z[["df"]])
        for(i in seq_len(nrow(tests))) {
            a <- tests$a[i]; b <- tests$b[i]
            r <- data.frame(model=name,gene=g,comparison=paste(a,"vs",b),numerator=a,denominator=b,
                 n1=sum(source$group==a),n0=sum(source$group==b),estimate=NA_real_,se=NA_real_,
                 ci_low=NA_real_,ci_high=NA_real_,p=NA_real_,n_model=NA_integer_,df=NA_integer_)
            if(!is.null(f) && all(c(a,b) %in% active)) {
                L <- as.numeric(colnames(X)==a)-as.numeric(colnames(X)==b)
                est <- drop(crossprod(L,f$beta)); se <- sqrt(drop(crossprod(L,f$V %*% L)))
                if(is.finite(se) && se>0) {
                    margin <- qt(.975,f$df)*se
                    r[1,c("estimate","se","ci_low","ci_high","p","n_model","df")] <-
                        list(est,se,est-margin,est+margin,if(exploratory) NA_real_ else 2*pt(-abs(est/se),f$df),nrow(t),f$df)
                }
            }
            at <- at+1;out[[at]] <- r
        }
    }
    m <- do.call(rbind,out)
    m$p_holm2 <- m$p_holm6 <- NA_real_
    fix <- function(a) p.adjust(replace(a,is.na(a),1),"holm")
    if(!exploratory) {
        for(a in setdiff(gset,"Control")) {
            idx <- m$numerator==a & m$denominator=="Control"
            m$p_holm2[idx] <- fix(m$p[idx])
        }
        idx <- m$numerator!="AD" & m$denominator=="Control"
        stopifnot(sum(idx)==6); m$p_holm6[idx] <- fix(m$p[idx])
        idx <- m$denominator!="Control"
        stopifnot(sum(idx)==6); m$p_holm6[idx] <- fix(m$p[idx])
    }
    m
}
basic <- c("Age","Male")
rr <- rbind(compute_model("primary",core,basic),
    compute_model("subclass",core,c(basic,subclass)),compute_model("age_overlap",window,basic),
    compute_model("logCPM_OLS",core,basic,ols=TRUE),compute_model("FTD_exploratory",ftd,basic,exploratory=TRUE))
write.csv(rr,"psychad_R_models.csv",row.names=FALSE)
partial <- function(X,Y,diagnose=FALSE) {
    z <- checks(X)
    if(is.null(z)) return(if(diagnose) NULL else NA_real_)
    ranks <- cbind(rank(Y[,1],ties.method="average"),rank(Y[,2],ties.method="average"))
    # QR residualizes the two ranked outcomes; no use of Python coefficients or ranks.
    res <- qr.resid(qr(X,tol=1e-11), ranks)
    if(any(sqrt(colSums((sweep(res,2,colMeans(res)))^2))<=1e-9)) return(if(diagnose) NULL else NA_real_)
    r <- cor(res[,1],res[,2])
    if(diagnose) list(r=r,diag=z) else r
}
corr <- function(name,source,sub=FALSE) {
    bygroup <- list(); loo <- list()
    for(g in c("tauopathy","LBD","VaD","AD","Control")) {
        a <- source[source$group==g,]
        a <- a[order(a$donor_id,method="radix"),]
        n <- nrow(a)
        X <- cbind(Intercept=1,age=a$age-mean(a$age),Male=a$Male,depth=a$log_depth-mean(a$log_depth))
        if(sub) X <- cbind(X,as.matrix(a[subclass]))
        Y <- as.matrix(a[paste0("C_",genes)])
        obs <- if(n>0 && released[[g]]) partial(X,Y,TRUE) else NULL
        z <- data.frame(model=name,group=g,n=n,r=NA_real_,p=NA_real_,ci_low=NA_real_,ci_high=NA_real_,
                        loo_low=NA_real_,loo_high=NA_real_,bootstrap_valid=0L,loo_valid=0L,
                        partial_df=NA_integer_,rank=NA_integer_,condition=NA_real_,smallest_singular=NA_real_)
        if(!is.null(obs)) {
            df <- n-obs$diag[["rank"]]-1L
            z$r <- obs$r; z$partial_df <- df
            z$p <- 2*pt(-abs(obs$r)*sqrt(df/max(1e-30,1-obs$r^2)),df)
            for(k in c("rank","condition","smallest_singular")) z[[k]]<-obs$diag[[k]]
            con <- gzfile(file.path("psychad_main_a_work",sprintf("draws_%s_%s.bin.gz",name,g)),"rb")
            b <- readBin(con,integer(),n=5000L*n,size=4L,endian="little");close(con)
            stopifnot(length(b)==5000L*n,all(b>=1L & b<=n))
            b <- matrix(b,nrow=5000L,byrow=TRUE)
            bs <- apply(b,1,function(i) partial(X[i,,drop=FALSE],Y[i,,drop=FALSE]))
            keep <- is.finite(bs);z$bootstrap_valid <- sum(keep)
            if(z$bootstrap_valid>=4500) z[1,c("ci_low","ci_high")] <- as.list(quantile(bs[keep],c(.025,.975),type=7,names=FALSE))
            l <- vapply(seq_len(n),function(i) partial(X[-i,,drop=FALSE],Y[-i,,drop=FALSE]),0.0)
            loo[[g]] <- data.frame(model=name,group=g,held_out_donor_id=a$donor_id,r=l)
            keep <- is.finite(l);z$loo_valid<-sum(keep)
            if(z$loo_valid>0) z[1,c("loo_low","loo_high")] <- as.list(range(l[keep]))
        }
        bygroup[[g]] <- z
        cat(name,g,n,z$r,z$bootstrap_valid,z$loo_valid,"\n")
    }
    list(groups=do.call(rbind,bygroup),loo=do.call(rbind,loo))
}
cs <- list(corr("primary",core),corr("subclass",core,TRUE),corr("age_overlap",window))
write.csv(do.call(rbind,lapply(cs,`[[`,"groups")),"psychad_R_coexp.csv",row.names=FALSE)
write.csv(do.call(rbind,lapply(cs,`[[`,"loo")),"psychad_R_coexp_loo.csv",row.names=FALSE)
cat("Independent R complete. Common age window",lo,hi,". R version",R.version.string,"\n")
