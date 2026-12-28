args <- commandArgs(trailingOnly=TRUE)
base <- normalizePath(args[1], winslash="/", mustWork=TRUE)
stopifnot(requireNamespace("sandwich", quietly=TRUE), requireNamespace("lmtest", quietly=TRUE))
print(R.version.string)
readone <- function(name) read.csv(file.path(base,name),check.names=FALSE)
all <- list(); i <- 1
for (key in c("psychad","rexach")) for (gene in c("ZNF335","ANKLE2")) {
    f1 <- sprintf("%s_%s_R_design.csv",key,gene)
    f2 <- sprintf("%s_%s_R_contrast.csv",key,gene)
    d <- readone(f1); contrasts <- readone(f2)
    X <- as.matrix(d[,-c(1,2)]); C <- as.matrix(contrasts[,-1,drop=FALSE])
    stopifnot(identical(colnames(X),colnames(C)))
    f <- glm.fit(X,d$y,offset=d$offset,family=poisson(),control=glm.control(epsilon=1e-13,maxit=200))
    stopifnot(f$converged && f$rank==ncol(X),f$df.residual>=10)
    w <- f$fitted.values
    A <- X*sqrt(w); K <- chol2inv(chol(crossprod(A)))
    H <- rowSums((A %*% K)*A)
    S <- X*(f$residuals*w/(1-H))
    V <- K %*% crossprod(S) %*% K/log(2)^2
    delta <- drop(C %*% f$coefficients)/log(2)
    se <- sqrt(rowSums((C %*% V)*C))
    z <- qt(.975,f$df.residual)
    all[[i]] <- data.frame(cohort=key,gene=gene,comparison=contrasts$comparison,estimate=delta,se=se,
          ci_low=delta-z*se,ci_high=delta+z*se,p=2*pt(-abs(delta/se),f$df.residual),
          df=f$df.residual,check.names=FALSE)
    cat(key,gene,"rank",f$rank,"n",nrow(X),"residual_df",f$df.residual,"max_hat",max(H),"\n")
    i <- i+1
}
write.csv(do.call(rbind,all),file.path(base,"core_R_recheck.csv"),row.names=FALSE)

