args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args)) args[1] else '.'
out <- file.path(root,'rexach_acceptance_20261211')
d <- read.csv(file.path(root,'rexach2024_in_counts.csv'))
d <- subset(d, n_IN >= 20)
genes <- c('ZNF335','ANKLE2'); regions <- c('INS','BA4','V1'); groups <- c('Control','AD','PSP','PiD-bvFTD')
pass <- sapply(regions, function(reg) sapply(groups,function(g) {
  s <- d[d$group==g & d$region==reg,]; n <- nrow(s)
  n>0 && all(s$library_raw_sum>0) && all(is.finite(s$age)) && all(s$sex %in% c('male','female')) &&
    all(vapply(genes,function(k) { m <- sum(s[[paste0(k,'_UMI')]]>0); m>=5 && m/n>=.8 },logical(1)))
}))
rownames(pass)<-groups
calc <- function(s, active, model, regs) {
  s <- s[s$group %in% active,]; s$dx <- factor(s$group,levels=active); s$rg <- factor(s$region,levels=regions)
  s$a <- s$age-mean(s$age); s$m <- as.integer(s$sex=='male'); s$centre <- factor(s$site)
  joint <- model=='donor_clustered_CR1'; ols <- model=='logCPM_OLS'
  if (model=='site_adjusted') {
    tab <- table(s$dx,s$centre); stopifnot(ncol(tab)>=2,all(rowSums(tab>0 & rep(tab['Control',]>0,each=nrow(tab)))>0))
  }
  F <- if (joint) ~dx*rg+a+m else if(model=='site_adjusted') ~dx+a+m+centre else ~dx+a+m
  X <- model.matrix(F,s); n <- nrow(X); p <- ncol(X); sc <- if(ols) 1 else log(2)
  pairs <- rbind(c('AD','Control'),c('PSP','Control'),c('PiD-bvFTD','Control'),c('AD','PSP'),c('AD','PiD-bvFTD'))
  ans <- list()
  for (k in genes) {
    y <- s[[paste0(k,'_UMI')]]; o <- log(s$library_raw_sum)
    if(ols) {y <- log2(1e6*y/s$library_raw_sum+.5); fit <- lm.fit(X,y); mu <- fit$fitted.values; w <- rep(1,n)} else {
      fit <- glm.fit(X,y,offset=o,family=poisson(),control=glm.control(epsilon=1e-13,maxit=200)); stopifnot(fit$converged)
      mu <- fit$fitted.values; w <- mu
    }
    stopifnot(fit$rank==p,fit$df.residual>=10)
    A <- X*sqrt(w); K <- chol2inv(chol(crossprod(A))); h <- rowSums((A%*%K)*A); stopifnot(max(h)<1)
    S <- X*(y-mu)
    if (joint) {S <- rowsum(S,s$donor_id); ng <- nrow(S); stopifnot(ng>=20); df <- ng-1; f <- ng/(ng-1)*(n-1)/(n-p)}
    else { S <- S/(1-h); f <- 1; df <- n-p }
    V <- K%*%crossprod(S)%*%K*f/sc^2
    for (reg in regs) for (j in seq_len(nrow(pairs))) {
      g <- pairs[j,]; z <- data.frame(region=reg,model=model,gene=k,comparison=paste(g,collapse=' vs '),estimate=NA_real_,se=NA_real_,ci_low=NA_real_,ci_high=NA_real_,p=NA_real_,df=NA_integer_)
      if (all(g %in% active)) {
        contrast.at <- function(region) {
          frame <- s[rep(1,2),,drop=FALSE]; frame$dx <- factor(g,levels=active); frame$rg <- factor(rep(region,2),levels=regions)
          M <- model.matrix(F,frame); stopifnot(identical(colnames(M),colnames(X))); M[1,]-M[2,]
        }
        L <- if (reg=='Equal-region mean') rowMeans(sapply(regions,contrast.at)) else contrast.at(reg)
        est <- sum(L*fit$coefficients)/sc; se <- sqrt(drop(L%*%V%*%L)); t <- qt(.975,df)
        z[,5:10] <- list(est,se,est-t*se,est+t*se,2*pt(-abs(est/se),df),df)
      }
      ans[[length(ans)+1]] <- z
    }
  }
  do.call(rbind,ans)
}
rows <- list()
for (r in regions) for (m in c(if(r=='INS') 'primary' else 'region_sensitivity','logCPM_OLS','site_adjusted')) {
  rows[[length(rows)+1]] <- calc(d[d$region==r,],groups[pass[,r]],m,r)
}
rows[[length(rows)+1]] <- calc(d,groups[rowSums(pass)==3],'donor_clustered_CR1',c(regions,'Equal-region mean'))
z <- do.call(rbind,rows)
for (field in c('p_holm2','p_holm6','p_holm4')) z[[field]] <- NA_real_
i <- z$model=='primary' & grepl('vs Control$',z$comparison); j <- z$model=='primary' & !i
z$p_holm6[i] <- p.adjust(replace(z$p[i],is.na(z$p[i]),1),'holm')
z$p_holm4[j] <- p.adjust(replace(z$p[j],is.na(z$p[j]),1),'holm')
for (label in unique(z$comparison[i])) { k <- i & z$comparison==label; z$p_holm2[k] <- p.adjust(replace(z$p[k],is.na(z$p[k]),1),'holm') }
write.csv(z,file.path(out,'rexach2024_R_models.csv'),row.names=FALSE,na='')
s <- aggregate(cbind(ZNF335_UMI,ANKLE2_UMI)~region+group,data=d,FUN=length)
s$r <- mapply(function(r,g) { a <- d[d$region==r & d$group==g,]; cor(log2(1e6*a$ZNF335_UMI/a$library_raw_sum+.5),log2(1e6*a$ANKLE2_UMI/a$library_raw_sum+.5),method='spearman') },s$region,s$group)
write.csv(s[,c('region','group','r')],file.path(out,'rexach2024_R_coexp.csv'),row.names=FALSE,na='')
cat(R.version.string,'\nR fitted',sum(!is.na(z$estimate)),'of',nrow(z),'slots\n')
