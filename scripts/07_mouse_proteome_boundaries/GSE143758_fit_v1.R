suppressPackageStartupMessages({library(edgeR); library(limma)})
o <- "results/mouse_three_20261119"
p <- function(n) file.path(o,paste0("GSE143758_",n,"_v1.csv"))
genes <- c("Zfp335","Ankle2")
dest <- p("all_nuclei_results")
dpath <- p("all_nuclei_mouse_expression")
rpath <- p("primary_results")
stopifnot(!any(file.exists(c(dest,dpath,rpath))))
md <- read.csv(p("all_nuclei_mouse_design"), stringsAsFactors=FALSE)
a <- read.csv(p("all_nuclei_mouse_counts"),row.names=1,check.names=FALSE)
stopifnot(identical(names(a),md$mouse), sum(md$nuclei)==55367L, ncol(a)==8L,nrow(a)==18438L,all(a>=0),
          identical(as.numeric(rowSums(a[genes,])),c(593,1036)), length(unique(md$mouse))==8L)
md$batch <- factor(md$batch)
md$genotype <- factor(md$genotype, levels=c("WT","5xFAD"))
stopifnot(all(table(md$genotype,md$batch)==2L))
X <- model.matrix(~batch+genotype,md)
stopifnot(qr(X)$rank==ncol(X),nrow(X)-ncol(X)==5)
y <- DGEList(a, group=md$genotype)
keep <- filterByExpr(y,design=X)
y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method="TMM")
v <- voom(y,X,plot=FALSE)
fit <- eBayes(lmFit(v,X),robust=TRUE)
co <- "genotype5xFAD"
tt <- topTable(fit,coef=co,number=Inf,sort.by="none",confint=TRUE)
f <- data.frame(gene=genes, retained=genes %in% rownames(tt),
                raw_umi_WT=rowSums(a[genes,md$genotype=="WT",drop=FALSE]),
                raw_umi_5xFAD=rowSums(a[genes,md$genotype=="5xFAD",drop=FALSE]),
                log2FC=tt[genes,"logFC"],CI_low=tt[genes,"CI.L"],CI_high=tt[genes,"CI.R"],
                P=tt[genes,"P.Value"])
f$Holm2 <- p.adjust(f$P,method="holm",n=2)
j <- which(f$retained)
g <- genes[j]
if(length(j)){
  stopifnot(isTRUE(all.equal(unname(f$log2FC[j]),unname(fit$coef[g,co]))),
            all(f$CI_low[j]<=f$log2FC[j] & f$CI_high[j]>=f$log2FC[j]),
            isTRUE(all.equal(unname(f$P[j]),unname(2*pt(-abs(fit$t[g,co]),fit$df.total[match(g,rownames(fit))])))))
}
primary <- data.frame(gene=genes, log2FC=NA_real_,CI_low=NA_real_,CI_high=NA_real_,P=NA_real_,Holm6=NA_real_,
                      status="not_tested_author_inhibitory_barcode_labels_unverified")
e <- data.frame(mouse=md$mouse,genotype=md$genotype,batch=md$batch,nuclei=md$nuclei,
                Zfp335_UMI=as.integer(a[genes[1],]),Ankle2_UMI=as.integer(a[genes[2],]))
for (g in genes) e[[paste0(g,"_logCPM")]] <- if(g %in% rownames(v$E)) as.numeric(v$E[g,]) else rep(NA_real_,nrow(md))
ad <- e[e$genotype=="5xFAD",]
rho <- if(all(f$retained) && sd(ad$Zfp335_logCPM)>0 && sd(ad$Ankle2_logCPM)>0) cor(ad$Zfp335_logCPM,ad$Ankle2_logCPM,method="spearman") else NA_real_
write.csv(f,dest,row.names=FALSE)
write.csv(e,dpath,row.names=FALSE)
write.csv(primary,rpath,row.names=FALSE)
stopifnot(nrow(read.csv(dest))==2L,nrow(read.csv(dpath))==8L,all(is.na(read.csv(rpath)$P)))
cat("genes_retained=",sum(keep)," rank=",qr(X)$rank," residual_df=",nrow(X)-ncol(X)," 5xFAD_only_Spearman_n4=",rho,"\n",sep="")
print(f,row.names=FALSE,digits=9)
print(primary,row.names=FALSE)
print(sessionInfo())