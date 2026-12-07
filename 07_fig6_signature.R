# ============================================================
# 07_fig6_signature.R
# Fig 6: 44-gene univariate Cox → LASSO-Cox → stepwise → 2-gene risk score
#        KM and time-dependent ROC (1,3,5 y) in TCGA and GSE44001
# Corrections vs original:
#  - cv.glmnet(..., family="cox") (was "binomial")
#  - Explicit variables (no [3:ncol] loop, no p<1 filter)
#  - timeROC times = c(1,3,5); AUCs extracted from ROC$AUC
#  - External validation uses TCGA coefficients and TCGA cutoff
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(glmnet)
  library(timeROC); library(ggplot2); library(dplyr)
})

tcga <- readRDS("output/tcga_clean.rds")
deg  <- read.table("output/Fig3_DEGs.tsv", header=TRUE, sep="\t",
                   row.names=1, check.names=FALSE)
expr <- readRDS("output/expr_tcga.rds")

d <- tcga[complete.cases(tcga[, c("OS.time","OS","LIPH_group_opt")]), ]
genes <- intersect(rownames(deg), rownames(expr))

# ---------- Univariate Cox on DEGs ----------
uni <- do.call(rbind, lapply(genes, function(g){
  v <- as.numeric(expr[g, d$sample])
  s <- summary(coxph(Surv(OS.time, OS) ~ v))
  data.frame(gene=g, HR=s$conf.int[1,"exp(coef)"],
             p=s$coefficients[1,"Pr(>|z|)"])
}))
uni$FDR <- p.adjust(uni$p, method="BH")
sig_genes <- uni$gene[uni$p < 0.05]
write.table(uni, "output/Fig6A_univariate_Cox.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)
message("Prognostic genes (p<0.05): ", length(sig_genes))

# ---------- LASSO-Cox ----------
X <- t(as.matrix(expr[sig_genes, d$sample]))
y <- Surv(d$OS.time, d$OS)
set.seed(20201015)
fit   <- glmnet(X, y, family="cox")
cvfit <- cv.glmnet(X, y, family="cox")              # FIX: family="cox"
coef_min <- coef(cvfit, s="lambda.min")
lasso_genes <- rownames(coef_min)[as.numeric(coef_min) != 0]
write.table(data.frame(gene=lasso_genes,
                       coef=as.numeric(coef_min)[as.numeric(coef_min)!=0]),
            "output/Fig6BC_lasso_genes.tsv", sep="\t", quote=FALSE, row.names=FALSE)

pdf("output/Fig6B_lasso_path.pdf", width=5, height=4); plot(fit);  dev.off()
pdf("output/Fig6C_lasso_cv.pdf",   width=5, height=4); plot(cvfit); dev.off()

# ---------- Stepwise Cox ----------
dat_step <- data.frame(OS.time=d$OS.time, OS=d$OS,
                       X[, lasso_genes, drop=FALSE])
full   <- coxph(Surv(OS.time, OS) ~ ., data=dat_step)
stepm  <- step(full, direction="both", trace=0)
final_genes <- attr(terms(stepm), "term.labels")
coefs <- coef(stepm)
message("Final signature genes: ", paste(final_genes, collapse=", "))

# ---------- Risk score (TCGA) ----------
X_tcga <- as.matrix(expr[final_genes, , drop=FALSE])
risk_tcga <- as.numeric(t(coefs[final_genes]) %*% X_tcga)
cut_tcga  <- surv_cutpoint(
  data.frame(time=d$OS.time, event=d$OS, risk=risk_tcga[d$sample]),
  time="time", event="event", variables="risk")$cutpoint$cutpoint

d$risk <- risk_tcga[d$sample]
d$risk_group <- factor(ifelse(d$risk > cut_tcga, "High","Low"),
                       levels=c("Low","High"))
write.table(data.frame(sample=d$sample, risk=d$risk, group=d$risk_group,
                       OS.time=d$OS.time, OS=d$OS),
            "output/Fig6D_TCGA_risk.tsv", sep="\t", quote=FALSE, row.names=FALSE)

fit_tcga <- survfit(Surv(OS.time/365.25, OS) ~ risk_group, data=d)
pdf("output/Fig6E_TCGA_KM.pdf", width=5, height=5)
print(ggsurvplot(fit_tcga, data=d, pval=TRUE, risk.table=TRUE,
                 palette=c("#00bfc4","#f8766d"),
                 xlab="Time (years)", ylab="Overall survival")); dev.off()

roc_tcga <- timeROC(T=d$OS.time/365.25, delta=d$OS,
                    marker=d$risk, cause=1, weighting="marginal",
                    times=c(1,3,5), iid=TRUE)
pdf("output/Fig6F_TCGA_ROC.pdf", width=5, height=5)
plot(roc_tcga, time=1, col="green", title=FALSE)
plot(roc_tcga, time=3, col="red",  add=TRUE)
plot(roc_tcga, time=5, col="purple", add=TRUE)
legend("bottomright", lty=1, col=c("green","red","purple"),
       legend=sprintf("%d-year AUC: %.3f (%.3f–%.3f)", c(1,3,5),
                      roc_tcga$AUC,
                      roc_tcga$AUC.lower, roc_tcga$AUC.upper))
dev.off()

# ---------- External validation: GSE44001 ----------
gse_e <- read.table("data/GSE44001_expr.txt", header=TRUE, sep="\t",
                    row.names=1, check.names=FALSE)
gse_c <- read.table("data/GSE44001_clinical.txt", header=TRUE, sep="\t",
                    stringsAsFactors=FALSE)
gse <- cbind(as.data.frame(t(gse_e[, gse_c$sample])),
             gse_c[match(colnames(gse_e[, gse_c$sample]), gse_c$sample), ])
gse$risk <- as.numeric(t(coefs[final_genes]) %*%
                         as.matrix(gse_e[final_genes, gse$sample]))
# FIX: apply TCGA cutoff (fixed coefficients + fixed cutoff = true validation)
gse$risk_group <- factor(ifelse(gse$risk > cut_tcga, "High","Low"),
                         levels=c("Low","High"))
# Sensitivity: manuscript's 4.1 cutoff
gse$risk_group_4.1 <- factor(ifelse(gse$risk > 4.1, "High","Low"),
                             levels=c("Low","High"))

fit_gse <- survfit(Surv(DFS.time/365.25, DFS) ~ risk_group, data=gse)
pdf("output/Fig6G_GSE44001_KM.pdf", width=5, height=5)
print(ggsurvplot(fit_gse, data=gse, pval=TRUE, risk.table=TRUE,
                 palette=c("#00bfc4","#f8766d"),
                 xlab="Time (years)", ylab="Disease-free survival")); dev.off()

roc_gse <- timeROC(T=gse$DFS.time/365.25, delta=gse$DFS,
                   marker=gse$risk, cause=1, weighting="marginal",
                   times=c(1,3,5), iid=TRUE)
pdf("output/Fig6H_GSE44001_ROC.pdf", width=5, height=5)
plot(roc_gse, time=1, col="green", title=FALSE)
plot(roc_gse, time=3, col="red",  add=TRUE)
plot(roc_gse, time=5, col="purple", add=TRUE)
legend("bottomright", lty=1, col=c("green","red","purple"),
       legend=sprintf("%d-year AUC: %.3f", c(1,3,5), roc_gse$AUC))
dev.off()