# ============================================================
# 02_fig1_expression_survival.R
# Fig 1: LIPH expression (tumor vs normal), KM by DFS (TCGA, GSE44001)
# Corrections vs original:
#  - Explicit Wilcoxon tumor vs normal (not the IC50 template)
#  - DFS endpoint (matches Results 3.1)
#  - Optimal cutpoint used but flagged; median provided as sensitivity
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2); library(ggpubr); library(survival)
  library(survminer); library(dplyr)
})

tcga  <- readRDS("output/tcga_clean.rds")
expr  <- readRDS("output/expr_tcga.rds")

# ---------- Fig 1A: tumor vs normal (TCGA) ----------
# TCGA has tumor and normal samples; use 'sample_type' column if present
if ("sample_type" %in% colnames(tcga)) {
  tcga$sample_type <- factor(tcga$sample_type,
                             levels=c("Solid Tissue Normal","Primary Tumor"))
  pA <- ggplot(tcga, aes(sample_type, LIPH, fill=sample_type)) +
    geom_violin(trim=FALSE) + geom_boxplot(width=0.15, fill="white") +
    stat_compare_means(method="wilcox.test") +
    theme_bw() + labs(x=NULL, y="LIPH expression (log2 FPKM+1)")
  ggsave("output/Fig1A_TCGA_tumor_normal.pdf", pA, width=4, height=4)
}

# GSE63514 & GSE138080
for (g in c("GSE63514","GSE138080")) {
  e <- read.table(sprintf("data/%s_expr.txt", g), header=TRUE, sep="\t",
                  row.names=1, check.names=FALSE)
  s <- read.table(sprintf("data/%s_samples.txt", g), header=TRUE, sep="\t",
                  stringsAsFactors=FALSE)
  lip <- as.numeric(e["LIPH", s$sample])
  s$LIPH <- lip
  s$group <- factor(s$group, levels=c("Normal","Tumor"))
  p <- ggplot(s, aes(group, LIPH, fill=group)) +
    geom_violin(trim=FALSE) + geom_boxplot(width=0.15, fill="white") +
    stat_compare_means(method="wilcox.test") +
    theme_bw() + labs(x=NULL, y="LIPH expression")
  ggsave(sprintf("output/Fig1A_%s.pdf", g), p, width=4, height=4)
}

# ---------- Fig 1B: DFS, TCGA ----------
d <- tcga[!is.na(tcga$DFS.time) & !is.na(tcga$DFS) &
            !is.na(tcga$LIPH_group_opt), ]
fit <- survfit(Surv(DFS.time/365.25, DFS) ~ LIPH_group_opt, data=d)
pB <- ggsurvplot(fit, data=d, pval=TRUE, conf.int=FALSE,
                 legend.title="LIPH", legend.labs=c("Low","High"),
                 risk.table=TRUE, palette=c("#00bfc4","#f8766d"),
                 xlab="Time (years)", ylab="Disease-free survival")
pdf("output/Fig1B_TCGA_DFS.pdf", width=5, height=5); print(pB); dev.off()

# Sensitivity: median split
fit_med <- survfit(Surv(DFS.time/365.25, DFS) ~ LIPH_group_med, data=d)
pdf("output/Fig1B_TCGA_DFS_median.pdf", width=5, height=5)
print(ggsurvplot(fit_med, data=d, pval=TRUE,
                 palette=c("#00bfc4","#f8766d"))); dev.off()

# ---------- Fig 1C: DFS, GSE44001 ----------
gse_e <- read.table("data/GSE44001_expr.txt", header=TRUE, sep="\t",
                    row.names=1, check.names=FALSE)
gse_c <- read.table("data/GSE44001_clinical.txt", header=TRUE, sep="\t",
                    stringsAsFactors=FALSE)
gse   <- cbind(as.data.frame(t(gse_e[, gse_c$sample])),
               gse_c[match(colnames(gse_e[, gse_c$sample]), gse_c$sample), ])
gse$LIPH <- as.numeric(gse$LIPH)

# Data-driven cutpoint in validation set – flagged in manuscript
c_gse <- surv_cutpoint(gse, time="DFS.time", event="DFS", variables="LIPH")
gse$LIPH_group <- factor(
  ifelse(gse$LIPH > c_gse$cutpoint$cutpoint, "High","Low"),
  levels=c("Low","High"))

fitC <- survfit(Surv(DFS.time/365.25, DFS) ~ LIPH_group, data=gse)
pC <- ggsurvplot(fitC, data=gse, pval=TRUE, conf.int=FALSE,
                 legend.title="LIPH", legend.labs=c("Low","High"),
                 risk.table=TRUE, palette=c("#00bfc4","#f8766d"),
                 xlab="Time (years)", ylab="Disease-free survival")
pdf("output/Fig1C_GSE44001_DFS.pdf", width=5, height=5); print(pC); dev.off()