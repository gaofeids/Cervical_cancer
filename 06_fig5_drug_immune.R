# ============================================================
# 06_fig5_drug_immune.R
# Fig 5: pRRophetic IC50, CYT, TLS, immune checkpoints
# Corrections vs original:
#  - Drug loop rewritten; two-sided Wilcoxon + BH FDR
#  - CYT = geometric mean of GZMA, PRF1 (as stated in Methods)
#  - TLS = GSVA score on the 9-gene TLS set
#  - Checkpoint correlations use BH-adjusted p
# ============================================================

suppressPackageStartupMessages({
  library(pRRophetic); library(GSVA); library(ggplot2); library(dplyr)
  library(tidyr); library(psych)
})

tcga <- readRDS("output/tcga_clean.rds")
expr <- readRDS("output/expr_tcga.rds")

# ---------- Drug sensitivity ----------
dat <- as.matrix(expr[, tcga$sample]); storage.mode(dat) <- "numeric"
grp <- setNames(tcga$LIPH_group_opt, tcga$sample)
drugs <- readLines("data/drug_list.txt")

ic50 <- list()
for (dr in drugs) {
  set.seed(1248103)
  v <- pRRopheticPredict(testMatrix=dat, drug=dr,
                         tissueType="allSolidTumors", selection=1)
  ic50[[dr]] <- v
}
ic50_df <- as.data.frame(do.call(cbind, ic50))

# Two-sided Wilcoxon + BH
drug_p <- do.call(rbind, lapply(colnames(ic50_df), function(dr){
  v <- ic50_df[[dr]][names(grp)]
  g <- grp
  wt <- wilcox.test(v ~ g)
  data.frame(drug=dr,
             median_high=median(v[g=="High"], na.rm=TRUE),
             median_low =median(v[g=="Low"],  na.rm=TRUE),
             p=wt$p.value)
}))
drug_p$FDR <- p.adjust(drug_p$p, method="BH")
drug_p <- drug_p[order(drug_p$p), ]
write.table(drug_p, "output/Fig5A_drug_stats.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)
message("Drugs with FDR < 0.05: ", sum(drug_p$FDR < 0.05), " / ", nrow(drug_p))

# Top-3 boxplots
top3 <- drug_p$drug[1:3]
for (dr in top3) {
  df <- data.frame(group=grp, IC50=ic50_df[[dr]][names(grp)])
  p <- ggplot(df, aes(group, IC50, fill=group)) +
    geom_boxplot() +
    scale_fill_manual(values=c(High="#f8766d", Low="#00bfc4")) +
    theme_bw() + labs(title=dr, x=NULL, y="Predicted IC50")
  ggsave(sprintf("output/Fig5A_%s.pdf", dr), p, width=4, height=4)
}

# ---------- CYT score ----------
cyt <- sqrt(expr["GZMA", tcga$sample] * expr["PRF1", tcga$sample])
tcga$CYT <- cyt
df_cyt <- data.frame(group=grp, CYT=cyt[names(grp)])
p_cyt <- ggplot(df_cyt, aes(group, CYT, fill=group)) +
  geom_boxplot() +
  stat_compare_means(method="wilcox.test") +
  scale_fill_manual(values=c(High="#f8766d", Low="#00bfc4")) +
  theme_bw() + labs(x=NULL, y="CYT score")
ggsave("output/Fig5B_CYT.pdf", p_cyt, width=4, height=4)

# ---------- TLS score (GSVA) ----------
tls_genes <- readLines("data/TLS_genes.txt")
tls_set   <- list(TLS=tls_genes)
tls_score <- gsva(as.matrix(expr[, tcga$sample]), tls_set,
                  method="gsva", kcdf="Gaussian", abs.ranking=TRUE)["TLS", ]
df_tls <- data.frame(group=grp, TLS=tls_score[names(grp)])
p_tls <- ggplot(df_tls, aes(group, TLS, fill=group)) +
  geom_boxplot() + stat_compare_means(method="wilcox.test") +
  scale_fill_manual(values=c(High="#f8766d", Low="#00bfc4")) +
  theme_bw() + labs(x=NULL, y="TLS score")
ggsave("output/Fig5E_TLS.pdf", p_tls, width=4, height=4)

# ---------- Immune checkpoints: correlation + boxplot ----------
ckpt <- readLines("data/immune_checkpoints.txt")
ckpt <- intersect(ckpt, rownames(expr))
X <- t(expr[ckpt, tcga$sample])
cors <- corr.test(X, tcga$LIPH, method="pearson", adjust="BH")
cor_df <- data.frame(gene=rownames(cors$r),
                     r=as.numeric(cors$r),
                     p_adj=as.numeric(cors$p.adj))
write.table(cor_df, "output/Fig5C_checkpoint_cor.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)

# Boxplot of checkpoints by LIPH group
long <- pivot_longer(cbind(as.data.frame(X), group=grp),
                     -group, names_to="gene", values_to="expr")
p_cp <- ggplot(long, aes(gene, expr, fill=group)) +
  geom_boxplot(outlier.size=0.2) +
  scale_fill_manual(values=c(High="#f8766d", Low="#00bfc4")) +
  theme_bw() + theme(axis.text.x=element_text(angle=45, hjust=1)) +
  labs(x=NULL, y="Expression")
ggsave("output/Fig5D_checkpoints_box.pdf", p_cp, width=7, height=4)