# ============================================================
# 05_fig4_tme.R
# Fig 4: ESTIMATE, EPIC, ssGSEA, TIMER, xCell
# Corrections vs original:
#  - IOBR syntax fixed (method= inside function call)
#  - TIMER group_list="cesc" (was "luad")
#  - CIBERSORT not required for Fig 4; kept as optional with 2^x-1, perm=1000
#  - Wilcoxon + BH FDR reported for every score
# ============================================================

suppressPackageStartupMessages({
  library(IOBR); library(ggplot2); library(dplyr); library(tidyr)
})

tcga <- readRDS("output/tcga_clean.rds")
expr <- readRDS("output/expr_tcga.rds")

# IOBR wants genes x samples, log-normalized
eset <- as.matrix(expr[, tcga$sample])
storage.mode(eset) <- "numeric"

# ---------- Deconvolution ----------
im_estimate <- deconvo_tme(eset=eset, method="estimate")
im_epic     <- deconvo_tme(eset=eset, method="epic")
im_ssgsea   <- deconvo_tme(eset=eset, method="ssgsea")
im_timer    <- deconvo_tme(eset=eset, method="timer",
                           group_list=rep("cesc", ncol(eset)))
im_xcell    <- deconvo_tme(eset=eset, method="xcell")

# Save raw matrices
for (nm in c("im_estimate","im_epic","im_ssgsea","im_timer","im_xcell")) {
  write.table(get(nm), sprintf("output/Fig4_%s.tsv", nm),
              sep="\t", quote=FALSE, row.names=TRUE)
}

# ---------- Helper: Wilcoxon + FDR per column ----------
compare_scores <- function(score_df, group){
  score_df <- as.data.frame(score_df)
  ids <- intersect(rownames(score_df), names(group))
  res <- do.call(rbind, lapply(colnames(score_df), function(cn){
    v <- as.numeric(score_df[ids, cn])
    g <- group[ids]
    if (length(unique(g)) < 2 || all(is.na(v))) return(NULL)
    wt <- wilcox.test(v ~ g)
    data.frame(cell=cn,
               mean_high=mean(v[g=="High"], na.rm=TRUE),
               mean_low =mean(v[g=="Low"],  na.rm=TRUE),
               p=wt$p.value)
  }))
  res$FDR <- p.adjust(res$p, method="BH")
  res[order(res$p), ]
}

grp <- setNames(tcga$LIPH_group_opt, tcga$sample)

res_est  <- compare_scores(im_estimate, grp);  res_est$method  <- "ESTIMATE"
res_epic <- compare_scores(im_epic,     grp);  res_epic$method <- "EPIC"
res_ss   <- compare_scores(im_ssgsea,   grp);  res_ss$method   <- "ssGSEA"
res_tim  <- compare_scores(im_timer,    grp);  res_tim$method  <- "TIMER"
res_xc   <- compare_scores(im_xcell,    grp);  res_xc$method   <- "xCell"

all_res <- rbind(res_est, res_epic, res_ss, res_tim, res_xc)
write.table(all_res, "output/Fig4_all_stats.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)

# ---------- Boxplots ----------
plot_box <- function(score_df, group, method, file){
  df <- as.data.frame(score_df)
  ids <- intersect(rownames(df), names(group))
  long <- pivot_longer(cbind(df[ids, , drop=FALSE], group=group[ids]),
                       -group, names_to="cell", values_to="score")
  p <- ggplot(long, aes(group, score, fill=group)) +
    geom_boxplot(outlier.size=0.3) +
    facet_wrap(~cell, scales="free_y") +
    scale_fill_manual(values=c(High="#f8766d", Low="#00bfc4")) +
    theme_bw() + labs(title=method, x=NULL, y="Score")
  ggsave(file, p, width=10, height=7)
}
plot_box(im_estimate, grp, "ESTIMATE", "output/Fig4B_ESTIMATE.pdf")
plot_box(im_epic,     grp, "EPIC",     "output/Fig4A_EPIC.pdf")
plot_box(im_ssgsea,   grp, "ssGSEA",   "output/Fig4C_ssGSEA.pdf")
plot_box(im_timer,    grp, "TIMER",    "output/Fig4D_TIMER.pdf")
plot_box(im_xcell,    grp, "xCell",    "output/Fig4E_xCell.pdf")