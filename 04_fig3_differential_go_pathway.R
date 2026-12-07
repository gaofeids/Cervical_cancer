# ============================================================
# 04_fig3_differential_go_pathway.R
# Fig 3: DEGs, volcano, GO, pathway (Mariathasan GSVA)
# Corrections vs original:
#  - Volcano built from limma results (not a template file)
#  - GO uses BH-adjusted q < 0.05
#  - Fig 3C coded as Mariathasan GSVA pathway comparison (matches text)
#  - GSEA-hallmark provided as supplementary (path IDs fixed: HALLMARK only)
# ============================================================

suppressPackageStartupMessages({
  library(limma); library(ggplot2); library(clusterProfiler)
  library(org.Hs.eg.db); library(GSVA); library(GSEABase)
  library(msigdbr); library(enrichplot); library(dplyr)
})

tcga <- readRDS("output/tcga_clean.rds")
expr <- readRDS("output/expr_tcga.rds")

d <- tcga[!is.na(tcga$LIPH_group_opt), ]
X <- as.matrix(expr[, d$sample])
X <- X[rowSums(X > 0) > ncol(X)*0.5, ]      # filter low-expression genes

# ---------- DEGs (limma) ----------
design <- model.matrix(~ 0 + LIPH_group_opt, data=d)
colnames(design) <- levels(d$LIPH_group_opt)
fit  <- lmFit(X, design)
cont <- makeContrasts(High - Low, levels=design)
fit2 <- eBayes(contrasts.fit(fit, cont))
deg  <- topTable(fit2, coef=1, number=Inf, sort.by="P")
deg$gene <- rownames(deg)
write.table(deg, "output/Fig3_DEGs.tsv", sep="\t", quote=FALSE)

deg_sig <- deg[deg$adj.P.Val < 0.05 & abs(deg$logFC) >= 1, ]  # |log2FC|>=1
message("Significant DEGs: ", nrow(deg_sig))

# ---------- Volcano ----------
deg$change <- "NS"
deg$change[deg$adj.P.Val < 0.05 & deg$logFC >=  1] <- "Up"
deg$change[deg$adj.P.Val < 0.05 & deg$logFC <= -1] <- "Down"
pV <- ggplot(deg, aes(logFC, -log10(adj.P.Val), color=change)) +
  geom_point(size=0.8) +
  scale_color_manual(values=c(Up="#f8766d", Down="#00bfc4", NS="grey70")) +
  geom_vline(xintercept=c(-1,1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed") +
  theme_bw() + labs(x="log2 FC (High vs Low)", y="-log10 adj.P")
ggsave("output/Fig3A_volcano.pdf", pV, width=5, height=4)

# ---------- GO enrichment ----------
go <- enrichGO(gene=deg_sig$gene, OrgDb=org.Hs.eg.db, keyType="SYMBOL",
               ont="ALL", pAdjustMethod="BH",
               pvalueCutoff=0.05, qvalueCutoff=0.05, readable=TRUE)
write.table(as.data.frame(go), "output/Fig3B_GO.tsv", sep="\t", quote=FALSE)
pdf("output/Fig3B_GO.pdf", width=7, height=6)
print(barplot(go, showCategory=15, split="ONTOLOGY") + facet_grid(ONTOLOGY~., scales="free"))
dev.off()

# ---------- Fig 3C: Mariathasan GSVA pathway comparison ----------
gmt <- readLines("data/Mariathasan_pathways.gmt")
sets <- strsplit(gmt, "\t")
gs   <- lapply(sets, function(x) x[-c(1,2)])
names(gs) <- sapply(sets, `[`, 1)

Xm <- as.matrix(X)
ss <- gsva(Xm, gs, method="gsva", kcdf="Gaussian", abs.ranking=TRUE)
write.table(ss, "output/Fig3C_Mariathasan_GSVA.tsv", sep="\t", quote=FALSE)

# Wilcoxon per pathway, FDR-corrected
res <- do.call(rbind, lapply(rownames(ss), function(p){
  v  <- ss[p, d$sample]
  g  <- d$LIPH_group_opt
  wt <- wilcox.test(v ~ g)
  data.frame(pathway=p, median_high=median(v[g=="High"]),
             median_low=median(v[g=="Low"]), p=wt$p.value)
}))
res$FDR <- p.adjust(res$p, method="BH")
res <- res[order(res$p), ]
write.table(res, "output/Fig3C_Mariathasan_stats.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)

# Heatmap of top variable pathways
top_p <- res$pathway[1:15]
mm <- ss[top_p, d$sample]
ann <- data.frame(LIPH=d$LIPH_group_opt, row.names=d$sample)
pdf("output/Fig3C_heatmap.pdf", width=8, height=5)
pheatmap::pheatmap(mm, scale="row", annotation_col=ann,
                   show_colnames=FALSE, cluster_cols=TRUE)
dev.off()

# ---------- Supplementary: GSEA hallmark (HALLMARK IDs only) ----------
deg_all <- deg[!is.na(deg$gene), ]
rank <- deg_all$logFC; names(rank) <- deg_all$gene
rank <- sort(rank, decreasing=TRUE)
hallmark <- msigdbr(species="Homo sapiens", category="H") %>%
  dplyr::select(gs_name, gene_symbol)
gsea <- GSEA(rank, TERM2GENE=hallmark, pvalueCutoff=1, pAdjustMethod="BH")
write.table(gsea, "output/Fig3S_gsea_hallmark.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)

# FIX: only HALLMARK_* IDs plotted on this object
top_h <- head(gsea$ID[gsea$p.adjust < 0.25], 5)
pdf("output/Fig3S_gsea_top.pdf", width=6, height=6)
print(gseaplot2(gsea, top_h, pvalue_table=FALSE))
dev.off()