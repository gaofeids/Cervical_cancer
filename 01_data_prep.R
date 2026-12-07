# ============================================================
# 01_data_prep.R
# Common data loading, cleaning, FIGO collapse, LIPH grouping
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(dplyr)
})

set.seed(12345)
dir.create("output", showWarnings = FALSE)

# ---- 1. Read TCGA ----
expr <- read.table("data/TCGA_CESC_expr.txt", header=TRUE, sep="\t",
                   check.names=FALSE, row.names=1)
cli  <- read.table("data/TCGA_CESC_clinical.txt", header=TRUE, sep="\t",
                   check.names=FALSE, stringsAsFactors=FALSE)

# Harmonize sample IDs (TCGA barcodes to 15-char)
colnames(expr) <- substr(colnames(expr), 1, 15)
cli$sample     <- substr(cli$sample,   1, 15)
cli <- cli[!duplicated(cli$sample), ]

# Ensure numeric
for (v in c("OS","OS.time","DFS","DFS.time","age")) {
  if (v %in% colnames(cli)) cli[[v]] <- as.numeric(cli[[v]])
}

# ---- 2. FIGO extraction & collapse ----
extract_figo <- function(x){
  x   <- toupper(trimws(as.character(x)))
  x   <- gsub("^STAGE\\s*", "", x)
  out <- sub("^(IV|III|II|I).*$", "\\1", x)          # ordered alternation
  out[!out %in% c("I","II","III","IV")] <- NA
  out
}
cli$FIGO_4 <- factor(extract_figo(cli$stage),
                     levels = c("I","II","III","IV"))
cli$FIGO_group <- ifelse(cli$FIGO_4 %in% c("I","II"),   "Early (I-II)",
                         ifelse(cli$FIGO_4 %in% c("III","IV"), "Advanced (III-IV)", NA))
cli$FIGO_group <- factor(cli$FIGO_group,
                         levels = c("Early (I-II)","Advanced (III-IV)"))
cli$N <- factor(cli$N)
cli$T <- factor(cli$T)

# QC table – report in Methods
figo_qc <- cli %>%
  group_by(FIGO_group) %>%
  summarise(n = n(), deaths_OS = sum(OS==1, na.rm=TRUE),
            deaths_DFS = sum(DFS==1, na.rm=TRUE), .groups="drop")
write.table(figo_qc, "output/figo_qc.tsv", sep="\t", quote=FALSE, row.names=FALSE)

# ---- 3. Assemble analysis data frame ----
same <- intersect(colnames(expr), cli$sample)
tcga <- cbind(
  as.data.frame(t(expr[, same, drop=FALSE])),   # samples x genes
  cli[match(same, cli$sample), ]
)
tcga$LIPH <- as.numeric(tcga$LIPH)

# ---- 4. LIPH high/low grouping (optimal cutpoint; note type-I inflation) ----
# Primary: surv_cutpoint on DFS (matches Fig 1). Sensitivity: median.
grp_df <- tcga[!is.na(tcga$DFS.time) & !is.na(tcga$DFS), ]
cut_dfs <- surv_cutpoint(grp_df, time="DFS.time", event="DFS",
                         variables="LIPH")
tcga$LIPH_group_opt <- ifelse(tcga$LIPH > cut_dfs$cutpoint$cutpoint,
                              "High","Low")
tcga$LIPH_group_med <- ifelse(tcga$LIPH >
                                median(tcga$LIPH, na.rm=TRUE), "High","Low")
tcga$LIPH_group_opt <- factor(tcga$LIPH_group_opt, levels=c("Low","High"))
tcga$LIPH_group_med <- factor(tcga$LIPH_group_med, levels=c("Low","High"))

# ---- 5. Save ----
saveRDS(tcga, "output/tcga_clean.rds")
saveRDS(expr, "output/expr_tcga.rds")
write.table(cli, "output/tcga_clinical_clean.tsv", sep="\t", quote=FALSE)

message("Data prep done. TCGA samples: ", nrow(tcga),
        "; LIPH cutpoint = ", round(cut_dfs$cutpoint$cutpoint, 3))