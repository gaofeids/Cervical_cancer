# ============================================================
# 03_fig2_cox_nomogram.R
# Fig 2: Cox (OS), nomogram, calibration, DCA
# Corrections vs original:
#  - FIGO collapsed I–II vs III–IV; no simultaneous FIGO+T+N
#  - Primary model: Age + FIGO_group + LIPH  (avoids over-adjustment)
#  - Calibration & DCA built from the SAME cph object as the nomogram
#  - cox.zph reported
# NOTE: OS is used here, DFS in Fig 1 — flag this in manuscript.
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(rms); library(ggDCA)
})

tcga <- readRDS("output/tcga_clean.rds")

d <- tcga[complete.cases(tcga[, c("OS.time","OS","age",
                                  "FIGO_group","LIPH","N","T")]), ]
d$OS_years <- d$OS.time / 365.25
message("OS model: n = ", nrow(d), ", deaths = ", sum(d$OS==1),
        "; stage groups: ",
        paste(names(table(d$FIGO_group)), table(d$FIGO_group), collapse=" / "))

# ---------- Univariate Cox ----------
uni_vars <- c("age","FIGO_group","N","T","LIPH")
uniTab <- do.call(rbind, lapply(uni_vars, function(v){
  f <- as.formula(paste0("Surv(OS_years, OS) ~ `", v, "`"))
  s <- summary(coxph(f, data=d))
  data.frame(variable=v,
             HR=s$conf.int[,"exp(coef)"],
             low=s$conf.int[,"lower .95"],
             high=s$conf.int[,"upper .95"],
             p=s$coefficients[,"Pr(>|z|)"])
}))
write.table(uniTab, "output/Fig2A_univariate_Cox.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)

# ---------- Primary multivariable model ----------
m_primary <- coxph(Surv(OS_years, OS) ~ age + FIGO_group + LIPH, data=d)
s <- summary(m_primary)
multiTab <- data.frame(
  variable=rownames(s$coefficients),
  HR=s$conf.int[,"exp(coef)"],
  low=s$conf.int[,"lower .95"],
  high=s$conf.int[,"upper .95"],
  p=s$coefficients[,"Pr(>|z|)"])
write.table(multiTab, "output/Fig2A_multivariable_Cox.tsv", sep="\t",
            quote=FALSE, row.names=FALSE)
cat("\ncox.zph (proportional hazards):\n"); print(cox.zph(m_primary))

# Sensitivity models — FIGO is a composite of N/T, so do not combine
sens_N <- coxph(Surv(OS_years, OS) ~ age + N + LIPH, data=d)
sens_T <- coxph(Surv(OS_years, OS) ~ age + T + LIPH, data=d)

# Forest plot (primary)
pdf("output/Fig2A_forest.pdf", width=6, height=4)
ggforest(m_primary, data=d,
         main="Primary multivariable Cox: Age + FIGO (I-II vs III-IV) + LIPH")
dev.off()

# ---------- Nomogram ----------
dd <- datadist(d); options(datadist="dd")
f <- cph(Surv(OS_years, OS) ~ age + FIGO_group + LIPH,
         data=d, x=TRUE, y=TRUE, surv=TRUE, time.inc=1)
surv <- Survival(f)
nom <- nomogram(f,
                fun=list(function(x) surv(1,x),
                         function(x) surv(3,x),
                         function(x) surv(5,x)),
                lp=FALSE, funlabel=c("1-year OS","3-year OS","5-year OS"),
                maxscale=100, fun.at=c(0.95,0.9,0.8,0.7,0.6,0.5,0.4,0.3))
pdf("output/Fig2B_nomogram.pdf", width=7, height=6)
plot(nom, xfrac=0.5); dev.off()

# ---------- Calibration (SAME model as nomogram) ----------
m_cal <- round(nrow(d)/4)   # ~4 patients per KM group; justify in Methods
cal1 <- calibrate(f, cmethod="KM", method="boot", u=1, m=m_cal, B=1000)
cal3 <- calibrate(f, cmethod="KM", method="boot", u=3, m=m_cal, B=1000)
cal5 <- calibrate(f, cmethod="KM", method="boot", u=5, m=m_cal, B=1000)
pdf("output/Fig2C_calibration.pdf", width=12, height=4)
par(mfrow=c(1,3))
plot(cal1, lwd=2, xlim=c(0,1), ylim=c(0,1),
     xlab="Predicted 1-y OS", ylab="Observed 1-y OS"); abline(0,1,lty=3,col="blue")
plot(cal3, lwd=2, xlim=c(0,1), ylim=c(0,1),
     xlab="Predicted 3-y OS", ylab="Observed 3-y OS"); abline(0,1,lty=3,col="blue")
plot(cal5, lwd=2, xlim=c(0,1), ylim=c(0,1),
     xlab="Predicted 5-y OS", ylab="Observed 5-y OS"); abline(0,1,lty=3,col="blue")
dev.off()

# ---------- DCA (fixed) ----------
m_age  <- cph(Surv(OS_years, OS) ~ age,        data=d, x=TRUE, y=TRUE, surv=TRUE)
m_figo <- cph(Surv(OS_years, OS) ~ FIGO_group, data=d, x=TRUE, y=TRUE, surv=TRUE)
m_liph <- cph(Surv(OS_years, OS) ~ LIPH,       data=d, x=TRUE, y=TRUE, surv=TRUE)
dca_res <- dca(m_age, m_figo, m_liph, f,
               model.names=c("Age","FIGO (I-II vs III-IV)","LIPH","Nomogram"),
               times=c(1,3,5))
pdf("output/Fig2D_DCA.pdf", width=8, height=4)
print(ggplot(dca_res))
dev.off()