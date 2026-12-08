## ============================================================================
## PPMI Vascular Burden Score - vascular signature + symptom severity (R)
##
## Reads rebuilt_analytic_T2D.csv (see 01_build_analytic_sample_T2D.R).
## Exposure is TYPE 2 DIABETES ONLY (prediabetes handled at the build step).
##
## PATCHED:
##   - section 6 lm_row() argument order fixed
##   - obesity-free burden scores (VBS_noOB / RF_noOB) added throughout, so
##     models can adjust for BMI without overadjusting on a BMI-defined
##     component. PD weight loss with progression otherwise confounds any
##     burden-severity association in the PD stratum.
##   - section 8 skips outcomes with no variance in a stratum (Control H&Y)
##     and adjusts for BMI whenever the predictor does not contain obesity
##
## Sections
##   1  Sample characteristics by T2DM status                -> table1_T2D.csv
##   2  Per-factor adjusted prevalence ratios (mod. Poisson) -> table2_aPR_T2D.csv
##   3  Composite VBS models A/B/C                           -> vbs_models_T2D.csv
##   4  Count-model sensitivity (OLS / Poisson / NB)         -> count_sensitivity_T2D.csv
##   5  Cohort x T2DM on VBS + within-cohort effect sizes    -> cohort_by_T2D_VBS.csv
##   6  SEVERITY: MoCA (cognitive)                           -> severity_moca.csv
##   7  SEVERITY: Hoehn & Yahr (ordinal) + MDS-UPDRS III     -> severity_motor_*.csv
##   8  Vascular SIGNATURE vs severity, per factor, by cohort-> signature_severity.csv
##
## Packages: sandwich (robust SE), MASS (glm.nb, polr). car optional (type II).
## ============================================================================

suppressPackageStartupMessages({
  library(sandwich); library(MASS)
})
options(stringsAsFactors = FALSE)

## Same directory script 1 wrote rebuilt_analytic_T2D.csv into; every output
## below is written back into it too, so this stays a one-folder pipeline
## regardless of where Rscript is launched from.
RAW <- "/Users/alexanders.belnavis/Library/CloudStorage/Dropbox-ASU/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"

df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))
EXP <- "T2D_Group"

## Obesity-free burden scores. VBS contains obesity, obesity is BMI-defined,
## and BMI falls with PD progression - so the raw score cannot be adjusted for
## BMI without overadjustment, and cannot be left unadjusted without
## confounding. These allow clean BMI adjustment; report both versions.
df$VBS_noOB <- df$VBS    - df$OBESE     # 0-6
df$RF_noOB  <- df$RF_sub - df$OBESE     # 0-3

## education is used only in the MoCA models; drop it there if unavailable
HAS_EDUC <- any(!is.na(df$EDUC))
moca_cov <- c("AGE", "MALE", if (HAS_EDUC) "EDUC")

## ---- helpers ---------------------------------------------------------------
fml <- function(y, rhs) as.formula(paste(y, "~", paste(rhs, collapse = " + ")))

## modified Poisson (log link, HC0 robust variance; Zou 2004)
mod_poisson <- function(y, covs, data, term = EXP) {
  d <- data[complete.cases(data[, c(y, covs)]), ]
  m <- glm(fml(y, covs), data = d, family = poisson(link = "log"))
  V <- vcovHC(m, type = "HC0")
  b <- coef(m)[term]; se <- sqrt(diag(V))[term]
  z <- b / se
  list(n = nrow(d), events = sum(d[[y]]), beta = b, se = se,
       est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
       p = 2 * pnorm(-abs(z)), model = m)
}

lm_row <- function(y, covs, data, term, label) {
  d <- data[complete.cases(data[, c(y, covs)]), ]
  if (nrow(d) < 25) return(NULL)
  m <- lm(fml(y, covs), data = d)
  s <- summary(m)$coefficients
  if (!term %in% rownames(s)) return(NULL)
  ci <- confint(m)
  data.frame(model = label, outcome = y, term = term, n = nrow(d),
             beta = s[term, 1], se = s[term, 2],
             ci_low = ci[term, 1], ci_high = ci[term, 2],
             p = s[term, 4], R2 = summary(m)$r.squared)
}

hedges_g <- function(a, b) {
  na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
  d  <- (mean(b) - mean(a)) / sp
  c(d = d, g = d * (1 - 3 / (4 * (na + nb) - 9)))
}

## ---- 1. sample characteristics --------------------------------------------
cat("\n===== 1. Sample characteristics by T2DM status =====\n")
VF <- c("HTN", "HLD", "OSA", "OBESE", "STROKE", "CAD", "AFIB")
cont <- c("AGE", "BMI", "VBS", "RF_sub", "VE_sub", "MOCA_ADJ", "HY", "UPDRS3")
rows <- list()
for (v in cont) {
  a <- df[[v]][df[[EXP]] == 0]; b <- df[[v]][df[[EXP]] == 1]
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  tt <- if (length(a) > 2 && length(b) > 2) t.test(b, a)$p.value else NA
  rows[[v]] <- data.frame(variable = v, type = "continuous",
                          no_T2D = sprintf("%.2f (%.2f)", mean(a), sd(a)),
                          T2D    = sprintf("%.2f (%.2f)", mean(b), sd(b)),
                          p = tt)
}
for (v in c("MALE", VF)) {
  tb <- table(df[[EXP]], df[[v]])
  p  <- suppressWarnings(chisq.test(tb)$p.value)
  rows[[v]] <- data.frame(variable = v, type = "binary",
                          no_T2D = sprintf("%d (%.1f%%)", sum(df[[v]][df[[EXP]] == 0]), 100 * mean(df[[v]][df[[EXP]] == 0])),
                          T2D    = sprintf("%d (%.1f%%)", sum(df[[v]][df[[EXP]] == 1]), 100 * mean(df[[v]][df[[EXP]] == 1])),
                          p = p)
}
tab1 <- do.call(rbind, rows)
write.csv(tab1, file.path(RAW, "table1_T2D.csv"), row.names = FALSE)
print(tab1, row.names = FALSE, digits = 3)

## ---- 2. per-factor adjusted prevalence ratios ------------------------------
## The "vascular signature" of T2DM: which of the seven factors are enriched.
cat("\n===== 2. Per-factor aPR (modified Poisson, HC0) =====\n")
FACTORS <- list(
  list("HTN",    c(EXP, "AGE", "MALE", "BMI"), "Hypertension",             "risk-factor"),
  list("HLD",    c(EXP, "AGE", "MALE", "BMI"), "Hyperlipidemia",           "risk-factor"),
  list("OSA",    c(EXP, "AGE", "MALE", "BMI"), "Sleep apnea",              "risk-factor"),
  list("OBESE",  c(EXP, "AGE", "MALE"),        "Obesity (BMI>=30)",        "risk-factor"),
  list("STROKE", c(EXP, "AGE", "MALE", "BMI"), "Stroke/TIA",               "vascular-event"),
  list("CAD",    c(EXP, "AGE", "MALE", "BMI"), "Coronary artery disease",  "vascular-event"),
  list("AFIB",   c(EXP, "AGE", "MALE", "BMI"), "Atrial fibrillation",      "vascular-event"))

t2 <- do.call(rbind, lapply(FACTORS, function(f) {
  r <- mod_poisson(f[[1]], f[[2]], df)
  data.frame(factor = f[[3]], group = f[[4]], n = r$n, events = r$events,
             aPR = r$est, ci_low = r$lo, ci_high = r$hi, p = r$p)
}))
t2$q_BH <- p.adjust(t2$p, method = "BH")
t2$fdr_sig <- t2$q_BH < 0.05
write.csv(t2, file.path(RAW, "table2_aPR_T2D.csv"), row.names = FALSE)
print(t2, row.names = FALSE, digits = 3)

## ---- 3. composite VBS models ----------------------------------------------
cat("\n===== 3. Composite VBS regressions =====\n")
t3 <- rbind(
  lm_row("VBS",      c(EXP, "AGE", "MALE", "BMI"), df, EXP, "A total VBS (0-7)"),
  lm_row("RF_sub",   c(EXP, "AGE", "MALE"),        df, EXP, "B risk-factor sub (0-4)"),
  lm_row("VE_sub",   c(EXP, "AGE", "MALE", "BMI"), df, EXP, "C vascular-event sub (0-3)"),
  ## obesity-free companions, BMI-adjusted
  lm_row("VBS_noOB", c(EXP, "AGE", "MALE", "BMI"), df, EXP, "A2 VBS excl. obesity (0-6)"),
  lm_row("RF_noOB",  c(EXP, "AGE", "MALE", "BMI"), df, EXP, "B2 risk-factor excl. obesity (0-3)"))
write.csv(t3, file.path(RAW, "vbs_models_T2D.csv"), row.names = FALSE)
print(t3, row.names = FALSE, digits = 3)

## ---- 4. count-model sensitivity -------------------------------------------
## NOTE: dispersion below 1 means the counts are UNDERdispersed; the negative
## binomial theta then runs to the iteration limit and NB converges on the
## Poisson estimate. The warnings are expected, not a failure.
cat("\n===== 4. Count-model sensitivity =====\n")
t4 <- do.call(rbind, lapply(list(
  list("Total VBS (0-7)",      "VBS",    c(EXP, "AGE", "MALE", "BMI")),
  list("Risk-factor sub (0-4)","RF_sub", c(EXP, "AGE", "MALE")),
  list("Vascular-event (0-3)", "VE_sub", c(EXP, "AGE", "MALE", "BMI"))),
  function(s) {
    d  <- df[complete.cases(df[, c(s[[2]], s[[3]])]), ]
    o  <- lm(fml(s[[2]], s[[3]]), data = d)
    po <- glm(fml(s[[2]], s[[3]]), data = d, family = poisson(link = "log"))
    Vp <- vcovHC(po, type = "HC0")
    nb <- tryCatch(suppressWarnings(glm.nb(fml(s[[2]], s[[3]]), data = d)),
                   error = function(e) NULL)
    qp <- glm(fml(s[[2]], s[[3]]), data = d, family = quasipoisson(link = "log"))
    data.frame(model = s[[1]],
               ols_beta = coef(o)[EXP], ols_p = summary(o)$coefficients[EXP, 4],
               ols_R2 = summary(o)$r.squared,
               pois_IRR = exp(coef(po)[EXP]),
               pois_p = 2 * pnorm(-abs(coef(po)[EXP] / sqrt(diag(Vp))[EXP])),
               pearson_dispersion = sum(residuals(po, type = "pearson")^2) / po$df.residual,
               quasipois_IRR = exp(coef(qp)[EXP]),
               quasipois_p = summary(qp)$coefficients[EXP, 4],
               nb_IRR = if (is.null(nb)) NA else exp(coef(nb)[EXP]))
  }))
write.csv(t4, file.path(RAW, "count_sensitivity_T2D.csv"), row.names = FALSE)
print(t4, row.names = FALSE, digits = 3)

## ---- 5. cohort x T2DM on VBS ----------------------------------------------
cat("\n===== 5. Cohort x T2DM interaction on VBS =====\n")
d5   <- df[complete.cases(df[, c("VBS", EXP, "AGE", "MALE", "BMI")]), ]
add  <- lm(VBS ~ T2D_Group + Cohort + AGE + MALE + BMI, data = d5)
full <- lm(VBS ~ T2D_Group * Cohort + AGE + MALE + BMI, data = d5)
int  <- anova(add, full)                       # F test for the interaction
cat(sprintf("  Interaction: F(%d,%d) = %.2f, p = %.3f\n",
            int$Df[2], full$df.residual, int$F[2], int$`Pr(>F)`[2]))
if (requireNamespace("car", quietly = TRUE)) {
  cat("  Type II ANOVA (main effects, additive model):\n"); print(car::Anova(add, type = 2))
} else {
  cat("  [car not installed] main effects via drop1() on the additive model:\n")
  print(drop1(add, test = "F"))
}
eff <- do.call(rbind, lapply(levels(d5$Cohort), function(cc) {
  g <- d5[d5$Cohort == cc, ]
  a <- g$VBS[g[[EXP]] == 0]; b <- g$VBS[g[[EXP]] == 1]
  if (length(b) < 3) return(NULL)
  hg <- hedges_g(a, b)
  data.frame(cohort = cc, n_no = length(a), n_t2d = length(b),
             mean_no = mean(a), mean_t2d = mean(b),
             cohens_d = hg["d"], hedges_g = hg["g"],
             p = t.test(b, a)$p.value)
}))
eff$interaction_F <- int$F[2]
eff$interaction_p <- int$`Pr(>F)`[2]
write.csv(eff, file.path(RAW, "cohort_by_T2D_VBS.csv"), row.names = FALSE)
print(eff, row.names = FALSE, digits = 3)

## ---- 6. SEVERITY: cognition (MoCA) ----------------------------------------
## Education-adjusted MoCA. Models are stacked so the exposure effect, the
## vascular-burden effect, and the two together can be compared - if the T2DM
## coefficient attenuates once VBS enters, the burden is on the pathway.
## M3 and M3b are the SAME fitted model reported at two different terms; do
## not count them as independent models in a supplementary table.
cat("\n===== 6. MoCA severity models =====\n")
d6 <- df[!is.na(df$MOCA_ADJ), ]
moca_models <- list(
  list("M1 T2DM only",              c(EXP, moca_cov, "Cohort"),                        EXP),
  list("M2 VBS only",               c("VBS", moca_cov, "Cohort"),                      "VBS"),
  list("M3 T2DM + VBS",             c(EXP, "VBS", moca_cov, "Cohort"),                 EXP),
  list("M3b VBS | T2DM",            c(EXP, "VBS", moca_cov, "Cohort"),                 "VBS"),
  list("M4 risk-factor sub-score",  c("RF_sub", moca_cov, "Cohort"),                   "RF_sub"),
  list("M5 vascular-event sub",     c("VE_sub", moca_cov, "Cohort"),                   "VE_sub"),
  ## obesity-free companions, BMI-adjusted
  list("M6 VBS excl. obesity",      c("VBS_noOB", moca_cov, "BMI", "Cohort"),          "VBS_noOB"),
  list("M7 risk-factor excl. obes", c("RF_noOB",  moca_cov, "BMI", "Cohort"),          "RF_noOB"))
t6 <- do.call(rbind, lapply(moca_models, function(m)
  lm_row("MOCA_ADJ", m[[2]], d6, m[[3]], m[[1]])))     # PATCHED argument order

## cohort-specific effects: is the signature different in prodromal vs PD?
## The INTERACTION is the test of that claim; stratified estimates that differ
## in significance do not by themselves establish a difference between cohorts.
t6_int <- do.call(rbind, lapply(list(c(EXP, "T2DM"), c("VBS", "VBS"),
                                     c("RF_sub", "risk-factor sub")),
                                function(v) {
                                  a <- lm(fml("MOCA_ADJ", c(v[1], "Cohort", moca_cov)), data = d6)
                                  b <- lm(fml("MOCA_ADJ", c(paste0(v[1], "*Cohort"), moca_cov)), data = d6)
                                  x <- anova(a, b)
                                  data.frame(model = paste0(v[2], " x Cohort interaction on MoCA"),
                                             outcome = "MOCA_ADJ", term = "interaction", n = nrow(d6),
                                             beta = NA, se = NA, ci_low = NA, ci_high = NA,
                                             p = x$`Pr(>F)`[2], R2 = summary(b)$r.squared)
                                }))

t6_strat <- do.call(rbind, lapply(levels(d6$Cohort), function(cc) {
  g <- d6[d6$Cohort == cc, ]
  if (sum(g[[EXP]]) < 5) return(NULL)
  rbind(lm_row("MOCA_ADJ", c(EXP, moca_cov),               g, EXP,        paste0("stratified T2DM: ", cc)),
        lm_row("MOCA_ADJ", c("VBS", moca_cov),             g, "VBS",      paste0("stratified VBS: ", cc)),
        lm_row("MOCA_ADJ", c("VBS_noOB", moca_cov, "BMI"), g, "VBS_noOB", paste0("stratified VBS excl. obesity: ", cc)))
}))
t6 <- rbind(t6, t6_int, t6_strat)
write.csv(t6, file.path(RAW, "severity_moca.csv"), row.names = FALSE)
print(t6, row.names = FALSE, digits = 3)

## ---- 7. SEVERITY: motor (Hoehn & Yahr, MDS-UPDRS III) ---------------------
## H&Y is an ordinal stage with almost no variance outside the PD cohort, so
## it is modeled with proportional-odds ordinal logistic regression within the
## PD subset (and within prodromal only if >=2 stages are observed).
## MDS-UPDRS III is carried alongside as the continuous, better-powered motor
## outcome - H&Y alone will be underpowered for a 4-5 level ordinal outcome.
cat("\n===== 7. Motor severity (H&Y ordinal; MDS-UPDRS III linear) =====\n")
polr_row <- function(y, covs, data, term, label) {
  d <- data[complete.cases(data[, c(y, covs)]), ]
  d[[y]] <- factor(round(d[[y]] * 2) / 2, ordered = TRUE)   # keep half-stages
  if (nlevels(d[[y]]) < 2 || min(table(d[[y]])[table(d[[y]]) > 0]) < 3) return(NULL)
  m <- tryCatch(polr(fml(y, covs), data = d, Hess = TRUE), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  s <- summary(m)$coefficients
  if (!term %in% rownames(s)) return(NULL)
  b <- s[term, 1]; se <- s[term, 2]
  data.frame(model = label, outcome = y, term = term, n = nrow(d),
             OR = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
             p = 2 * pnorm(-abs(b / se)))
}
motor_out <- list()
for (cc in c("PD", "Prodromal")) {
  g <- df[df$Cohort == cc, ]
  ## print the H&Y distribution so sparse cells are visible before reading ORs
  cat("  H&Y distribution,", cc, ":\n"); print(table(g$HY, g[[EXP]], dnn = c("H&Y", "T2DM")))
  motor_out[[paste0("hy_t2d_",  cc)]] <- polr_row("HY", c(EXP, "AGE", "MALE"), g, EXP,
                                                  paste0("H&Y ~ T2DM (", cc, ")"))
  motor_out[[paste0("hy_vbs_",  cc)]] <- polr_row("HY", c("VBS", "AGE", "MALE"), g, "VBS",
                                                  paste0("H&Y ~ VBS (", cc, ")"))
  motor_out[[paste0("hy_vbsn_", cc)]] <- polr_row("HY", c("VBS_noOB", "AGE", "MALE", "BMI"), g, "VBS_noOB",
                                                  paste0("H&Y ~ VBS excl. obesity (", cc, ")"))
}
t7_hy <- do.call(rbind, motor_out)
if (!is.null(t7_hy)) print(t7_hy, row.names = FALSE, digits = 3)

t7_u3 <- do.call(rbind, lapply(c("PD", "Prodromal"), function(cc) {
  g <- df[df$Cohort == cc & !is.na(df$UPDRS3), ]
  if (nrow(g) < 30 || sum(g[[EXP]]) < 5) return(NULL)
  rbind(lm_row("UPDRS3", c(EXP, "AGE", "MALE", "BMI"),            g, EXP,        paste0("UPDRS-III ~ T2DM (", cc, ")")),
        lm_row("UPDRS3", c("VBS", "AGE", "MALE"),                 g, "VBS",      paste0("UPDRS-III ~ VBS (", cc, ")")),
        lm_row("UPDRS3", c("VBS_noOB", "AGE", "MALE", "BMI"),     g, "VBS_noOB", paste0("UPDRS-III ~ VBS excl. obesity (", cc, ")")),
        lm_row("UPDRS3", c(EXP, "VBS", "AGE", "MALE"),            g, EXP,        paste0("UPDRS-III ~ T2DM+VBS (", cc, ")")))
}))
if (!is.null(t7_u3)) print(t7_u3, row.names = FALSE, digits = 3)

write.csv(t7_hy, file.path(RAW, "severity_motor_HY.csv"), row.names = FALSE)
write.csv(t7_u3, file.path(RAW, "severity_motor_UPDRS3.csv"), row.names = FALSE)

## ---- 8. vascular signature vs severity, factor by factor ------------------
## For each vascular component (and the sub-scores), its association with each
## severity outcome, stratified by cohort. BH-FDR is applied WITHIN each
## outcome x cohort family. This is the analysis that supports a claim about a
## "specific vascular signature" rather than an overall burden effect.
## PATCHED: skip outcomes with no variance in a stratum; adjust for BMI unless
## the predictor is obesity or contains it.
cat("\n===== 8. Per-component signature vs severity =====\n")
COMPONENTS <- c(VF, "RF_sub", "VE_sub", "VBS", "RF_noOB", "VBS_noOB")
sig <- list()
for (cc in c("Control", "Prodromal", "PD")) {
  g0 <- df[df$Cohort == cc, ]
  for (out in c("MOCA_ADJ", "UPDRS3", "HY")) {
    g <- g0[!is.na(g0[[out]]), ]
    if (nrow(g) < 40 || length(unique(g[[out]])) < 3) next   # kills Control H&Y
    res <- do.call(rbind, lapply(COMPONENTS, function(f) {
      if (length(unique(g[[f]])) < 2) return(NULL)
      covs <- c(f, "AGE", "MALE",
                if (out == "MOCA_ADJ" && HAS_EDUC) "EDUC",
                if (!f %in% c("OBESE", "RF_sub", "VBS")) "BMI")  # no overadjustment
      r <- lm_row(out, covs, g, f, paste0(cc, ": ", out, " ~ ", f))
      if (is.null(r)) return(NULL)
      r$component <- f; r$cohort <- cc; r
    }))
    if (is.null(res)) next
    res$q_BH <- p.adjust(res$p, method = "BH")
    sig[[paste(cc, out)]] <- res
  }
}
t8 <- do.call(rbind, sig)
write.csv(t8, file.path(RAW, "signature_severity.csv"), row.names = FALSE)
print(t8[, c("cohort", "outcome", "component", "n", "beta", "p", "q_BH")],
      row.names = FALSE, digits = 3)

cat("\nCompare each VBS row against its VBS_noOB counterpart in the PD stratum.\n",
    "If an inverse association survives the obesity-free, BMI-adjusted version,\n",
    "it is not the PD weight-loss confound and needs a Discussion paragraph.\n")

cat("\nWrote: table1_T2D.csv, table2_aPR_T2D.csv, vbs_models_T2D.csv,",
    "count_sensitivity_T2D.csv, cohort_by_T2D_VBS.csv, severity_moca.csv,",
    "severity_motor_HY.csv, severity_motor_UPDRS3.csv, signature_severity.csv\n")