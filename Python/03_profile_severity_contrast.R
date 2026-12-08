## ============================================================================
## PPMI VBS - does the vascular profile -> severity relationship DIFFER
##            between prodromal PD and clinically diagnosed PD?
##
## Reads rebuilt_analytic_T2D.csv. Run after 01_build_analytic_sample_T2D.R.
##
## WHY THIS SCRIPT EXISTS
## Comparing ABSOLUTE severity between prodromal and PD is circular: the
## cohorts are defined by symptom level. The non-circular question is whether
## the SLOPE linking vascular profile to severity differs by stage. That is a
## profile x Cohort interaction, and it is what sections 9A and 9C test.
##
## Sections
##   9A  Component x Cohort interactions on each severity outcome
##       + simple slopes within each cohort + minimum detectable interaction
##                                              -> interaction_profile_severity.csv
##   9B  Profile COMPOSITION among diabetic participants, by cohort
##                                              -> profile_composition_T2D.csv
##   9C  Profile group x severity level, within cohort, among diabetics
##                                              -> profile_by_severity_T2D.csv
##   9D  (optional) Latent class "signatures" from the 7 binary factors
##                                              -> lca_signatures.csv
## ============================================================================

suppressPackageStartupMessages({ library(sandwich); library(MASS) })

## Same directory scripts 1-2 read/write. Kept as a one-folder pipeline.
RAW <- "/Users/alexanders.belnavis/Library/CloudStorage/Dropbox-ASU/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"

df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))
HAS_EDUC <- any(!is.na(df$EDUC))

## Obesity-free burden scores. VBS contains obesity, obesity is BMI-defined,
## and BMI falls with PD progression - so the raw score cannot be adjusted for
## BMI without overadjustment, and cannot be left unadjusted without confounding.
## These let you adjust for BMI cleanly. Run every model both ways.
df$VBS_noOB <- df$VBS    - df$OBESE     # 0-6
df$RF_noOB  <- df$RF_sub - df$OBESE     # 0-3

## The stage contrast uses Prodromal vs PD only (controls have no motor variance
## and are not part of the hypothesis).
ds <- droplevels(df[df$Cohort %in% c("Prodromal", "PD"), ])
ds$Cohort <- factor(ds$Cohort, levels = c("Prodromal", "PD"))

fml <- function(y, rhs) as.formula(paste(y, "~", paste(rhs, collapse = " + ")))

## ---- 9A. does the profile -> severity slope differ by stage? --------------
## For each component: fit  outcome ~ component * Cohort + covariates.
## Report (a) the interaction coefficient = the DIFFERENCE in slope between
## PD and prodromal, (b) the simple slope within each cohort, and (c) the
## minimum interaction detectable at 80% power given the observed SE.
cat("\n===== 9A. Component x Cohort interactions on severity =====\n")

COMPONENTS <- c("T2D_Group", "HTN", "HLD", "OSA", "OBESE",
                "RF_sub", "VE_sub", "VBS", "RF_noOB", "VBS_noOB")
OUTCOMES   <- c("MOCA_ADJ", "UPDRS3", "HY")

simple_slope <- function(y, comp, data, ref, covs) {
  d <- data
  d$C2 <- relevel(d$Cohort, ref = ref)
  m <- lm(fml(y, c(paste0(comp, "*C2"), covs)), data = d)
  s <- summary(m)$coefficients
  c(beta = s[comp, 1], se = s[comp, 2], p = s[comp, 4])
}

res9a <- list()
for (out in OUTCOMES) {
  for (comp in COMPONENTS) {
    d <- ds[!is.na(ds[[out]]) & !is.na(ds[[comp]]), ]
    ## severity outcome must actually vary in BOTH cohorts
    ok <- tapply(d[[out]], d$Cohort, function(v) length(unique(v)) >= 3)
    if (any(!ok) || length(unique(d[[comp]])) < 2) next
    ## BMI is a covariate only for the obesity-free scores and non-BMI factors
    covs <- c("AGE", "MALE",
              if (out == "MOCA_ADJ" && HAS_EDUC) "EDUC",
              if (!comp %in% c("OBESE", "RF_sub", "VBS")) "BMI")
    m  <- lm(fml(out, c(paste0(comp, "*Cohort"), covs)), data = d)
    s  <- summary(m)$coefficients
    ix <- grep(paste0("^", comp, ":Cohort"), rownames(s))
    if (!length(ix)) next
    b  <- s[ix, 1]; se <- s[ix, 2]; p <- s[ix, 4]
    pr <- simple_slope(out, comp, d, "Prodromal", covs)
    pd <- simple_slope(out, comp, d, "PD",        covs)
    res9a[[paste(out, comp)]] <- data.frame(
      outcome = out, component = comp, n = nrow(d),
      slope_prodromal = pr["beta"], p_prodromal = pr["p"],
      slope_PD = pd["beta"], p_PD = pd["p"],
      diff_PD_minus_prod = b, se_diff = se,
      ci_low = b - 1.96 * se, ci_high = b + 1.96 * se, p_interaction = p,
      ## smallest slope difference this test could detect at 80% power
      min_detectable_diff = 2.80 * se)
  }
}
t9a <- do.call(rbind, res9a)
## FDR within each outcome family, across components
t9a$q_interaction <- ave(t9a$p_interaction, t9a$outcome,
                         FUN = function(p) p.adjust(p, method = "BH"))
write.csv(t9a, file.path(RAW, "interaction_profile_severity.csv"), row.names = FALSE)
print(t9a[, c("outcome", "component", "n", "slope_prodromal", "slope_PD",
              "diff_PD_minus_prod", "p_interaction", "q_interaction",
              "min_detectable_diff")], row.names = FALSE, digits = 3)

## ---- 9B. profile composition among diabetic participants ------------------
## Is the SET of factors carried by diabetic participants different in
## prodromal vs PD? (This is the "signature" question at the exposure level,
## independent of severity.)
cat("\n===== 9B. Vascular profile composition among T2DM, by stage =====\n")
dt <- ds[ds$T2D_Group == 1, ]
cat("  n with T2DM:  prodromal =", sum(dt$Cohort == "Prodromal"),
    " PD =", sum(dt$Cohort == "PD"), "\n")

FACTORS <- c("HTN", "HLD", "OSA", "OBESE", "STROKE", "CAD", "AFIB")
t9b <- do.call(rbind, lapply(FACTORS, function(f) {
  tb <- table(dt$Cohort, dt[[f]])
  p  <- tryCatch(fisher.test(tb)$p.value, error = function(e) NA)
  data.frame(factor = f,
             prodromal_n = sum(dt[[f]][dt$Cohort == "Prodromal"]),
             prodromal_pct = 100 * mean(dt[[f]][dt$Cohort == "Prodromal"]),
             PD_n = sum(dt[[f]][dt$Cohort == "PD"]),
             PD_pct = 100 * mean(dt[[f]][dt$Cohort == "PD"]),
             p_fisher = p)
}))
t9b$q_BH <- p.adjust(t9b$p_fisher, method = "BH")
## and the summed profile
t9b_sum <- data.frame(
  score = c("RF_sub", "VE_sub", "VBS"),
  prodromal_mean = sapply(c("RF_sub","VE_sub","VBS"), function(s) mean(dt[[s]][dt$Cohort=="Prodromal"])),
  PD_mean        = sapply(c("RF_sub","VE_sub","VBS"), function(s) mean(dt[[s]][dt$Cohort=="PD"])),
  p_t            = sapply(c("RF_sub","VE_sub","VBS"), function(s)
    t.test(dt[[s]][dt$Cohort=="PD"], dt[[s]][dt$Cohort=="Prodromal"])$p.value))
write.csv(t9b, file.path(RAW, "profile_composition_T2D.csv"), row.names = FALSE)
print(t9b, row.names = FALSE, digits = 3)
print(t9b_sum, row.names = FALSE, digits = 3)

## ---- 9C. profile group x severity level, within stage ---------------------
## Dichotomies (state these in Methods as pre-specified):
##   profile:  high cardiometabolic load = RF_sub >= 2 of 4
##   MoCA:     impaired = MoCA_ADJ < 26 (conventional MCI screen cut)
##   UPDRS-III / H&Y: above the WITHIN-COHORT median (cohort-relative, because
##                    absolute motor level is fixed by cohort definition)
cat("\n===== 9C. Profile group x severity level among T2DM =====\n")
dt$profile_high <- as.integer(dt$RF_sub >= 2)
dt$moca_imp <- as.integer(dt$MOCA_ADJ < 26)
dt$u3_high  <- ave(dt$UPDRS3, dt$Cohort, FUN = function(v)
  as.integer(v > median(v, na.rm = TRUE)))
dt$hy_high  <- ave(dt$HY, dt$Cohort, FUN = function(v)
  as.integer(v > median(v, na.rm = TRUE)))

t9c <- list()
for (sev in c("moca_imp", "u3_high", "hy_high")) {
  for (cc in c("Prodromal", "PD")) {
    g <- dt[dt$Cohort == cc & !is.na(dt[[sev]]), ]
    tb <- table(profile = g$profile_high, severe = g[[sev]])
    if (any(dim(tb) < 2)) next
    ft <- fisher.test(tb)
    t9c[[paste(sev, cc)]] <- data.frame(
      severity = sev, cohort = cc, n = nrow(g),
      n_lowprof_severe = tb["0","1"], n_lowprof_total = sum(tb["0",]),
      n_highprof_severe = tb["1","1"], n_highprof_total = sum(tb["1",]),
      OR = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2],
      p_fisher = ft$p.value)
  }
  ## formal test that the profile-severity OR DIFFERS between stages
  g <- dt[!is.na(dt[[sev]]), ]
  if (length(unique(g$Cohort)) == 2) {
    m <- tryCatch(glm(g[[sev]] ~ profile_high * Cohort + AGE + MALE,
                      data = g, family = binomial), error = function(e) NULL)
    if (!is.null(m)) {
      s <- summary(m)$coefficients
      ix <- grep("profile_high:Cohort", rownames(s))
      if (length(ix)) t9c[[paste(sev, "interaction")]] <- data.frame(
        severity = sev, cohort = "PD vs Prodromal (interaction)", n = nrow(g),
        n_lowprof_severe = NA, n_lowprof_total = NA,
        n_highprof_severe = NA, n_highprof_total = NA,
        OR = exp(s[ix,1]), ci_low = exp(s[ix,1]-1.96*s[ix,2]),
        ci_high = exp(s[ix,1]+1.96*s[ix,2]), p_fisher = s[ix,4])
    }
  }
}
t9c <- do.call(rbind, t9c)
write.csv(t9c, file.path(RAW, "profile_by_severity_T2D.csv"), row.names = FALSE)
print(t9c, row.names = FALSE, digits = 3)
cat("\n  NOTE: read the raw cell counts before the odds ratios. Any cell under\n",
    "  ~5 makes the OR and its interval uninterpretable.\n")

## ---- 9D. (optional) data-driven signatures via latent class analysis ------
## Instead of pre-defining "high profile", let the 7 binary factors sort
## participants into latent classes, then ask whether class membership relates
## to severity DIFFERENTLY by stage. Fit on the full sample for stability.
if (requireNamespace("poLCA", quietly = TRUE)) {
  cat("\n===== 9D. Latent class signatures (exploratory) =====\n")
  lc <- df[, FACTORS] + 1                       # poLCA needs 1/2 coding
  f  <- as.formula(paste0("cbind(", paste(FACTORS, collapse = ","), ") ~ 1"))
  fits <- lapply(2:4, function(k)
    poLCA::poLCA(f, data = lc, nclass = k, nrep = 10, verbose = FALSE))
  bic <- sapply(fits, function(m) m$bic)
  best <- fits[[which.min(bic)]]
  cat("  BIC by class count (2,3,4):", round(bic, 1),
      " -> selected k =", which.min(bic) + 1, "\n")
  df$LCA <- factor(best$predclass)
  sig_probs <- sapply(best$probs, function(m) m[, 2])
  rownames(sig_probs) <- paste0("Class ", seq_len(nrow(sig_probs)))
  cat("  P(factor present | class) -- the latent-class vascular signatures:\n")
  print(round(sig_probs, 2))
  dsl <- droplevels(df[df$Cohort %in% c("Prodromal", "PD"), ])
  dsl$Cohort <- factor(dsl$Cohort, levels = c("Prodromal", "PD"))
  t9d <- do.call(rbind, lapply(OUTCOMES, function(out) {
    d <- dsl[!is.na(dsl[[out]]), ]
    ok <- tapply(d[[out]], d$Cohort, function(v) length(unique(v)) >= 3)
    if (any(!ok)) return(NULL)
    covs <- c("AGE", "MALE", "BMI", if (out == "MOCA_ADJ" && HAS_EDUC) "EDUC")
    a <- lm(fml(out, c("LCA", "Cohort", covs)), data = d)
    b <- lm(fml(out, c("LCA*Cohort", covs)), data = d)
    x <- anova(a, b)
    data.frame(outcome = out, n = nrow(d), F = x$F[2], df = x$Df[2],
               p_class_by_cohort = x$`Pr(>F)`[2])
  }))
  write.csv(t9d, file.path(RAW, "lca_signatures.csv"), row.names = FALSE)
  print(t9d, row.names = FALSE, digits = 3)
} else {
  cat("\n  [9D skipped] install.packages('poLCA') to run latent-class signatures\n")
}

cat("\nWrote: interaction_profile_severity.csv, profile_composition_T2D.csv,",
    "profile_by_severity_T2D.csv", if (requireNamespace("poLCA", quietly = TRUE))
      ", lca_signatures.csv" else "", "\n")