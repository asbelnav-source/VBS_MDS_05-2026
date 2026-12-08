## ============================================================================
## PPMI VBS - Vascular burden vs dopaminergic integrity (DaTscan SBR)
##
## REPLACES 06_VBS_NigralDTI_RF.R. Two changes, the second substantive:
##
##   1. Imaging measure: nigral diffusion (FA/MD/RD, n ~ 118) is replaced by
##      DaTscan striatal binding ratios, acquired at screening for nearly the
##      whole PD / Prodromal / Control enrollment.
##
##   2. The HC-vs-PD RANDOM FOREST IS DROPPED, not ported. DaTscan defines
##      cohort membership in PPMI - PD enrollment requires dopaminergic
##      deficit, Control enrollment requires its absence, and SWEDD
##      participants are excluded precisely because their scan contradicted
##      their clinical diagnosis. Classifying HC vs PD from SBR recovers the
##      enrollment criterion, not a finding.
##
##      SBR is instead a CONTINUOUS OUTCOME regressed on vascular burden
##      within cohort, adjusted for age, sex and BMI - parallel to the
##      MoCA / UPDRS-III models in script 02.
##
## EXPECTED RESULT: null. The manuscript hypothesis already predicts no
## association. The value is a WELL-POWERED null instead of an underpowered
## chance-level classifier.
##
## SCHEMA (confirmed against Xing_Core_Lab_-_Quant_SBR_03Sep2026.csv,
## 10,309 rows x 42 cols, longitudinal, one row per PATNO x EVENT_ID):
##   All binding ratios are referenced to cerebral white matter (_REF_CWM).
##   Bilateral:   STRIATUM_REF_CWM, CAUDATE_REF_CWM, PUTAMEN_REF_CWM
##   By side:     *_L_REF_CWM, *_R_REF_CWM
##   Sub-regions: PRE/POS CAUDATE, PRE/POSCOMMISSURAL PUTAMEN,
##                PRE/POS DORSAL/VENTRAL PUTAMEN
##   NOTE: this is NOT the DaTscan visual-read file (DATSCAN_VISINTRP), which
##   has no binding ratios and cannot answer a continuous question.
##
## Inputs (from RAW):
##   - rebuilt_analytic_T2D.csv
##   - Xing_Core_Lab_-_Quant_SBR_*.csv
## Outputs:
##   - datscan_vbs_models.csv     (primary + secondary regressions, BH-corrected)
##   - datscan_descriptives.csv   (SBR by cohort x T2DM, for the supplement)
## ============================================================================

suppressPackageStartupMessages({ library(stats) })
set.seed(42)

RAW <- if (.Platform$OS.type == "windows") {
  "C:/Users/RemoteTele-216/ASU Dropbox/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"
} else {
  file.path(path.expand("~"),
            "ASU Dropbox/Alexander Belnavis/Belnavis Dissertation Program",
            "JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI")
}
stopifnot(dir.exists(RAW))

MIN_N <- 40   # refuse to fit within a stratum below this n

num <- function(x) suppressWarnings(as.numeric(x))
find_ppmi <- function(pattern, required = TRUE) {
  f <- list.files(RAW, pattern = pattern, ignore.case = TRUE, full.names = TRUE, recursive = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) { if (required) stop("No CSV matching: ", pattern); return(NULL) }
  f[order(file.info(f)$mtime, decreasing = TRUE)][1]
}

## ---- 1. analytic sample ----------------------------------------------------
df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$PATNO  <- as.character(df$PATNO)
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))

## ---- 2. read the quantitative SBR export ----------------------------------
## Pattern is deliberately narrow: a bare "DaTscan" match pulls in the
## visual-read file, which has DATSCAN_VISINTRP and no binding ratios.
dat_path <- find_ppmi("Xing.*Core.*Lab.*Quant.*SBR|Quant.*SBR", required = FALSE)
if (is.null(dat_path))
  stop("No quantitative SBR export found under RAW.\n",
       "  Download Xing_Core_Lab_-_Quant_SBR from LONI (Study Data > Imaging).\n",
       "  The DaTscan visual-read file will not work.")
message("Reading SBR export: ", basename(dat_path))
dat <- read.csv(dat_path, check.names = TRUE)
dat$PATNO <- as.character(dat$PATNO)

SBR <- c(putamen_L  = "PUTAMEN_L_REF_CWM",
         putamen_R  = "PUTAMEN_R_REF_CWM",
         caudate_L  = "CAUDATE_L_REF_CWM",
         caudate_R  = "CAUDATE_R_REF_CWM",
         striatum_L = "STRIATUM_L_REF_CWM",
         striatum_R = "STRIATUM_R_REF_CWM",
         posput_L   = "POSCOMMISSURAL_PUTAMEN_L_REF_CWM",
         posput_R   = "POSCOMMISSURAL_PUTAMEN_R_REF_CWM")
missing <- SBR[!SBR %in% names(dat)]
if (length(missing)) {
  cat("\n  Available columns:\n"); print(names(dat))
  stop("Expected SBR columns absent: ", paste(missing, collapse = ", "))
}
for (cc in SBR) dat[[cc]] <- num(dat[[cc]])

## keep only scans the core lab actually quantified
if ("DATSCAN_ANALYZED" %in% names(dat)) {
  keep <- is.na(dat$DATSCAN_ANALYZED) | dat$DATSCAN_ANALYZED %in% c(1, "1", "Yes", "Y")
  cat("== Excluded, not analyzed by core lab: ", sum(!keep), " scan-visits\n", sep = "")
  dat <- dat[keep, ]
}

## ---- 3. baseline visit = earliest dated scan per participant --------------
dat$.dt <- as.Date(paste0("01/", dat$DATSCAN_DATE), format = "%d/%m/%Y")
if (all(is.na(dat$.dt))) dat$.dt <- as.Date(dat$DATSCAN_DATE, format = "%m/%d/%Y")
dat <- dat[!is.na(dat[[SBR[["putamen_L"]]]]) & !is.na(dat[[SBR[["putamen_R"]]]]), ]
dat <- dat[order(dat$PATNO, dat$.dt), ]
dat <- dat[!duplicated(dat$PATNO), ]

cat("\n== Baseline scan selection ==\n")
cat("  participants with a quantified scan: ", nrow(dat), "\n")
if ("EVENT_ID" %in% names(dat)) {
  cat("  EVENT_ID of the selected baseline scan:\n")
  print(table(dat$EVENT_ID))
}

## ---- 4. derive SBR measures -----------------------------------------------
## Primary   : mean putamen (earliest and largest denervation signal)
## Secondary : mean caudate; lowest putamen (asymmetric early disease);
##             mean posterior putamen; whole striatum
dat$sbr_putamen_mean  <- rowMeans(dat[, c(SBR[["putamen_L"]],  SBR[["putamen_R"]])])
dat$sbr_caudate_mean  <- rowMeans(dat[, c(SBR[["caudate_L"]],  SBR[["caudate_R"]])])
dat$sbr_striatum_mean <- rowMeans(dat[, c(SBR[["striatum_L"]], SBR[["striatum_R"]])])
dat$sbr_posput_mean   <- rowMeans(dat[, c(SBR[["posput_L"]],   SBR[["posput_R"]])])
dat$sbr_putamen_min   <- pmin(dat[[SBR[["putamen_L"]]]], dat[[SBR[["putamen_R"]]]])

## cross-check against the bilateral column the core lab already provides
if ("PUTAMEN_REF_CWM" %in% names(dat)) {
  d <- max(abs(dat$sbr_putamen_mean - num(dat$PUTAMEN_REF_CWM)), na.rm = TRUE)
  cat("  max |derived mean putamen - PUTAMEN_REF_CWM| = ", signif(d, 3), "\n", sep = "")
  if (!is.na(d) && d > 0.05)
    warning("Derived putamen mean diverges from the provided bilateral column.")
}

sbr_cols <- c("sbr_putamen_mean","sbr_caudate_mean","sbr_striatum_mean",
              "sbr_posput_mean","sbr_putamen_min")
df <- merge(df, dat[, c("PATNO", sbr_cols)], by = "PATNO", all.x = TRUE)

## ---- 5. merge accounting --------------------------------------------------
cat("\n== Merge accounting ==\n")
cat("  Analytic sample (T2D-defined): ", nrow(df), "\n")
cat("  ...with usable putamen SBR:    ", sum(!is.na(df$sbr_putamen_mean)), "\n")
print(table(df$Cohort, !is.na(df$sbr_putamen_mean), dnn = c("Cohort", "has_SBR")))
cat("\n  Mean putamen SBR by cohort:\n")
print(round(tapply(df$sbr_putamen_mean, df$Cohort, mean, na.rm = TRUE), 3))

## Sanity check: PD must sit well below Control, or the merge is wrong.
mu <- tapply(df$sbr_putamen_mean, df$Cohort, mean, na.rm = TRUE)
if (!is.na(mu["PD"]) && !is.na(mu["Control"]) && mu["PD"] >= mu["Control"])
  warning("PD putamen SBR is not lower than Control. Check the merge.")

## ---- 6. descriptives for the supplement -----------------------------------
desc <- do.call(rbind, lapply(levels(df$Cohort), function(ch) {
  do.call(rbind, lapply(c(0, 1), function(g) {
    ss <- df[df$Cohort == ch & df$T2D_Group == g & !is.na(df$sbr_putamen_mean), ]
    data.frame(cohort = ch, T2DM = g, n = nrow(ss),
               putamen_mean = round(mean(ss$sbr_putamen_mean), 3),
               putamen_sd   = round(sd(ss$sbr_putamen_mean), 3),
               caudate_mean = round(mean(ss$sbr_caudate_mean, na.rm = TRUE), 3),
               caudate_sd   = round(sd(ss$sbr_caudate_mean, na.rm = TRUE), 3))
  }))
}))
cat("\n== SBR descriptives by cohort x T2DM ==\n"); print(desc, row.names = FALSE)
write.csv(desc, file.path(RAW, "datscan_descriptives.csv"), row.names = FALSE)

## ---- 7. regression engine (same shape as script 02) -----------------------
fit1 <- function(data, outcome, term, label, covars = c("AGE", "MALE", "BMI")) {
  if (!term %in% names(data)) return(NULL)
  f <- as.formula(paste(outcome, "~", paste(c(term, covars), collapse = " + ")))
  d <- data[stats::complete.cases(data[, all.vars(f)]), ]
  if (nrow(d) < MIN_N) return(NULL)
  m <- lm(f, data = d); ci <- confint(m)[term, ]
  data.frame(model = label, outcome = outcome, term = term, n = nrow(d),
             beta = unname(coef(m)[term]),
             se = unname(summary(m)$coefficients[term, "Std. Error"]),
             ci_low = ci[1], ci_high = ci[2],
             p = unname(summary(m)$coefficients[term, "Pr(>|t|)"]),
             R2 = summary(m)$r.squared)
}

burden_terms <- c("VBS", "RF_sub", "VE_sub", "VBS_noOB", "RF_noOB", "T2D_Group")
res <- list()

## Primary family: mean putamen, overall then stratified
for (tm in burden_terms)
  res[[length(res)+1]] <- fit1(df, "sbr_putamen_mean", tm, paste0("All: putamen ~ ", tm))
for (ch in levels(df$Cohort)) for (tm in burden_terms)
  res[[length(res)+1]] <- fit1(df[df$Cohort == ch, ], "sbr_putamen_mean", tm,
                               paste0(ch, ": putamen ~ ", tm))

## Secondary family
for (oc in c("sbr_caudate_mean","sbr_posput_mean","sbr_putamen_min","sbr_striatum_mean"))
  for (tm in c("VBS", "RF_sub", "VBS_noOB"))
    for (ch in levels(df$Cohort))
      res[[length(res)+1]] <- fit1(df[df$Cohort == ch, ], oc, tm,
                                   paste0(ch, ": ", oc, " ~ ", tm))

out <- do.call(rbind, res)

## ---- 8. BH correction within outcome family -------------------------------
out$family <- ifelse(out$outcome == "sbr_putamen_mean", "primary_putamen", "secondary")
out$q_BH <- ave(out$p, out$family, FUN = function(p) p.adjust(p, method = "BH"))
out[, c("beta","se","ci_low","ci_high","R2")] <- round(out[, c("beta","se","ci_low","ci_high","R2")], 4)
out$p <- signif(out$p, 3); out$q_BH <- signif(out$q_BH, 3)

cat("\n== Primary: mean putamen SBR ~ burden (adj. age, sex, BMI) ==\n")
print(out[out$family == "primary_putamen",
          c("model","n","beta","ci_low","ci_high","p","q_BH")], row.names = FALSE)
cat("\n== Secondary ==\n")
print(out[out$family == "secondary",
          c("model","n","beta","ci_low","ci_high","p","q_BH")], row.names = FALSE)
write.csv(out, file.path(RAW, "datscan_vbs_models.csv"), row.names = FALSE)

## ---- 9. cohort x burden interaction on SBR --------------------------------
di <- df[stats::complete.cases(df[, c("sbr_putamen_mean","VBS","AGE","MALE","BMI","Cohort")]), ]
cat("\n== VBS x Cohort interaction on putamen SBR (n = ", nrow(di), ") ==\n", sep = "")
print(anova(lm(sbr_putamen_mean ~ VBS + Cohort + AGE + MALE + BMI, data = di),
            lm(sbr_putamen_mean ~ VBS * Cohort + AGE + MALE + BMI, data = di)))

cat("\n----------------------------------------------------------\n")
cat("A null here is the PREDICTED result and is now well powered, unlike the\n",
    "n~118 DTI random forest it replaces. Report as evidence that standing\n",
    "vascular burden is not reflected in nigrostriatal dopaminergic integrity,\n",
    "supporting the framing of VBS as risk-factor exposure rather than tissue\n",
    "pathology. Do NOT reintroduce an HC-vs-PD classifier on SBR.\n")