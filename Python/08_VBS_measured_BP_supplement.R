## ============================================================================
## PPMI Vascular Burden Score - measured blood pressure supplement (R)
##
## Reads rebuilt_analytic_T2D.csv (see 01_build_analytic_sample_T2D.R) and the
## PPMI Vital Signs export (the same file script 01 uses for BMI). Optionally
## reads the Concomitant Medication Log to flag antihypertensive use.
##
## WHY: the VBS codes hypertension as present/absent from the Medical
## Conditions Log. Baseline vital signs are an inclusion criterion, so measured
## BP exists for the analytic sample. This script uses it to
##   (1) describe measured BP by T2DM and cohort
##   (2) check coded HTN against measured BP (construct validity)
##   (3) test DETECTION BIAS (Reviewer 2 #17): is T2DM associated with coded
##       HTN only because diabetic participants are assessed more often?
##   (4) model measured SBP / DBP / pulse pressure by T2DM (severity, not just
##       presence)
##   (5) test whether measured BP carries the cognitive / motor signal, alone
##       and alongside VBS
##   (6) rebuild VBS with HTN defined as coded OR measured OR treated, and rerun
##       the headline models on identical rows
##
## Sections / outputs (all written to RAW; each is one eTable)
##   1  BP extraction + descriptives by T2DM x cohort      -> bp_descriptives.csv
##   2  Coded HTN vs measured BP agreement                  -> bp_htn_agreement.csv
##   3  Detection-bias test (modified Poisson, HC0)         -> bp_detection_bias.csv
##   4  T2DM -> measured SBP / DBP / PP (+ cohort interaction)-> bp_t2d_models.csv
##   5  Measured BP -> MoCA / UPDRS-III, alone and with VBS -> bp_severity.csv
##   6  VBS rebuilt with measured-or-coded-or-treated HTN   -> bp_vbs_rebuilt.csv
##
## PD CAVEAT: autonomic failure in PD lowers BP and produces orthostatic
## hypotension and supine hypertension, so BP is not a clean vascular-exposure
## marker in the PD stratum. Supine BP is primary, cohort is adjusted for in
## pooled models, and orthostatic hypotension is reported in section 1.
##
## SINGLE-VISIT CAVEAT: hypertension is defined from one baseline reading
## (>=140/90 primary; >=130/80 sensitivity). Clinical diagnosis requires repeat
## readings, so "measured HTN" here is elevated BP at baseline, not a diagnosis.
##
## Packages: sandwich (robust SE). Run 01 first.
## ============================================================================

suppressPackageStartupMessages({ library(sandwich) })
options(stringsAsFactors = FALSE)

RAW <- Sys.getenv("PPMI_RAW", "/Users/alexanders.belnavis/Library/CloudStorage/Dropbox-ASU/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI")

## Hypertension thresholds (mmHg)
HTN_SBP <- 140; HTN_DBP <- 90          # primary (ESC / JNC 7)
HTN_SBP2 <- 130; HTN_DBP2 <- 80        # sensitivity (ACC/AHA 2017)

## ---- helpers (same conventions as scripts 01-02) -------------------------
find_ppmi <- function(pattern, required = TRUE) {
  f <- list.files(RAW, pattern = pattern, ignore.case = TRUE, full.names = TRUE,
                  recursive = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) {
    if (required) stop("No CSV under '", RAW, "' (searched recursively) matching: ", pattern)
    message("  [skip] no file matching: ", pattern)
    return(NULL)
  }
  f[order(file.info(f)$mtime, decreasing = TRUE)][1]   # newest download wins
}
read_ppmi <- function(pattern, required = TRUE) {
  p <- find_ppmi(pattern, required)
  if (is.null(p)) return(NULL)
  message("  reading: ", basename(p))
  read.csv(p, stringsAsFactors = FALSE, colClasses = "character", check.names = TRUE)
}
num <- function(x) suppressWarnings(as.numeric(x))
fml <- function(y, rhs) as.formula(paste(y, "~", paste(rhs, collapse = " + ")))
ppmi_date <- function(x) {            # PPMI dates are mm/yyyy
  x <- ifelse(is.na(x) | x == "", NA, x)
  as.Date(paste0("01/", x), format = "%d/%m/%Y")
}
## first column whose name matches any pattern, in order of preference
pick_col <- function(d, pats) {
  for (p in pats) {
    h <- grep(p, names(d), value = TRUE, ignore.case = TRUE)
    if (length(h)) return(h[1])
  }
  NA_character_
}

## modified Poisson (log link, HC0 robust variance; Zou 2004)
pois_row <- function(y, covs, data, term, label) {
  d <- data[complete.cases(data[, c(y, covs)]), ]
  if (nrow(d) < 25 || sum(d[[y]]) < 5 || length(unique(d[[term]])) < 2) return(NULL)
  m <- glm(fml(y, covs), data = d, family = poisson(link = "log"))
  V <- vcovHC(m, type = "HC0")
  b <- coef(m)[term]; se <- sqrt(diag(V))[term]
  data.frame(model = label, outcome = y, term = term, n = nrow(d),
             events = sum(d[[y]]), aPR = exp(b),
             ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
             p = 2 * pnorm(-abs(b / se)), row.names = NULL)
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
             p = s[term, 4], R2 = summary(m)$r.squared, row.names = NULL)
}

## ---- 0. analytic sample ---------------------------------------------------
df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$PATNO  <- as.character(df$PATNO)
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))
EXP <- "T2D_Group"
HAS_EDUC <- any(!is.na(df$EDUC))
moca_cov <- c("AGE", "MALE", if (HAS_EDUC) "EDUC")

## ---- 1. BP extraction + descriptives --------------------------------------
cat("\n===== 1. Baseline blood pressure =====\n")
vs <- read_ppmi("Vital_Signs")
vs$PATNO <- as.character(vs$PATNO)

c_sbp  <- pick_col(vs, c("^SYSSUP$", "SYS.*SUP", "^SYSBP$", "^SBP$"))
c_dbp  <- pick_col(vs, c("^DIASUP$", "DIA.*SUP", "^DIABP$", "^DBP$"))
c_sbpS <- pick_col(vs, c("^SYSSTND$", "SYS.*ST(A)?ND"))
c_dbpS <- pick_col(vs, c("^DIASTND$", "DIA.*ST(A)?ND"))
cat("  BP columns used: supine SBP =", c_sbp, "| supine DBP =", c_dbp,
    "| standing SBP =", c_sbpS, "| standing DBP =", c_dbpS, "\n")
if (is.na(c_sbp) || is.na(c_dbp)) {
  cat("  Vital_Signs columns found:\n"); print(names(vs))
  stop("Supine SBP/DBP columns not found - set c_sbp / c_dbp by hand above.")
}

clean <- function(x, lo, hi) { x <- num(x); x[!is.na(x) & (x < lo | x > hi)] <- NA; x }
vs$SBP    <- clean(vs[[c_sbp]], 70, 260)
vs$DBP    <- clean(vs[[c_dbp]], 40, 150)
vs$SBP_ST <- if (!is.na(c_sbpS)) clean(vs[[c_sbpS]], 60, 260) else NA_real_
vs$DBP_ST <- if (!is.na(c_dbpS)) clean(vs[[c_dbpS]], 30, 150) else NA_real_
if (!"INFODT" %in% names(vs)) vs$INFODT <- NA_character_

## SBP and DBP must come from the SAME visit, so pick one ROW per participant
## (baseline, then screening, then earliest), not one value per column.
vs <- vs[!is.na(vs$SBP) & !is.na(vs$DBP), ]
rk <- match(vs$EVENT_ID, c("BL", "SC")); rk[is.na(rk)] <- 3L
vs <- vs[order(vs$PATNO, rk), ]
vs <- vs[!duplicated(vs$PATNO), c("PATNO", "EVENT_ID", "INFODT",
                                  "SBP", "DBP", "SBP_ST", "DBP_ST")]
names(vs)[names(vs) == "EVENT_ID"] <- "BP_EVENT"
names(vs)[names(vs) == "INFODT"]   <- "BP_DATE"
df <- merge(df, vs, by = "PATNO", all.x = TRUE)
cat("  BP available for", sum(!is.na(df$SBP)), "of", nrow(df), "participants;",
    "visit used:\n"); print(table(df$BP_EVENT, useNA = "ifany"))

df$MAP      <- df$DBP + (df$SBP - df$DBP) / 3
df$PP       <- df$SBP - df$DBP                      # pulse pressure (stiffness)
df$SBP10    <- df$SBP / 10                          # per-10-mmHg scaling
df$PP10     <- df$PP / 10
df$HTN_MEAS    <- as.integer(df$SBP >= HTN_SBP  | df$DBP >= HTN_DBP)
df$HTN_MEAS130 <- as.integer(df$SBP >= HTN_SBP2 | df$DBP >= HTN_DBP2)
## orthostatic hypotension: supine-to-standing drop >=20 systolic or >=10 diastolic
df$OH <- with(df, ifelse(is.na(SBP_ST) | is.na(DBP_ST), NA_integer_,
                         as.integer((SBP - SBP_ST) >= 20 | (DBP - DBP_ST) >= 10)))

## ---- 1b. antihypertensive use (optional) ----------------------------------
## Unambiguous BP drugs count on name alone. Drugs with common non-BP uses in
## this population (beta blockers - propranolol for tremor; alpha blockers -
## BPH; loop diuretics / spironolactone - heart failure) count only when the
## recorded indication mentions hypertension / blood pressure.
df$ANTIHTN <- NA_integer_
cm <- read_ppmi("Concomitant_Med", required = FALSE)
if (!is.null(cm) && "CMTRT" %in% names(cm)) {
  cm$PATNO <- as.character(cm$PATNO)
  drug <- tolower(ifelse(is.na(cm$CMTRT), "", cm$CMTRT))
  ind_cols <- grep("INDC|INDIC", names(cm), value = TRUE, ignore.case = TRUE)
  ind <- tolower(do.call(paste, c(lapply(ind_cols, function(cc) ifelse(is.na(cm[[cc]]), "", cm[[cc]])),
                                   list(sep = " "))))
  if (!length(ind_cols)) ind <- rep("", nrow(cm))
  bp_ind <- grepl("hypertens|blood pressure|\\bhtn\\b|\\bhbp\\b", ind)
  rx_sure <- paste0("pril\\b|sartan\\b|amlodipine|nifedipine|felodipine|nicardipine|",
                    "isradipine|thiazide|chlorthalidone|indapamide|diltiazem|verapamil|",
                    "hydralazine|clonidine|minoxidil|methyldopa|aliskiren|eplerenone|",
                    "triamterene|amiloride|azilsartan|sacubitril")
  rx_amb  <- paste0("olol\\b|doxazosin|terazosin|prazosin|furosemide|torsemide|",
                    "bumetanide|spironolactone")
  is_aht <- grepl(rx_sure, drug) | (grepl(rx_amb, drug) & bp_ind) | bp_ind

  ## active at the BP visit when start/stop dates allow it; otherwise ever-recorded
  c_st <- pick_col(cm, c("^STARTDT$", "START")); c_sp <- pick_col(cm, c("^STOPDT$", "STOP"))
  bpd  <- setNames(ppmi_date(df$BP_DATE), df$PATNO)[cm$PATNO]
  if (!is.na(c_st) && !is.na(c_sp) && any(!is.na(bpd))) {
    st <- ppmi_date(cm[[c_st]]); sp <- ppmi_date(cm[[c_sp]])
    active <- is.na(bpd) | ((is.na(st) | st <= bpd) & (is.na(sp) | sp >= bpd))
    cat("  Antihypertensive flag: active at the BP visit (", c_st, "/", c_sp, ")\n")
  } else {
    active <- rep(TRUE, nrow(cm))
    cat("  Antihypertensive flag: EVER recorded (no usable start/stop dates)\n")
  }
  on_aht <- unique(cm$PATNO[is_aht & active])
  ## participants with no medication log rows are treated as untreated
  df$ANTIHTN <- as.integer(df$PATNO %in% on_aht)
  cat("  On antihypertensive at baseline:", sum(df$ANTIHTN), "\n")
}
HAS_AHT <- any(!is.na(df$ANTIHTN))

## coded OR measured OR treated hypertension
df$HTN_ANY <- as.integer(df$HTN == 1 | (!is.na(df$HTN_MEAS) & df$HTN_MEAS == 1) |
                         (!is.na(df$ANTIHTN) & df$ANTIHTN == 1))
df$HTN_ANY[is.na(df$SBP) & df$HTN == 0] <- NA

## restrict all downstream models to participants with BP, so original and
## BP-informed definitions are compared on identical rows
bp <- df[!is.na(df$SBP), ]

msd <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "" else sprintf("%.1f (%.1f)", mean(x), sd(x)) }
npc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "" else sprintf("%d (%.1f%%)", sum(x), 100 * mean(x)) }
desc_vars <- list(SBP = msd, DBP = msd, MAP = msd, PP = msd,
                  HTN = npc, HTN_MEAS = npc, HTN_MEAS130 = npc, ANTIHTN = npc,
                  HTN_ANY = npc, OH = npc)
grp <- rbind(data.frame(cohort = "All", t2d = c(0, 1)),
             expand.grid(cohort = levels(bp$Cohort), t2d = c(0, 1), stringsAsFactors = FALSE))
t1 <- do.call(rbind, lapply(seq_len(nrow(grp)), function(i) {
  g <- bp[bp[[EXP]] == grp$t2d[i] & (grp$cohort[i] == "All" | bp$Cohort == grp$cohort[i]), ]
  out <- data.frame(cohort = grp$cohort[i], T2DM = grp$t2d[i], n = nrow(g))
  for (v in names(desc_vars)) out[[v]] <- desc_vars[[v]](g[[v]])
  out
}))
## overall T2DM vs no-T2DM p-values (Welch t / chi-square)
pv <- sapply(names(desc_vars), function(v) {
  x <- bp[[v]]; if (all(is.na(x))) return(NA)
  if (identical(desc_vars[[v]], msd)) t.test(x ~ bp[[EXP]])$p.value
  else suppressWarnings(chisq.test(table(bp[[EXP]], x))$p.value)
})
t1 <- rbind(t1, cbind(data.frame(cohort = "All", T2DM = NA, n = NA),
                      as.data.frame(as.list(sprintf("p = %.3g", pv)),
                                    col.names = names(desc_vars))))
write.csv(t1, file.path(RAW, "bp_descriptives.csv"), row.names = FALSE)
print(t1, row.names = FALSE)

## ---- 2. coded HTN vs measured BP ------------------------------------------
cat("\n===== 2. Coded HTN (Medical Conditions Log) vs measured BP =====\n")
agree <- function(g, meas, label) {
  a <- sum(g$HTN == 1 & g[[meas]] == 1); b <- sum(g$HTN == 1 & g[[meas]] == 0)
  c <- sum(g$HTN == 0 & g[[meas]] == 1); d <- sum(g$HTN == 0 & g[[meas]] == 0)
  n <- a + b + c + d
  po <- (a + d) / n; pe <- ((a + b) * (a + c) + (c + d) * (b + d)) / n^2
  data.frame(group = label, measure = meas, n = n,
             coded_and_elevated = a, coded_not_elevated = b,
             elevated_not_coded = c, neither = d,
             kappa = (po - pe) / (1 - pe),
             pct_elevated_among_uncoded = 100 * c / (c + d),
             pct_controlled_among_coded = 100 * b / (a + b))
}
t2 <- do.call(rbind, lapply(c("HTN_MEAS", "HTN_MEAS130"), function(m)
  rbind(agree(bp, m, "All"),
        agree(bp[bp[[EXP]] == 0, ], m, "No T2DM"),
        agree(bp[bp[[EXP]] == 1, ], m, "T2DM"))))
write.csv(t2, file.path(RAW, "bp_htn_agreement.csv"), row.names = FALSE)
print(t2, row.names = FALSE, digits = 3)

## ---- 3. detection-bias test -----------------------------------------------
## If T2DM -> coded HTN were driven by more frequent assessment, then:
##   (a) the aPR should shrink when HTN is defined independently of the log
##       (measured, or coded-or-measured-or-treated), and
##   (b) among participants WITHOUT coded HTN, non-diabetic participants should
##       carry MORE undiagnosed elevated BP (aPR for T2DM < 1).
## Treatment lowers measured BP in diabetic participants, which biases the
## measured-only row toward the null; HTN_ANY is the fairer comparison.
## Covariates match table2_aPR_T2D.csv (age, sex, BMI).
cat("\n===== 3. Detection-bias test (modified Poisson) =====\n")
cv <- c(EXP, "AGE", "MALE", "BMI")
t3 <- rbind(
  pois_row("HTN",         cv, bp, EXP, "a1 Coded HTN (log) - reproduces Table 2 on BP rows"),
  pois_row("HTN_MEAS",    cv, bp, EXP, "a2 Measured BP >=140/90"),
  pois_row("HTN_MEAS130", cv, bp, EXP, "a3 Measured BP >=130/80"),
  pois_row("HTN_ANY",     cv, bp, EXP, "a4 Coded OR measured OR treated"),
  pois_row("HTN_MEAS",    cv, bp[bp$HTN == 0, ], EXP, "b1 Undiagnosed: >=140/90 among uncoded"),
  pois_row("HTN_MEAS130", cv, bp[bp$HTN == 0, ], EXP, "b2 Undiagnosed: >=130/80 among uncoded"),
  pois_row("HTN_MEAS",    cv, bp[bp$HTN == 1, ], EXP, "c1 Uncontrolled: >=140/90 among coded"))
if (HAS_AHT) t3 <- rbind(t3,
  pois_row("HTN_MEAS", c(cv, "ANTIHTN"), bp, EXP, "a2b Measured >=140/90, adj. antihypertensive"),
  pois_row("ANTIHTN",  cv, bp, EXP, "d1 Antihypertensive use"))
write.csv(t3, file.path(RAW, "bp_detection_bias.csv"), row.names = FALSE)
print(t3, row.names = FALSE, digits = 3)

## ---- 4. T2DM -> measured BP -----------------------------------------------
cat("\n===== 4. T2DM and measured BP (linear) =====\n")
cv4  <- c(EXP, "AGE", "MALE", "BMI", "Cohort")
cv4a <- c(cv4, if (HAS_AHT) "ANTIHTN")
t4 <- do.call(rbind, lapply(c("SBP", "DBP", "MAP", "PP"), function(y) rbind(
  lm_row(y, cv4, bp, EXP, paste0(y, " ~ T2DM")),
  if (HAS_AHT) lm_row(y, cv4a, bp, EXP, paste0(y, " ~ T2DM, adj. antihypertensive")))))
## does the T2DM-BP association differ by cohort?
t4_int <- do.call(rbind, lapply(c("SBP", "PP"), function(y) {
  d <- bp[complete.cases(bp[, c(y, cv4a)]), ]
  a <- lm(fml(y, cv4a), data = d)
  b <- lm(fml(y, c(paste0(EXP, "*Cohort"), setdiff(cv4a, c(EXP, "Cohort")))), data = d)
  x <- anova(a, b)
  data.frame(model = paste0("T2DM x Cohort interaction on ", y), outcome = y,
             term = "interaction", n = nrow(d), beta = NA, se = NA,
             ci_low = NA, ci_high = NA, p = x$`Pr(>F)`[2], R2 = summary(b)$r.squared)
}))
t4_strat <- do.call(rbind, lapply(levels(bp$Cohort), function(cc) {
  g <- bp[bp$Cohort == cc, ]
  if (sum(g[[EXP]]) < 5) return(NULL)
  cvs <- c(EXP, "AGE", "MALE", "BMI", if (HAS_AHT) "ANTIHTN")
  rbind(lm_row("SBP", cvs, g, EXP, paste0("stratified SBP ~ T2DM: ", cc)),
        lm_row("PP",  cvs, g, EXP, paste0("stratified PP ~ T2DM: ", cc)))
}))
t4 <- rbind(t4, t4_int, t4_strat)
write.csv(t4, file.path(RAW, "bp_t2d_models.csv"), row.names = FALSE)
print(t4, row.names = FALSE, digits = 3)

## ---- 5. measured BP and symptom severity ----------------------------------
## Mirrors severity_moca.csv (02, section 6): education-adjusted MoCA, cohort-
## adjusted; BMI added only when the predictor does not contain obesity.
## Joint models (VBS + SBP) are reported at both terms - same fitted model.
cat("\n===== 5. Measured BP and severity =====\n")
d5 <- bp[!is.na(bp$MOCA_ADJ), ]
aht <- if (HAS_AHT) "ANTIHTN"
t5 <- rbind(
  lm_row("MOCA_ADJ", c("SBP10", moca_cov, "BMI", aht, "Cohort"), d5, "SBP10",   "MoCA ~ SBP (per 10 mmHg)"),
  lm_row("MOCA_ADJ", c("PP10",  moca_cov, "BMI", aht, "Cohort"), d5, "PP10",    "MoCA ~ pulse pressure (per 10 mmHg)"),
  lm_row("MOCA_ADJ", c("HTN_MEAS", moca_cov, "BMI", aht, "Cohort"), d5, "HTN_MEAS", "MoCA ~ measured BP >=140/90"),
  lm_row("MOCA_ADJ", c("VBS", moca_cov, "Cohort"), d5, "VBS",                  "MoCA ~ VBS (BP rows; compare M2)"),
  lm_row("MOCA_ADJ", c("VBS", "SBP10", moca_cov, aht, "Cohort"), d5, "VBS",    "MoCA ~ VBS + SBP: VBS term"),
  lm_row("MOCA_ADJ", c("VBS", "SBP10", moca_cov, aht, "Cohort"), d5, "SBP10",  "MoCA ~ VBS + SBP: SBP term"),
  lm_row("MOCA_ADJ", c("RF_sub", "SBP10", moca_cov, aht, "Cohort"), d5, "RF_sub", "MoCA ~ RF_sub + SBP: RF_sub term"),
  lm_row("MOCA_ADJ", c("RF_sub", "SBP10", moca_cov, aht, "Cohort"), d5, "SBP10",  "MoCA ~ RF_sub + SBP: SBP term"))
t5_strat <- do.call(rbind, lapply(levels(d5$Cohort), function(cc) {
  g <- d5[d5$Cohort == cc, ]
  rbind(lm_row("MOCA_ADJ", c("SBP10", moca_cov, "BMI", aht), g, "SBP10", paste0("stratified MoCA ~ SBP: ", cc)),
        lm_row("MOCA_ADJ", c("VBS", "SBP10", moca_cov, aht), g, "VBS",   paste0("stratified MoCA ~ VBS + SBP, VBS term: ", cc)))
}))
## motor: UPDRS-III within prodromal and PD (as in 02, section 7). In PD,
## orthostatic hypotension is added because autonomic failure lowers BP and
## tracks motor severity independently of vascular burden.
t5_motor <- do.call(rbind, lapply(c("Prodromal", "PD"), function(cc) {
  g <- bp[bp$Cohort == cc & !is.na(bp$UPDRS3), ]
  oh <- if (cc == "PD" && sum(!is.na(g$OH)) > 0.8 * nrow(g)) "OH"
  rbind(lm_row("UPDRS3", c("SBP10", "AGE", "MALE", "BMI", aht, oh), g, "SBP10", paste0("UPDRS-III ~ SBP (", cc, ")")),
        lm_row("UPDRS3", c("VBS", "SBP10", "AGE", "MALE", aht, oh), g, "VBS",   paste0("UPDRS-III ~ VBS + SBP, VBS term (", cc, ")")),
        lm_row("UPDRS3", c("VBS", "SBP10", "AGE", "MALE", aht, oh), g, "SBP10", paste0("UPDRS-III ~ VBS + SBP, SBP term (", cc, ")")))
}))
t5 <- rbind(t5, t5_strat, t5_motor)
write.csv(t5, file.path(RAW, "bp_severity.csv"), row.names = FALSE)
print(t5, row.names = FALSE, digits = 3)

## ---- 6. VBS rebuilt with BP-informed hypertension -------------------------
## Swap coded HTN for HTN_ANY and rerun the headline models on identical rows.
## If the T2DM -> burden and burden -> MoCA estimates hold, the VBS findings
## do not depend on how hypertension was ascertained.
cat("\n===== 6. VBS with measured-or-coded-or-treated HTN =====\n")
b6 <- bp[!is.na(bp$HTN_ANY), ]
b6$VBS_mBP <- b6$VBS    - b6$HTN + b6$HTN_ANY
b6$RF_mBP  <- b6$RF_sub - b6$HTN + b6$HTN_ANY
m6 <- b6[!is.na(b6$MOCA_ADJ), ]
t6 <- rbind(
  lm_row("VBS",      c(EXP, "AGE", "MALE", "BMI"), b6, EXP, "T2DM -> VBS, original HTN (compare model A)"),
  lm_row("VBS_mBP",  c(EXP, "AGE", "MALE", "BMI"), b6, EXP, "T2DM -> VBS, BP-informed HTN"),
  lm_row("RF_sub",   c(EXP, "AGE", "MALE"),        b6, EXP, "T2DM -> RF_sub, original HTN (compare model B)"),
  lm_row("RF_mBP",   c(EXP, "AGE", "MALE"),        b6, EXP, "T2DM -> RF_sub, BP-informed HTN"),
  lm_row("MOCA_ADJ", c("VBS",     moca_cov, "Cohort"), m6, "VBS",     "MoCA ~ VBS, original HTN (compare M2)"),
  lm_row("MOCA_ADJ", c("VBS_mBP", moca_cov, "Cohort"), m6, "VBS_mBP", "MoCA ~ VBS, BP-informed HTN"),
  lm_row("MOCA_ADJ", c("RF_sub",  moca_cov, "Cohort"), m6, "RF_sub",  "MoCA ~ RF_sub, original HTN (compare M4)"),
  lm_row("MOCA_ADJ", c("RF_mBP",  moca_cov, "Cohort"), m6, "RF_mBP",  "MoCA ~ RF_sub, BP-informed HTN"))
write.csv(t6, file.path(RAW, "bp_vbs_rebuilt.csv"), row.names = FALSE)
print(t6, row.names = FALSE, digits = 3)

cat("\nReading guide:\n",
    "- Section 3: a1 vs a4 similar AND b1 not below 1 -> detection bias is not\n",
    "  driving the T2DM-HTN association (answers Reviewer 2 #17).\n",
    "- Section 5: if VBS stays significant with SBP in the model, the cognitive\n",
    "  signal is not just blood pressure.\n",
    "- Section 6: original vs BP-informed rows should be close; if so, report\n",
    "  in one sentence and keep the full table in the supplement.\n")
cat("\nWrote: bp_descriptives.csv, bp_htn_agreement.csv, bp_detection_bias.csv,",
    "bp_t2d_models.csv, bp_severity.csv, bp_vbs_rebuilt.csv\n")
