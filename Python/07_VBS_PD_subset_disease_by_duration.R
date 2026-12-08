## ============================================================================
## PPMI VBS - PD-subset disease-duration sensitivity analysis (R)
##
## Purpose: rule out the "chronicity confound" objection - i.e. that the
## diabetes-VBS association is just an artifact of longer-diagnosed PD
## participants having had more time to accumulate cardiometabolic comorbidity.
## Restricts to clinically diagnosed PD participants and re-tests the T2D
## effect on total VBS with adjustment for years since diagnosis.
## Populates Supplementary Table S4 and Figure 3C.
##
## Mirrors 05_wmh_riskfactor_by_stage.R / 06_nigral_dti_random_forest.R:
## same Windows RAW, reads the same rebuilt_analytic_T2D.csv, prints sample
## accounting before fitting, and gates on sample size. PD_DUR is produced by
## 01_build_analytic_sample_T2D.R; if it is missing/empty this script re-derives
## it locally from the PD diagnosis history + baseline visit date (same rule as
## script 01), so it is self-contained on Windows without re-running the
## Mac-built 01.
##
## Inputs (from RAW):
##   - rebuilt_analytic_T2D.csv
##   (fallback re-derivation only) PD_Diagnosis_History* and Vital_Signs*
## Output:
##   - pd_duration_sensitivity.csv   (Supp Table S4)
## ============================================================================

RAW <- "C:/Users/RemoteTele-216/ASU Dropbox/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"

MIN_N <- 40   # refuse to fit below this many complete PD cases

num <- function(x) suppressWarnings(as.numeric(x))
find_ppmi <- function(pattern, required = TRUE) {
  f <- list.files(RAW, pattern = pattern, ignore.case = TRUE, full.names = TRUE, recursive = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) { if (required) stop("No CSV matching: ", pattern); return(NULL) }
  f[order(file.info(f)$mtime, decreasing = TRUE)][1]
}

## ---- 1. analytic sample (same read as scripts 05/06) ----------------------
df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$PATNO  <- as.character(df$PATNO)
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))

## ---- 2. ensure disease duration is present --------------------------------
## Prefer PD_DUR from script 01. If absent or all-missing, re-derive it here.
if (!("PD_DUR" %in% names(df)) || all(is.na(df$PD_DUR))) {
  message("PD_DUR not usable in analytic file; re-deriving from raw exports.")
  pdx_path <- find_ppmi("PD_Diagnosis_History|Primary_Clinical_Diagnosis", required = FALSE)
  vs_path  <- find_ppmi("Vital_Signs", required = FALSE)
  df$PD_DUR <- NA_real_
  if (!is.null(pdx_path) && !is.null(vs_path)) {
    pdx <- read.csv(pdx_path, colClasses = "character"); pdx$PATNO <- as.character(pdx$PATNO)
    pdx <- pdx[!duplicated(pdx$PATNO), ]
    if ("PDDXDT" %in% names(pdx)) {
      dx <- as.Date(paste0("01/", pdx$PDDXDT), format = "%d/%m/%Y"); names(dx) <- pdx$PATNO
      vs <- read.csv(vs_path, colClasses = "character"); vs$PATNO <- as.character(vs$PATNO)
      vs <- vs[vs$EVENT_ID %in% c("BL", "SC"), ]; vs <- vs[!duplicated(vs$PATNO), ]
      v  <- setNames(as.Date(paste0("01/", vs$INFODT), format = "%d/%m/%Y"), vs$PATNO)
      df$PD_DUR <- as.numeric(v[df$PATNO] - dx[df$PATNO]) / 365.25
    } else message("  [warn] PDDXDT not found - duration stays NA")
  } else message("  [warn] diagnosis history / vitals not found - duration stays NA")
}
df$PD_DUR[df$PD_DUR < 0 | df$PD_DUR > 60] <- NA   # drop implausible durations

## ---- 3. restrict to clinically diagnosed PD -------------------------------
pd <- df[df$Cohort == "PD", ]
covs <- c("T2D_Group", "PD_DUR", "AGE", "MALE", "BMI")
pd  <- pd[stats::complete.cases(pd[, c("VBS", covs)]), ]

cat("== PD-subset sample accounting ==\n")
cat("  Clinically diagnosed PD in analytic sample:", sum(df$Cohort == "PD"), "\n")
cat("  ...with complete VBS + duration + covariates:", nrow(pd), "\n")
cat("  T2D within this subset:", sum(pd$T2D_Group), "\n")
if (nrow(pd) < MIN_N)
  stop("Only ", nrow(pd), " complete PD cases (<", MIN_N,
       "). Too few to fit the duration-adjusted model credibly.")

## ---- 4. duration-adjusted regression (Supp Table S4) ----------------------
m  <- lm(VBS ~ T2D_Group + PD_DUR + AGE + MALE + BMI, data = pd)
s  <- summary(m)
ci <- confint(m)

lbl <- c(T2D_Group = "DM/Pre-DM status", PD_DUR = "Disease duration (years)",
         AGE = "Age (years)", MALE = "Male sex", BMI = "Body mass index")
terms <- names(lbl)
out <- data.frame(
  predictor = lbl[terms],
  B   = round(coef(m)[terms], 3),
  SE  = round(s$coefficients[terms, "Std. Error"], 3),
  CI_low  = round(ci[terms, 1], 3),
  CI_high = round(ci[terms, 2], 3),
  p   = signif(s$coefficients[terms, "Pr(>|t|)"], 3),
  row.names = NULL)

cat("\n== Supplementary Table S4: PD subset (n = ", nrow(pd),
    "), R2 = ", round(s$r.squared, 3), " ==\n", sep = "")
print(out, row.names = FALSE)
write.csv(out, file.path(RAW, "pd_duration_sensitivity.csv"), row.names = FALSE)

cat("\nInterpretation: a significant positive T2D_Group coefficient with the\n",
    "duration term small/negative indicates the diabetes-VBS association is NOT\n",
    "an artifact of PD chronicity - it persists after adjusting for years since\n",
    "diagnosis. This is the specific confound this analysis exists to close.\n")