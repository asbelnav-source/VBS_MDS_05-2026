## ============================================================================
## PPMI VBS - White-matter hypointensity (WMH) vs cardiometabolic risk-factor
## burden, tested by disease stage
##
## Motivation: the primary manuscript analysis (Supplementary Analysis S1)
## found VBS not associated with WMH in the full n=677 imaging subset. This
## script asks a more targeted follow-up: does the RISK-FACTOR sub-score
## (RF_sub, the component that actually carries the diabetes signal) relate
## to WMH differently by cohort or by T2D status - i.e. is prodromal PD a
## differentially "sensitive window" where cardiometabolic burden is already
## visible in white-matter tissue, even though the pooled null held?
##
## DESIGN NOTE - read before running:
##   Restricting to the diabetes-duration subgroup (participants with a
##   documented diabetes onset year - ~55 people in the manuscript's main
##   sample) and THEN splitting by cohort (control/prodromal/PD) produces per
##   cell n's that are very likely too small to support inference (potentially
##   single digits in some cells). That analysis is included below as a
##   labeled, gated, DESCRIPTIVE-ONLY secondary check - it will refuse to fit
##   a regression in any cell below MIN_N_STRATIFIED and will just report
##   counts and a raw correlation instead.
##
##   The PRIMARY analysis instead uses an interaction term
##   (RF_sub x Cohort, and RF_sub x T2D_Group) fit on the FULL imaging
##   subsample. This keeps all ~677-1713 participants (whichever N survives
##   merging) rather than throwing away power on a stratified subsample, and
##   is the version I'd trust enough to report a p-value for.
##
## Inputs required (all read from RAW, same convention as scripts 01/04):
##   - rebuilt_analytic_T2D.csv          (output of 01_build_analytic_sample_T2D.R)
##   - FS7_ASEG_VOL_14Jan2026.csv         (FreeSurfer 7 ASEG volumes; baseline)
##   - Medical_Conditions_Log (raw PPMI) (re-derives DM_DURATION; see script 04)
##   - Vital_Signs (raw PPMI)            (baseline visit year, for duration calc)
##
## Outputs:
##   - wmh_riskfactor_interaction.csv    (primary: full-sample interaction models)
##   - wmh_riskfactor_duration_subset.csv (secondary: descriptive, gated)
## ============================================================================

suppressPackageStartupMessages({ library(sandwich); library(lmtest) })

RAW <- "C:/Users/RemoteTele-216/ASU Dropbox/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"
## Minimum n per cell before a stratified model/correlation will be computed
## at all. Below this, we print counts only and move on - do not lower this
## just to force a number out; that's exactly the underpowered-subgroup
## pattern already flagged as a limitation elsewhere in the manuscript.
MIN_N_STRATIFIED <- 15

num <- function(x) suppressWarnings(as.numeric(x))
find_ppmi <- function(pattern, required = TRUE) {
  f <- list.files(RAW, pattern = pattern, ignore.case = TRUE, full.names = TRUE, recursive = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) { if (required) stop("No CSV matching: ", pattern); return(NULL) }
  f[order(file.info(f)$mtime, decreasing = TRUE)][1]
}

## ---- 1. load analytic sample + imaging ------------------------------------
df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))
df$PATNO  <- as.character(df$PATNO)

fs_path <- find_ppmi("FS7_ASEG_VOL", required = FALSE)
if (is.null(fs_path)) fs_path <- file.path(dirname(RAW), "FS7_ASEG_VOL_14Jan2026.csv")
fs <- read.csv(fs_path, colClasses = "character")
fs$PATNO <- as.character(fs$PATNO)
fs <- fs[fs$EVENT_ID == "BL", ]
fs <- fs[!duplicated(fs$PATNO), ]
fs$WM_hypointensities             <- num(fs$WM_hypointensities)
fs$EstimatedTotalIntraCranialVol  <- num(fs$EstimatedTotalIntraCranialVol)

## normalize WM hypointensity volume (mm3) to mL per L of eTIV, then log —
## matches the manuscript's "log-normalized WMH volume" / "mL per L eTIV" framing
fs$WMH_norm <- (fs$WM_hypointensities / 1000) / (fs$EstimatedTotalIntraCranialVol / 1e6)
fs$WMH_log  <- log(fs$WMH_norm)

df <- merge(df, fs[, c("PATNO", "WMH_norm", "WMH_log")], by = "PATNO", all.x = TRUE)

cat("== Merge accounting ==\n")
cat("  Analytic sample (T2D-defined):        ", nrow(df), "\n")
cat("  ...with usable baseline WMH:          ", sum(!is.na(df$WMH_log)), "\n")
print(table(df$Cohort, !is.na(df$WMH_log), dnn = c("Cohort", "has_WMH")))
print(table(df$T2D_Group, !is.na(df$WMH_log), dnn = c("T2D", "has_WMH")))

## ============================================================================
## PRIMARY: RF_sub x Cohort and RF_sub x T2D_Group interactions on WMH,
## fit on the full imaging subsample (no duration restriction).
## ============================================================================
cat("\n===== PRIMARY: does the RF_sub-WMH slope differ by stage? =====\n")

imgd <- df[!is.na(df$WMH_log) & !is.na(df$RF_sub) & !is.na(df$AGE) &
             !is.na(df$MALE) & !is.na(df$BMI) & !is.na(df$Cohort), ]
cat("  n available for interaction models:", nrow(imgd), "\n")

primary_rows <- list()
if (nrow(imgd) >= 50) {
  m_cohort <- lm(WMH_log ~ RF_sub * Cohort + AGE + MALE + BMI, data = imgd)
  print(summary(m_cohort)$coefficients)
  m_t2d    <- lm(WMH_log ~ RF_sub * T2D_Group + AGE + MALE + BMI, data = imgd)
  print(summary(m_t2d)$coefficients)
  
  grab <- function(m, term, label) {
    s <- summary(m)$coefficients
    if (!term %in% rownames(s)) return(NULL)
    ci <- confint(m)[term, ]
    data.frame(model = label, term = term, n = nrow(imgd),
               beta = s[term, 1], se = s[term, 2],
               ci_low = ci[1], ci_high = ci[2], p = s[term, 4])
  }
  primary_rows <- list(
    grab(m_cohort, "RF_sub:CohortProdromal", "WMH ~ RF_sub*Cohort"),
    grab(m_cohort, "RF_sub:CohortPD",        "WMH ~ RF_sub*Cohort"),
    grab(m_t2d,    "RF_sub:T2D_Group",       "WMH ~ RF_sub*T2D_Group"))
  primary_tab <- do.call(rbind, Filter(Negate(is.null), primary_rows))
  write.csv(primary_tab, file.path(RAW, "wmh_riskfactor_interaction.csv"), row.names = FALSE)
  cat("\n  Interpretation guide: a significant RF_sub:Cohort term means the\n",
      "  risk-factor/WMH slope genuinely differs by stage (the 'sensitive\n",
      "  window' hypothesis). A null interaction with a possible RF_sub main\n",
      "  effect means burden tracks WMH similarly across stages - still\n",
      "  useful, but it would NOT support prodromal-specific targeting.\n")
} else {
  cat("  Too few imaging-complete cases (<50) to fit the interaction models.\n",
      "  Report imaging-subsample WMH~VBS null result as-is; do not force a\n",
      "  stage-interaction claim on this n.\n")
}

## ============================================================================
## SECONDARY (exploratory, gated): diabetes-duration subset, by cohort.
## Descriptive only. Will not fit a regression in a cell below MIN_N_STRATIFIED.
## ============================================================================
cat("\n===== SECONDARY: duration subgroup x cohort (exploratory) =====\n")

## re-derive DM_DURATION using the same rule as script 04 (kept local/
## self-contained rather than depending on 04 having been re-run)
mc_path <- find_ppmi("Medical_Conditions_Log", required = FALSE)
vs_path <- find_ppmi("Vital_Signs", required = FALSE)
dur_tab <- NULL

if (is.null(mc_path) || is.null(vs_path)) {
  cat("  [skip] Medical_Conditions_Log or Vital_Signs not found - cannot compute duration.\n")
} else {
  mc <- read.csv(mc_path, colClasses = "character"); mc$PATNO <- as.character(mc$PATNO)
  cand <- grep("DIAG|ONSET|STDT|STARTDT|MHSTDAT|MHYEAR", names(mc), value = TRUE, ignore.case = TRUE)
  term <- tolower(ifelse(is.na(mc$MHTERM), "", mc$MHTERM))
  isdm <- grepl("diabet", term) & !grepl("insipidus|gestational|pre[- ]?diabet|type\\s*1|t1dm", term)
  dm <- mc[isdm, c("PATNO", cand), drop = FALSE]
  onset <- NULL
  for (cc in cand) {
    yr <- suppressWarnings(as.numeric(sub(".*?(\\d{4}).*", "\\1", dm[[cc]])))
    yr[yr < 1920 | yr > 2030] <- NA
    if (sum(!is.na(yr)) >= 20) { onset <- tapply(yr, dm$PATNO, min, na.rm = TRUE); break }
  }
  if (is.null(onset)) {
    cat("  [skip] no usable onset-year column found (see script 04 output).\n")
  } else {
    onset[!is.finite(onset)] <- NA
    df$DM_ONSET_YR <- as.numeric(onset[df$PATNO])
    vs <- read.csv(vs_path, colClasses = "character"); vs$PATNO <- as.character(vs$PATNO)
    vs <- vs[vs$EVENT_ID %in% c("BL", "SC"), ]; vs <- vs[!duplicated(vs$PATNO), ]
    base_yr <- setNames(suppressWarnings(as.numeric(sub(".*?(\\d{4}).*", "\\1", vs$INFODT))), vs$PATNO)
    df$DM_DURATION <- as.numeric(base_yr[df$PATNO]) - df$DM_ONSET_YR
    df$DM_DURATION[df$DM_DURATION < 0 | df$DM_DURATION > 60] <- NA
    
    dd <- df[df$T2D_Group == 1 & !is.na(df$DM_DURATION) & !is.na(df$WMH_log), ]
    cat("  T2D + documented onset year + usable WMH:", nrow(dd), "\n")
    print(table(dd$Cohort))
    
    rows <- list()
    for (co in levels(df$Cohort)) {
      sub <- dd[dd$Cohort == co, ]
      n_co <- nrow(sub)
      if (n_co < MIN_N_STRATIFIED) {
        cat("  [", co, "] n =", n_co, "- below MIN_N_STRATIFIED (", MIN_N_STRATIFIED,
            "); reporting counts only, no test.\n")
        next
      }
      ct <- suppressWarnings(cor.test(sub$RF_sub, sub$WMH_log))
      rows[[co]] <- data.frame(cohort = co, n = n_co, r = unname(ct$estimate),
                               ci_low = ct$conf.int[1], ci_high = ct$conf.int[2], p = ct$p.value)
      cat("  [", co, "] n =", n_co, " r(RF_sub, WMH_log) =", round(ct$estimate, 3),
          " p =", signif(ct$p.value, 3), "\n")
    }
    if (length(rows)) {
      dur_tab <- do.call(rbind, rows)
      write.csv(dur_tab, file.path(RAW, "wmh_riskfactor_duration_subset.csv"), row.names = FALSE)
    } else {
      cat("  No cohort cleared MIN_N_STRATIFIED - nothing written. This subgroup\n",
          "  is too small to report as anything beyond a raw count; say so in\n",
          "  the limitations rather than presenting an unstable correlation.\n")
    }
  }
}

cat("\n----------------------------------------------------------\n")
cat("If the PRIMARY interaction is null but you still want to report the\n",
    "duration-subset numbers, present them explicitly as hypothesis-generating\n",
    "with the exact n's shown above - do not imply cohort-level inference from\n",
    "a subsample this small.\n")