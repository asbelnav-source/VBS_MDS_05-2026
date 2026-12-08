## ============================================================================
## PPMI Vascular Burden Score - analytic sample construction (R)
## T2DM-ONLY exposure + cognitive / motor severity variables
##
## Port of build_analytic_sample_Final.py with two changes required by the
## revised Introduction:
##   (1) EXPOSURE: type 2 diabetes mellitus only. Prediabetes / impaired
##       glucose / insulin resistance are classified separately and, by
##       default, EXCLUDED from the analytic sample rather than silently
##       counted as unexposed (see PREDM_HANDLING).
##   (2) SEVERITY: baseline MoCA (cognitive) and Hoehn & Yahr stage (motor),
##       plus MDS-UPDRS totals as continuous companions, are merged in so the
##       vascular signature can be related to symptom severity.
##
## PATCHED: education years now taken as the first NON-MISSING value per
## participant (screening preferred), with implausible values dropped.
##
## Output: rebuilt_analytic_T2D.csv (one row per participant)
##         dm_classification_counts.csv (for the Figure 1 exclusion boxes)
## ============================================================================

## ---- 0. Options -----------------------------------------------------------
RAW <- "/Users/alexanders.belnavis/Library/CloudStorage/Dropbox-ASU/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"          # directory holding the PPMI CSV downloads

## How to treat participants whose ONLY glycemic entry is prediabetes /
## impaired glucose / insulin resistance:
##   "exclude" - drop them (cleanest contrast: T2DM vs no dysglycemia)
##   "control" - keep them coded 0 (larger unexposed group, but the referent
##               is then contaminated with dysglycemia; report as sensitivity)
PREDM_HANDLING <- "exclude"

## Medical Conditions Log entries that say "diabetes" / "diabetes mellitus"
## with no type specified. In a cohort of this age most are type 2, but this
## is an assumption and should be stated in Methods. Set FALSE to exclude them
## as unclassifiable (run it both ways as a sensitivity analysis).
UNSPECIFIED_AS_T2D <- TRUE

## Type 1 diabetes is always excluded (different vascular etiology).

## ---- 1. helpers -----------------------------------------------------------

## PPMI downloads under RAW are organized into topic subfolders (Medical
## History/, Subject_Demographics/, Motor___MDS-UPDRS/, etc.), not one flat
## folder, so every search below must recurse. If a redownload arrives as a
## .zip (e.g. Motor___MDS-UPDRS.zip) and hasn't been extracted yet, or is
## newer than a stale extraction sitting next to it, extract it now so the
## recursive search below can see its contents. Re-run-safe: only re-extracts
## when the zip is newer than what's already on disk.
unzip_newer_exports <- function(raw) {
  zips <- list.files(raw, pattern = "\\.zip$", ignore.case = TRUE,
                     full.names = TRUE, recursive = TRUE)
  for (z in zips) {
    target <- file.path(dirname(z),
                        paste0(tools::file_path_sans_ext(basename(z)), "_unzipped"))
    existing <- list.files(target, recursive = TRUE, full.names = TRUE)
    stale <- !length(existing) || file.info(z)$mtime > max(file.info(existing)$mtime)
    if (stale) {
      message("  unzipping newer export: ", basename(z))
      dir.create(target, showWarnings = FALSE, recursive = TRUE)
      unzip(z, exdir = target, overwrite = TRUE)
    }
  }
}
unzip_newer_exports(RAW)

find_ppmi <- function(pattern, required = TRUE) {
  f <- list.files(RAW, pattern = pattern, ignore.case = TRUE, full.names = TRUE,
                  recursive = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) {
    if (required) stop("No CSV under '", RAW, "' (searched recursively) matching: ", pattern)
    message("  [skip] no file matching: ", pattern)
    return(NULL)
  }
  f[order(file.info(f)$mtime, decreasing = TRUE)]       # all matches, newest first
}

## PATCHED: tries matching files newest-first and uses the first one that has a
## PATNO column. Files without one (data dictionaries, code lists, outputs that
## happen to match the pattern) are skipped with a message naming them. The
## byte-order mark Excel adds on re-save is stripped, so a re-saved file reads
## as PATNO rather than X.U.FEFF.PATNO.
read_ppmi <- function(pattern, required = TRUE) {
  cand <- find_ppmi(pattern, required)
  for (p in cand) {
    d <- read.csv(p, stringsAsFactors = FALSE, colClasses = "character",
                  check.names = TRUE, fileEncoding = "UTF-8-BOM")
    names(d) <- sub("^(X\\.U\\.FEFF\\.|ï\\.\\.|X\\.)(?=PATNO$)", "", names(d), perl = TRUE)
    if ("PATNO" %in% names(d)) {
      message("  reading: ", basename(p), " (", nrow(d), " rows)")
      return(d)
    }
    message("  [skip] ", p, "\n         has no PATNO column (", nrow(d),
            " rows; first columns: ", paste(head(names(d), 4), collapse = ", "), ")")
  }
  if (required) stop("No file matching '", pattern, "' has a PATNO column - see [skip] lines above.")
  NULL
}

## One value per participant, preferring baseline, then screening, then the
## earliest available non-missing value (equivalent to pick_baseline() in the
## Python build script).
pick_baseline <- function(d, col, id_col = "PATNO", ev_col = "EVENT_ID",
                          prefer = c("BL", "SC")) {
  d <- d[!is.na(d[[col]]), c(id_col, ev_col, col)]
  if (!nrow(d)) return(setNames(numeric(0), character(0)))
  rk <- match(d[[ev_col]], prefer)
  rk[is.na(rk)] <- length(prefer) + 1L
  d <- d[order(d[[id_col]], rk), ]
  d <- d[!duplicated(d[[id_col]]), ]
  setNames(d[[col]], d[[id_col]])
}

num <- function(x) suppressWarnings(as.numeric(x))

## ---- 2. cohort frame (exclude SWEDD) --------------------------------------
message("\n== cohort frame ==")
sch <- read_ppmi("Subject_Cohort_History")
sch$PATNO <- as.character(sch$PATNO)
df <- sch[sch$COHORT %in% c("1", "2", "4"), ]
df <- df[!duplicated(df$PATNO), c("PATNO", "COHORT")]
df$Cohort <- c("1" = "PD", "2" = "Control", "4" = "Prodromal")[df$COHORT]
n_cohort <- nrow(df)

## ---- 3. Medical Conditions Log --------------------------------------------
## Glycemic status is classified into mutually exclusive categories BEFORE the
## vascular factors are ascertained, so the exposure definition is explicit.
message("\n== medical conditions log ==")
mc <- read_ppmi("Medical_Conditions_Log")
mc$PATNO  <- as.character(mc$PATNO)
mc$MHTERM <- ifelse(is.na(mc$MHTERM), "", mc$MHTERM)
term <- tolower(mc$MHTERM)
hit  <- function(p) grepl(p, term, perl = TRUE)

## exclude non-diabetic / non-current uses of the word "diabetes"
r_notdm <- hit("insipidus|gestational|steroid[- ]?induced|family history|risk of|screening for")

r_pre <- hit(paste0("pre[- ]?diabet|impaired glucose|impaired fasting glucose|",
                    "glucose intolerance|borderline diabet|insulin resistan|",
                    "hyperglycemi|metabolic syndrome")) & !r_notdm
r_t1  <- hit("diabet") & hit("type\\s*1|type\\s*i\\b|t1dm|\\biddm\\b|juvenile") & !r_notdm
r_t2  <- hit("diabet") & hit("type\\s*2|type\\s*ii\\b|t2dm|\\bniddm\\b|non[- ]insulin[- ]dependent") & !r_notdm
## "diabetes" / "diabetes mellitus" with no type stated
r_unsp <- hit("\\bdiabet") & !r_t1 & !r_t2 & !r_pre & !r_notdm

flags <- data.frame(PATNO = mc$PATNO,
                    p_t2 = as.integer(r_t2), p_t1 = as.integer(r_t1),
                    p_unsp = as.integer(r_unsp), p_pre = as.integer(r_pre))
flags <- aggregate(cbind(p_t2, p_t1, p_unsp, p_pre) ~ PATNO, data = flags, FUN = max)

df <- df[df$PATNO %in% unique(mc$PATNO), ]        # require a completed log
n_haslog <- nrow(df)
df <- merge(df, flags, by = "PATNO", all.x = TRUE)
for (v in c("p_t2", "p_t1", "p_unsp", "p_pre")) df[[v]][is.na(df[[v]])] <- 0

## mutually exclusive class, highest specificity first
df$DM_CLASS <- "None"
df$DM_CLASS[df$p_pre  == 1] <- "PreDM"
df$DM_CLASS[df$p_unsp == 1] <- "DM_unspecified"
df$DM_CLASS[df$p_t1   == 1] <- "T1D"
df$DM_CLASS[df$p_t2   == 1] <- "T2D"
if (UNSPECIFIED_AS_T2D) df$DM_CLASS[df$DM_CLASS == "DM_unspecified"] <- "T2D"

message("\nGlycemic classification (before exclusions):")
print(table(df$DM_CLASS))

## ---- 4. vascular factors (unchanged rules from the Python build) ----------
RULES <- list(
  HTN    = list(inc = "hypertension|high blood pressure|\\bhtn\\b",         exc = "pulmonary|ocular"),
  HLD    = list(inc = "hyperlipid|hypercholester|high cholesterol|dyslipid|elevated cholesterol|high lipid|hypertriglycerid", exc = NULL),
  OSA    = list(inc = "sleep apn|obstructive sleep|\\bosa\\b",              exc = NULL),
  STROKE = list(inc = "\\bstroke|\\btia\\b|transient isch|\\bcva\\b",       exc = "post-stroke"),
  CAD    = list(inc = "coronary|myocardial infarction|angina|isch[ae]mic heart|heart attack|cabg|atherosclerotic heart|ptca|stent.*heart", exc = "\\bvein|venous"),
  AFIB   = list(inc = "atrial fibrillation|atrial flutter|afib|a-fib",      exc = NULL)
)
for (fac in names(RULES)) {
  keep <- grepl(RULES[[fac]]$inc, term, perl = TRUE)
  if (!is.null(RULES[[fac]]$exc))
    keep <- keep & !grepl(RULES[[fac]]$exc, term, perl = TRUE)
  df[[fac]] <- as.integer(df$PATNO %in% unique(mc$PATNO[keep]))
}

## ---- 5. BMI + obesity ------------------------------------------------------
message("\n== vitals / demographics ==")
vs <- read_ppmi("Vital_Signs")
vs$PATNO <- as.character(vs$PATNO)
vs$BMI <- num(vs$WGTKG) / (num(vs$HTCM) / 100)^2
vs <- vs[!is.na(vs$BMI) & vs$BMI > 10 & vs$BMI < 80, ]
df$BMI   <- as.numeric(pick_baseline(vs, "BMI")[df$PATNO])
df$OBESE <- as.integer(df$BMI >= 30)              # WHO threshold

## ---- 6. age, sex, education ------------------------------------------------
age <- read_ppmi("Age_at_visit")
age$PATNO <- as.character(age$PATNO)
age$AGE_AT_VISIT <- num(age$AGE_AT_VISIT)
df$AGE <- as.numeric(pick_baseline(age, "AGE_AT_VISIT")[df$PATNO])

demo <- read_ppmi("Demographics")
demo$PATNO <- as.character(demo$PATNO)
demo <- demo[!duplicated(demo$PATNO), ]
df$MALE <- as.integer(setNames(demo$SEX, demo$PATNO)[df$PATNO] == "1")

## education years - needed for MoCA models (strong MoCA confounder).
## PATCHED: take the first NON-MISSING value per participant (screening is the
## visit where SOCIOECO is collected; TRANS rows are later re-entries), then
## drop implausible values so the <=12-year MoCA adjustment is not mis-triggered.
se <- read_ppmi("Socio.?Econom", required = FALSE)
if (!is.null(se) && "EDUCYRS" %in% names(se)) {
  se$PATNO   <- as.character(se$PATNO)
  se$EDUCYRS <- num(se$EDUCYRS)
  se <- se[!is.na(se$EDUCYRS), ]
  df$EDUC <- as.numeric(pick_baseline(se, "EDUCYRS", prefer = c("SC", "BL"))[df$PATNO])
} else if ("EDUCYRS" %in% names(demo)) {
  df$EDUC <- as.numeric(setNames(num(demo$EDUCYRS), demo$PATNO)[df$PATNO])
} else {
  df$EDUC <- NA_real_
  message("  [warn] EDUCYRS not found - MoCA models will run unadjusted for education")
}
n_educ_bad <- sum(!is.na(df$EDUC) & (df$EDUC < 4 | df$EDUC > 25))
df$EDUC[!is.na(df$EDUC) & (df$EDUC < 4 | df$EDUC > 25)] <- NA
if (n_educ_bad) message("  dropped ", n_educ_bad, " implausible EDUCYRS values (<4 or >25)")

## ---- 7. SEVERITY: MoCA, Hoehn & Yahr, MDS-UPDRS ---------------------------
message("\n== severity measures ==")

## Cognitive: MoCA total. PPMI supplies the raw total (MCATOT); the standard
## +1 adjustment for <=12 years of education is applied here and capped at 30.
moca <- read_ppmi("Montreal_Cognitive|MoCA", required = FALSE)
if (!is.null(moca)) {
  moca$PATNO <- as.character(moca$PATNO)
  mcol <- intersect(c("MCATOT", "MCATOT_ADJ", "MOCA"), names(moca))[1]
  moca[[mcol]] <- num(moca[[mcol]])
  df$MOCA <- as.numeric(pick_baseline(moca, mcol)[df$PATNO])
  df$MOCA_ADJ <- pmin(30, df$MOCA + as.integer(!is.na(df$EDUC) & df$EDUC <= 12))
} else {
  df$MOCA <- NA_real_; df$MOCA_ADJ <- NA_real_
}

## Motor: Hoehn & Yahr stage (NHY) and MDS-UPDRS Part III total from the
## Part III form. Baseline PD participants are untreated, but if PDSTATE is
## populated the OFF record is preferred.
p3 <- read_ppmi("MDS.?UPDRS.*Part.?III|MDS_UPDRS_Part_III", required = FALSE)
if (!is.null(p3)) {
  p3$PATNO <- as.character(p3$PATNO)
  if ("PDSTATE" %in% names(p3)) {
    p3$.off <- ifelse(is.na(p3$PDSTATE) | p3$PDSTATE %in% c("", "OFF"), 0L, 1L)
    p3 <- p3[order(p3$PATNO, p3$.off), ]
  }
  p3$NHY    <- num(p3$NHY)
  p3$NP3TOT <- num(p3$NP3TOT)
  df$HY     <- as.numeric(pick_baseline(p3, "NHY")[df$PATNO])
  df$UPDRS3 <- as.numeric(pick_baseline(p3, "NP3TOT")[df$PATNO])
} else {
  df$HY <- NA_real_; df$UPDRS3 <- NA_real_
}

## Non-motor companions (optional; Part I is the non-motor experiences scale)
p1 <- read_ppmi("MDS.?UPDRS.*Part.?I[_ ]|MDS.?UPDRS.*Part.?I$|Part_I_Patient", required = FALSE)
if (!is.null(p1)) {
  p1$PATNO <- as.character(p1$PATNO)
  p1cols <- intersect(c("NP1RTOT", "NP1PTOT"), names(p1))
  if (length(p1cols)) {
    for (cc in p1cols) p1[[cc]] <- num(p1[[cc]])
    p1$NP1 <- rowSums(p1[, p1cols, drop = FALSE], na.rm = TRUE)
    df$UPDRS1 <- as.numeric(pick_baseline(p1, "NP1")[df$PATNO])
  } else df$UPDRS1 <- NA_real_
} else df$UPDRS1 <- NA_real_

## Disease duration for the PD-subset sensitivity model (optional)
pdx <- read_ppmi("PD_Diagnosis_History|Primary_Clinical_Diagnosis", required = FALSE)
df$PD_DUR <- NA_real_
if (!is.null(pdx) && "PDDXDT" %in% names(pdx)) {
  pdx$PATNO <- as.character(pdx$PATNO); pdx <- pdx[!duplicated(pdx$PATNO), ]
  dx <- as.Date(paste0("01/", pdx$PDDXDT), format = "%d/%m/%Y")
  names(dx) <- pdx$PATNO
  if ("INFODT" %in% names(vs)) {
    bl <- vs[vs$EVENT_ID %in% c("BL", "SC"), ]
    bl <- bl[!duplicated(bl$PATNO), ]
    v  <- setNames(as.Date(paste0("01/", bl$INFODT), format = "%d/%m/%Y"), bl$PATNO)
    df$PD_DUR <- as.numeric(v[df$PATNO] - dx[df$PATNO]) / 365.25
  }
}

## ---- 8. composite scores ---------------------------------------------------
VF <- c("HTN", "HLD", "OSA", "OBESE", "STROKE", "CAD", "AFIB")
df$VBS    <- rowSums(df[, VF])                                  # 0-7
df$RF_sub <- rowSums(df[, c("HTN", "HLD", "OSA", "OBESE")])      # 0-4
df$VE_sub <- rowSums(df[, c("STROKE", "CAD", "AFIB")])           # 0-3

## ---- 9. exposure definition + exclusions ----------------------------------
df$T2D_Group <- as.integer(df$DM_CLASS == "T2D")

drop_classes <- c("T1D")
if (PREDM_HANDLING == "exclude")   drop_classes <- c(drop_classes, "PreDM")
if (!UNSPECIFIED_AS_T2D)           drop_classes <- c(drop_classes, "DM_unspecified")

excl <- table(df$DM_CLASS[df$DM_CLASS %in% drop_classes])
df <- df[!df$DM_CLASS %in% drop_classes, ]

## complete case on exposure + covariates (severity is analyzed on its own
## complete-case subsets, so it is NOT required here)
df <- df[!is.na(df$AGE) & !is.na(df$BMI) & !is.na(df$MALE), ]

df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))

keep <- c("PATNO", "Cohort", "DM_CLASS", "T2D_Group", VF, "BMI", "AGE", "MALE",
          "EDUC", "VBS", "RF_sub", "VE_sub",
          "MOCA", "MOCA_ADJ", "HY", "UPDRS3", "UPDRS1", "PD_DUR")
df <- df[, keep]
write.csv(df, file.path(RAW, "rebuilt_analytic_T2D.csv"), row.names = FALSE)

## ---- 10. exclusion accounting (for Figure 1) ------------------------------
acct <- data.frame(
  step = c("Cohort assignment (PD/Prodromal/Control, SWEDD excluded)",
           "With completed Medical Conditions Log",
           paste0("Excluded by glycemic class (", paste(drop_classes, collapse = "/"), ")"),
           "Analytic sample (complete age, sex, BMI)"),
  n = c(n_cohort, n_haslog, sum(excl), nrow(df)))
write.csv(acct, file.path(RAW, "dm_classification_counts.csv"), row.names = FALSE)

message("\n----------------------------------------------------------")
print(acct, row.names = FALSE)
message("\nT2DM = ", sum(df$T2D_Group), " (",
        sprintf("%.1f", 100 * mean(df$T2D_Group)), "%)   |   No dysglycemia = ",
        sum(df$T2D_Group == 0))
print(table(df$Cohort, df$T2D_Group, dnn = c("Cohort", "T2DM")))
message("Severity coverage:  MoCA n=", sum(!is.na(df$MOCA)),
        " | H&Y n=", sum(!is.na(df$HY)),
        " | MDS-UPDRS III n=", sum(!is.na(df$UPDRS3)),
        " | EDUC n=", sum(!is.na(df$EDUC)))