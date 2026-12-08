## ============================================================================
## PPMI VBS - diabetes-specific DOSE GRADIENT
##
## Purpose: distinguish "type 2 diabetes as a disease with duration and
## severity" from "diabetes as one member of a co-occurring cardiometabolic
## cluster". A metabolic-syndrome framing cannot produce this analysis, because
## glycemic status there is a binary criterion. This is the empirical content
## of the reframe.
##
## Two candidate exposures, both optional depending on your PPMI data cut:
##   (A) YEARS SINCE DIABETES ONSET, from the Medical Conditions Log onset date
##   (B) GLYCEMIC LEVEL (HbA1c or fasting glucose), from blood chemistry
##
## The script DISCOVERS the relevant columns and test names first and prints
## what it found, rather than assuming variable names that vary by download.
## Run 01_build_analytic_sample_T2D.R first.
##
## Outputs: dose_gradient_duration.csv, dose_gradient_glycemia.csv
## ============================================================================

suppressPackageStartupMessages({ library(sandwich) })
RAW <- "/Users/alexanders.belnavis/Library/CloudStorage/Dropbox-ASU/Alexander Belnavis/Belnavis Dissertation Program/JOG- Cardiometabolic  Risk Factor Burden Across PD Spectrum/PPMI"

df <- read.csv(file.path(RAW, "rebuilt_analytic_T2D.csv"))
df$Cohort <- factor(df$Cohort, levels = c("Control", "Prodromal", "PD"))
df$PATNO  <- as.character(df$PATNO)
HAS_EDUC  <- any(!is.na(df$EDUC))
num  <- function(x) suppressWarnings(as.numeric(x))
fml  <- function(y, rhs) as.formula(paste(y, "~", paste(rhs, collapse = " + ")))

find_ppmi <- function(pattern) {
  f <- list.files(RAW, pattern = pattern, ignore.case = TRUE, full.names = TRUE,
                  recursive = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) return(NULL)
  f[order(file.info(f)$mtime, decreasing = TRUE)][1]
}

lm_row <- function(y, covs, data, term, label) {
  d <- data[complete.cases(data[, c(y, covs)]), ]
  if (nrow(d) < 25) return(NULL)
  m <- lm(fml(y, covs), data = d); s <- summary(m)$coefficients
  if (!term %in% rownames(s)) return(NULL)
  ci <- confint(m)
  data.frame(model = label, outcome = y, term = term, n = nrow(d),
             beta = s[term,1], se = s[term,2],
             ci_low = ci[term,1], ci_high = ci[term,2],
             p = s[term,4], R2 = summary(m)$r.squared)
}

## ===========================================================================
## (A) DURATION OF DIABETES
## ===========================================================================
cat("\n===== A. Diabetes duration gradient =====\n")
p <- find_ppmi("Medical_Conditions_Log")
dur_tab <- NULL
if (is.null(p)) {
  cat("  [skip] Medical Conditions Log not found\n")
} else {
  mc <- read.csv(p, colClasses = "character")
  mc$PATNO <- as.character(mc$PATNO)
  ## discover any onset/diagnosis date column
  cand <- grep("DIAG|ONSET|STDT|STARTDT|MHSTDAT|MHYEAR", names(mc),
               value = TRUE, ignore.case = TRUE)
  cat("  Candidate onset/date columns:", if (length(cand)) paste(cand, collapse = ", ")
      else "NONE FOUND", "\n")
  if (length(cand)) {
    ## restrict to the diabetes rows, using the same rule as script 01
    term <- tolower(ifelse(is.na(mc$MHTERM), "", mc$MHTERM))
    isdm <- grepl("diabet", term) &
      !grepl("insipidus|gestational|pre[- ]?diabet|type\\s*1|t1dm", term)
    dm <- mc[isdm, c("PATNO", cand), drop = FALSE]
    ## try each candidate column until one parses for a usable number of people
    for (cc in cand) {
      v <- dm[[cc]]
      yr <- suppressWarnings(as.numeric(sub(".*?(\\d{4}).*", "\\1", v)))
      yr[yr < 1920 | yr > 2030] <- NA
      cat("   ", cc, ": parsed onset year for", sum(!is.na(yr)), "diabetes entries\n")
      if (sum(!is.na(yr)) >= 20) {
        onset <- tapply(yr, dm$PATNO, min, na.rm = TRUE)     # earliest entry
        onset[!is.finite(onset)] <- NA
        df$DM_ONSET_YR <- as.numeric(onset[df$PATNO])
        break
      }
    }
  }
  if ("DM_ONSET_YR" %in% names(df)) {
    ## baseline year: approximate from age at visit is not possible, so use the
    ## PPMI baseline visit year if available, else the modal enrollment year.
    pv <- find_ppmi("Vital_Signs")
    base_yr <- NA
    if (!is.null(pv)) {
      vs <- read.csv(pv, colClasses = "character"); vs$PATNO <- as.character(vs$PATNO)
      if ("INFODT" %in% names(vs)) {
        vs <- vs[vs$EVENT_ID %in% c("BL", "SC"), ]
        vs <- vs[!duplicated(vs$PATNO), ]
        by <- suppressWarnings(as.numeric(sub(".*?(\\d{4}).*", "\\1", vs$INFODT)))
        base_yr <- setNames(by, vs$PATNO)
      }
    }
    df$DM_DURATION <- if (length(base_yr) > 1)
      as.numeric(base_yr[df$PATNO]) - df$DM_ONSET_YR else NA
    df$DM_DURATION[df$DM_DURATION < 0 | df$DM_DURATION > 60] <- NA
    
    dd <- df[df$T2D_Group == 1 & !is.na(df$DM_DURATION), ]
    cat("  Participants with usable diabetes duration:", nrow(dd),
        " median", median(dd$DM_DURATION), "years\n")
    if (nrow(dd) >= 25) {
      covs <- c("DM_DURATION", "AGE", "MALE")
      dur_tab <- do.call(rbind, list(
        lm_row("VBS",      c(covs, "BMI"), dd, "DM_DURATION", "VBS ~ duration"),
        lm_row("RF_sub",   covs,           dd, "DM_DURATION", "RF sub ~ duration"),
        lm_row("VE_sub",   c(covs, "BMI"), dd, "DM_DURATION", "VE sub ~ duration"),
        lm_row("MOCA_ADJ", c(covs, if (HAS_EDUC) "EDUC"), dd, "DM_DURATION", "MoCA ~ duration"),
        lm_row("UPDRS3",   c(covs, "BMI"), dd, "DM_DURATION", "UPDRS-III ~ duration")))
      print(dur_tab, row.names = FALSE, digits = 3)
      write.csv(dur_tab, file.path(RAW, "dose_gradient_duration.csv"), row.names = FALSE)
    } else cat("  Too few participants with duration data to model.\n")
  }
}

## ===========================================================================
## (B) GLYCEMIC LEVEL
## ===========================================================================
cat("\n===== B. Glycemic level gradient =====\n")
p <- find_ppmi("Blood_Chemistry|Hematology|Laboratory|Clinical_Labs")
gly_tab <- NULL
if (is.null(p)) {
  cat("  [skip] no blood chemistry / lab file found in", RAW, "\n")
} else {
  lab <- read.csv(p, colClasses = "character")
  lab$PATNO <- as.character(lab$PATNO)
  namecol <- grep("TSTNAM|TESTNAME|LTSTNAME|LTSTCODE|TESTCD", names(lab),
                  value = TRUE, ignore.case = TRUE)[1]
  rescol  <- grep("LSIRES|LSIRESN|RESULT|LRESN|LVALUE", names(lab),
                  value = TRUE, ignore.case = TRUE)[1]
  cat("  Using test-name column:", namecol, " result column:", rescol, "\n")
  if (!is.na(namecol) && !is.na(rescol)) {
    hits <- unique(lab[[namecol]][grepl("hba1c|a1c|glucose|glycated|hemoglobin a",
                                        lab[[namecol]], ignore.case = TRUE)])
    cat("  Matching test names found:", if (length(hits)) paste(hits, collapse = " | ")
        else "NONE", "\n")
    if (length(hits)) {
      ## prefer HbA1c; fall back to glucose
      pick <- hits[grepl("a1c|glycated", hits, ignore.case = TRUE)]
      if (!length(pick)) pick <- hits
      sub <- lab[lab[[namecol]] %in% pick, ]
      sub$val <- num(sub[[rescol]])
      sub <- sub[!is.na(sub$val), ]
      if ("EVENT_ID" %in% names(sub)) {
        rk <- match(sub$EVENT_ID, c("BL","SC")); rk[is.na(rk)] <- 3L
        sub <- sub[order(sub$PATNO, rk), ]
      }
      sub <- sub[!duplicated(sub$PATNO), ]
      df$GLY <- as.numeric(setNames(sub$val, sub$PATNO)[df$PATNO])
      cat("  Glycemic value available for", sum(!is.na(df$GLY)), "of", nrow(df),
          " median", median(df$GLY, na.rm = TRUE), "\n")
      
      dg <- df[!is.na(df$GLY), ]
      if (nrow(dg) >= 50) {
        covs <- c("GLY", "AGE", "MALE")
        gly_tab <- do.call(rbind, list(
          lm_row("VBS",      c(covs, "BMI"), dg, "GLY", "VBS ~ glycemia (all)"),
          lm_row("RF_sub",   covs,           dg, "GLY", "RF sub ~ glycemia (all)"),
          lm_row("VE_sub",   c(covs, "BMI"), dg, "GLY", "VE sub ~ glycemia (all)"),
          lm_row("MOCA_ADJ", c(covs, if (HAS_EDUC) "EDUC"), dg, "GLY", "MoCA ~ glycemia (all)"),
          ## and within the diabetic subgroup - a gradient here is the strongest
          ## evidence that severity of disease, not cluster membership, matters
          lm_row("VBS",      c(covs, "BMI"), dg[dg$T2D_Group == 1, ], "GLY", "VBS ~ glycemia (T2DM only)"),
          lm_row("MOCA_ADJ", c(covs, if (HAS_EDUC) "EDUC"), dg[dg$T2D_Group == 1, ], "GLY", "MoCA ~ glycemia (T2DM only)")))
        print(gly_tab, row.names = FALSE, digits = 3)
        write.csv(gly_tab, file.path(RAW, "dose_gradient_glycemia.csv"), row.names = FALSE)
      } else cat("  Too few participants with glycemic data to model.\n")
    }
  }
}

cat("\nIf both sections printed [skip] or NONE, PPMI's data cut does not carry\n",
    "the fields, and the dose-gradient analysis should be dropped rather than\n",
    "forced. Say so in the limitations: burden was ascertained from presence or\n",
    "absence of diagnoses, without duration or glycemic severity.\n")
