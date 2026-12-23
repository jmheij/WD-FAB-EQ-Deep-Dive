# Settings, data, and item sets (sourced by the other scripts)

# ---- settings -----------------------------------------------------------------------------------
data_file <- "../../01_data/Datenexport_restructured_9.dta"    # paths relative to this folder
out_dir   <- "../../04_outputs/paper1/results"

NCYCLES       <- 2000                            # EM cycle limit
MISS_MAX      <- 0.6                             # fit per form: items missing for >= 60% left out
THETA_GRID    <- seq(-6, 6, length.out = 201)    # information
BAND_WIDTH    <- 2                               # information bands
N_FIXED       <- 5                               # CAT: bank items after the EQ-5D-5L item
SE_STOP       <- 0.3                             # CAT: stop at SE < 0.3
AGE_DIF       <- 60                              # DIF: < 60 vs >= 60 years
AGE_DIF_CHECK <- 65                              # DIF check: < 65 vs >= 65 years

# ---- packages -----------------------------------------------------------------------------------
suppressMessages({
  library(haven)
  library(mirt)
  library(mirtCAT)
})
invisible(loadNamespace("GPArotation"))          # oblimin rotation in mirt
used_versions <- c(mirt = "1.45.1", mirtCAT = "1.14", GPArotation = "2025.3.1")
installed <- sapply(names(used_versions), function(pkg) format(packageVersion(pkg)))
if (any(installed != used_versions)) {
  warning("package versions differ from those used for the paper (",
          paste(names(used_versions), used_versions, collapse = ", "),
          "); estimates may differ slightly")
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

# ---- items and questionnaire forms --------------------------------------------------------------
items   <- read.csv("items.csv", stringsAsFactors = FALSE)
eq_vars <- paste0("Z_EQ5D_", 1:5)                # MO, SC, UA, PD, AD

# forms: questionnaire versions that contained form a, b, or c of the bank; the other versions had
# its anchor items only. fit_drop: items given in only some versions of a form
pairs <- list(
  MO = list(bank = "Basic Mobility", eq = "Z_EQ5D_1",
            forms = list(a = c(1, 4, 7, 10), b = c(2, 5, 8, 11), c = c(3, 6, 9, 12)),
            fit_drop = list(c = c("PD460_1", "PD245_142"))),
  AD = list(bank = "Mood & Emotions", eq = "Z_EQ5D_5",
            forms = list(a = c(7, 10, 19, 22, 31), b = c(8, 11, 20, 23, 32),
                         c = c(9, 12, 21, 24, 33)),
            fit_drop = list()))

# ---- data ---------------------------------------------------------------------------------------
vars <- c(items$variable, eq_vars, "questoinnaire_code", "Z_SEX", "Z_ALTER", "Z_SCHULAB",
          "Z_GRUND_RENTE", "Z_SRH", "Z_EQVAS_n", "Z_GEHHILFE")
d <- read_stata(data_file, col_select = tidyselect::all_of(vars))
age <- suppressWarnings(as.numeric(d$Z_ALTER))   # stored as text
stopifnot(sum(is.na(age)) == sum(is.na(d$Z_ALTER) | trimws(d$Z_ALTER) == ""))
d <- as.data.frame(lapply(d[names(d) != "Z_ALTER"], function(x) as.numeric(zap_labels(x))))
d$age <- age

# per pair: bank items, anchors, and responses (X) of all participants with at least one answer
for (key in names(pairs)) {
  p <- pairs[[key]]
  p$items   <- items$variable[items$bank == p$bank]
  p$anchors <- items$variable[items$bank == p$bank & items$anchor]
  X <- d[, c(p$items, p$eq)]
  answered  <- rowSums(!is.na(X)) > 0
  p$X       <- X[answered, ]
  p$version <- d$questoinnaire_code[answered]
  pairs[[key]] <- p
}

# ---- helpers ------------------------------------------------------------------------------------
check_converged <- function(fit, label) {
  if (!extract.mirt(fit, "converged")) stop(label, ": not converged in ", NCYCLES, " EM cycles")
  cat(sprintf("%s: converged after %d EM cycles\n", label, extract.mirt(fit, "iterations")))
  fit
}
save_results <- function(x, file) {
  write.csv(x, file.path(out_dir, file), row.names = FALSE, na = "")
}
