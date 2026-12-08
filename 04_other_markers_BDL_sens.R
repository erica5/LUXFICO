# LUXFICO fecal-readout sensitivity analyses for values below detection limit
#
# Outcomes:
#   Table S7  (header row 4): stool calprotectin, LCN2, and GH101
#   Table S12 (header row 5): six glycan-targeting enzyme activities
#
# Primary crossover specification:
#   outcome ~ Diet + Period + Sequence + (1 | NID)
#
# Biological replicate samples within a visit are retained. The participant
# random intercept accounts for repeated observations from the same person.
# Censoring is handled at the sample level before any summaries are calculated.
#
# Sensitivity analyses:
#   1. DL substitution: DL/2, DL/sqrt(2), and DL
#   2. Detected-only analysis: abundance among detected samples (log-normal
#      mixed model); BDL samples are excluded
#   3. Left-censored normal mixed model on the log scale (primary for GH101)
#   4. Two-part model (reviewer request; outcomes with BDL values only):
#        a. probability of detection (logistic mixed model, odds ratio LF/HF)
#        b. abundance among detected samples; plus a joint 2-df Wald test
#
# Reported dietary effects:
#   - Continuous components: geometric-mean ratio, LF / HF
#   - GH101 detected abundance: difference in existing log-intensity, LF - HF
#
# NA denotes unavailable/insufficient material or a technical exclusion and is
# never treated as a below-detection observation. BDL denotes a measured assay
# non-detect. The script can recover a DL from entries such as "<0.1", but it
# deliberately does not infer a technical DL from the lowest observed value.
# GH101 BDL means not detected by mass spectrometry. Because its numerical DL
# was not recorded, an empirical censoring threshold is defined as the lowest
# detected GH101 value. This is explicit and deterministic, unlike the former
# random Gaussian imputation. Sensitivity analyses then use threshold/2,
# threshold/sqrt(2), detected-only analysis, and a left-censored mixed model.

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(tibble)
  library(readr)
  library(broom)
  library(ggplot2)
  library(ggrepel)
  library(vegan)
  library(permute)
  library(lme4)
  library(lmerTest)
  library(GLMMadaptive)
})

# Pin the dplyr/tidyr/purrr verbs this script relies on. Other packages that may
# be attached in the same R session (e.g. Bioconductor S4 generics such as
# first()) otherwise mask them and cause errors like "unable to find an
# inherited method for function 'first'".
first <- dplyr::first
last <- dplyr::last
select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
mutate <- dplyr::mutate
summarise <- dplyr::summarise
count <- dplyr::count
slice <- dplyr::slice
recode <- dplyr::recode
extract <- tidyr::extract
reduce <- purrr::reduce
if (!requireNamespace("ggforce", quietly = TRUE)) {
  stop("Package 'ggforce' is required for fixed-size paginated A4 figure layouts.")
}

set.seed(20261124)

# Fixed pseudocount added to both groups before taking log2FC (LF/HF) for taxa
# and Table S11 family profiles.
TAXON_PSEUDOCOUNT <- 1
S11_PSEUDOCOUNT <- 1

# GH101_LOG-INT is already on a logarithmic intensity scale. Set this to 2 if
# the source column is log2 intensity or exp(1) if it is natural-log intensity.
# GH101_LOG-INT is log10 intensity, so the base is 10. This choice affects
# substituted values and the GH101 log2FC used in the correlations, but not the
# detected-only or censored-model threshold.
GH101_LOG_BASE <- 10

# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")

output_dir <- file.path(output_root, "other_markers")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Save a plot, tolerating a locked output file (e.g. the old PDF still open in
# a viewer or held by a sync/preview process). Retries, then falls back to a
# timestamped file name and warns, instead of aborting the whole script.
safe_ggsave <- function(filename, ...) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  for (attempt in 1:3) {
    ok <- tryCatch({ ggplot2::ggsave(filename, ...); TRUE },
                   error = function(e) FALSE)
    if (ok) return(invisible(filename))
    try(grDevices::graphics.off(), silent = TRUE)
    Sys.sleep(1)
  }
  alt <- sub("(\\.[A-Za-z0-9]+)$",
             paste0("_", format(Sys.time(), "%Y%m%d_%H%M%S"), "\\1"), filename)
  warning("Could not write ", filename, "; the file is probably open or locked. ",
          "Saving to ", alt, " instead.")
  ggplot2::ggsave(alt, ...)
  invisible(alt)
}

# Multi-page PDF for paginated facet plots. build(page) must return a ggplot that
# uses ggforce::facet_wrap_paginate(..., page = page). Same locked-file handling
# as safe_ggsave.
save_paged_plot <- function(filename, build, n_panels, per_page, width, height) {
  n_pages <- max(1L, ceiling(n_panels / per_page))
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  write_pages <- function(path) {
    grDevices::pdf(path, width = width, height = height, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (pg in seq_len(n_pages)) print(build(pg))
  }
  for (attempt in 1:3) {
    ok <- tryCatch({ write_pages(filename); TRUE }, error = function(e) FALSE)
    if (ok) return(invisible(filename))
    Sys.sleep(1)
  }
  alt <- sub("(\\.[A-Za-z0-9]+)$",
             paste0("_", format(Sys.time(), "%Y%m%d_%H%M%S"), "\\1"), filename)
  warning("Could not write ", filename, "; the file is probably open or locked. ",
          "Saving to ", alt, " instead.")
  write_pages(alt)
  invisible(alt)
}

# Enter the assay-specific technical DL in the units of the corresponding
# workbook column. Leave as NA only when every censored entry explicitly states
# its threshold, e.g. "<0.1". Set zero_is_censored = TRUE only if numeric zero
# is known to mean below-DL rather than a valid measured zero.
detection_limits <- tribble(
  ~outcome,                 ~technical_dl, ~zero_is_censored,
  "STL_CALPROTECTIN_UG.G",  0.000938,      FALSE,
  "STL_LCN2_UG.G",          0.000718,      FALSE,
  "GLU_nKat_per_mg",        NA_real_,      FALSE,
  "GAL_nKat_per_mg",        NA_real_,      FALSE,
  "SULF_nKat_per_g",        NA_real_,      FALSE,
  "FUC_nKat_per_mg",        NA_real_,      FALSE,
  "NAG_nKat_per_mg",        NA_real_,      FALSE,
  "GGN_nKat_per_mg",        NA_real_,      FALSE,
  "GH101_LOG-INT",           NA_real_,      FALSE
)

outcome_families <- tribble(
  ~outcome,                 ~outcome_family,
  "STL_CALPROTECTIN_UG.G", "stool_inflammation",
  "STL_LCN2_UG.G",         "stool_inflammation",
  "GLU_nKat_per_mg",       "glycan_enzyme_activity",
  "GAL_nKat_per_mg",       "glycan_enzyme_activity",
  "SULF_nKat_per_g",       "glycan_enzyme_activity",
  "FUC_nKat_per_mg",       "glycan_enzyme_activity",
  "NAG_nKat_per_mg",       "glycan_enzyme_activity",
  "GGN_nKat_per_mg",       "glycan_enzyme_activity",
  "GH101_LOG-INT",         "GH101_mass_spectrometry"
)

if (!file.exists(workbook_file)) {
  stop("Workbook not found: ", workbook_file)
}

# -----------------------------------------------------------------------------
# 1. Import the two source tables
# -----------------------------------------------------------------------------

read_sheet_table <- function(sheet, skip) {
  read_excel(
    workbook_file,
    sheet = sheet,
    skip = skip,
    col_names = TRUE,
    .name_repair = "minimal"
  ) %>%
    as.data.frame(check.names = FALSE, stringsAsFactors = FALSE) %>%
    {
      names(.) <- make.unique(names(.), sep = "__dup")
      .
    }
}

table_s7 <- read_sheet_table("Table S7", skip = 3)
table_s12 <- read_sheet_table("Table S12", skip = 4)

names(table_s7)[1] <- "NID_VISIT_DAY"
names(table_s12)[1] <- "NID_VISIT_DAY"

s7_outcomes <- c(
  "STL_CALPROTECTIN_UG.G", "STL_LCN2_UG.G", "GH101_LOG-INT"
)
s12_outcomes <- c(
  "GLU_nKat_per_mg", "GAL_nKat_per_mg", "SULF_nKat_per_g",
  "FUC_nKat_per_mg", "NAG_nKat_per_mg", "GGN_nKat_per_mg"
)

required_s7 <- c("NID_VISIT_DAY", "ARM", s7_outcomes)
required_s12 <- c("NID_VISIT_DAY", s12_outcomes)

missing_s7 <- setdiff(required_s7, names(table_s7))
missing_s12 <- setdiff(required_s12, names(table_s12))
if (length(missing_s7) > 0) {
  stop("Missing required Table S7 columns: ", paste(missing_s7, collapse = ", "))
}
if (length(missing_s12) > 0) {
  stop("Missing required Table S12 columns: ", paste(missing_s12, collapse = ", "))
}

s7_key <- table_s7 %>%
  transmute(
    SampleID = trimws(as.character(NID_VISIT_DAY)),
    ARM = toupper(trimws(as.character(ARM)))
  ) %>%
  filter(!is.na(SampleID), SampleID != "") %>%
  distinct(SampleID, .keep_all = TRUE)

inflammation_long <- table_s7 %>%
  transmute(
    SampleID = trimws(as.character(NID_VISIT_DAY)),
    ARM = toupper(trimws(as.character(ARM))),
    across(all_of(s7_outcomes), as.character)
  ) %>%
  pivot_longer(
    cols = all_of(s7_outcomes),
    names_to = "outcome",
    values_to = "raw_value"
  )

enzyme_long <- table_s12 %>%
  transmute(
    SampleID = trimws(as.character(NID_VISIT_DAY)),
    across(all_of(s12_outcomes), as.character)
  ) %>%
  left_join(s7_key, by = "SampleID") %>%
  pivot_longer(
    cols = all_of(s12_outcomes),
    names_to = "outcome",
    values_to = "raw_value"
  )

fecal_long <- bind_rows(inflammation_long, enzyme_long) %>%
  filter(!is.na(SampleID), SampleID != "") %>%
  extract(
    SampleID,
    into = c("NID", "VISITCODE", "DAY"),
    regex = "^([0-9]+)_(REF|HFD|HFW|LFD|LFW)_([0-9]+)$",
    remove = FALSE,
    convert = TRUE
  ) %>%
  filter(!is.na(NID), !is.na(VISITCODE), !is.na(DAY)) %>%
  mutate(
    ARM = toupper(trimws(as.character(ARM))),
    NID = factor(NID),
    Sequence = factor(ARM, levels = c("L2H", "H2L")),
    Diet = case_when(
      VISITCODE == "HFD" ~ "HF",
      VISITCODE == "LFD" ~ "LF",
      TRUE ~ NA_character_
    ),
    Diet = factor(Diet, levels = c("LF", "HF")),
    Period = case_when(
      Sequence == "H2L" & Diet == "HF" ~ "1",
      Sequence == "H2L" & Diet == "LF" ~ "2",
      Sequence == "L2H" & Diet == "LF" ~ "1",
      Sequence == "L2H" & Diet == "HF" ~ "2",
      TRUE ~ NA_character_
    ),
    Period = factor(Period, levels = c("1", "2"))
  ) %>%
  left_join(outcome_families, by = "outcome") %>%
  left_join(detection_limits, by = "outcome")

if (anyNA(fecal_long$Sequence[fecal_long$VISITCODE %in% c("HFD", "LFD")])) {
  stop("ARM/Sequence is missing or invalid for at least one intervention sample.")
}

# -----------------------------------------------------------------------------
# 2. Parse observed and censored measurements
# -----------------------------------------------------------------------------

parse_measurement <- function(raw_value, technical_dl, zero_is_censored) {
  raw <- trimws(as.character(raw_value))
  raw[raw %in% c("", "NA", "N/A", "NaN", ".")] <- NA_character_

  normalized <- str_replace_all(raw, ",", ".")
  explicit_dl <- suppressWarnings(as.numeric(str_match(
    normalized,
    "^\\s*<\\s*([0-9]+(?:\\.[0-9]+)?(?:[eE][-+]?[0-9]+)?)"
  )[, 2]))

  censored_token <- !is.na(normalized) & str_detect(
    str_to_upper(normalized),
    "^\\s*(<|BDL|BLQ|BLOQ|<LOD|<LOQ|ND\\b|NOT DETECTED)"
  )

  numeric_value <- suppressWarnings(as.numeric(normalized))
  zero_censored <- !is.na(numeric_value) & numeric_value == 0 & zero_is_censored
  censored <- censored_token | zero_censored

  row_dl <- ifelse(!is.na(explicit_dl), explicit_dl, technical_dl)
  detected <- !censored & !is.na(numeric_value) & numeric_value > 0

  tibble(
    numeric_value = numeric_value,
    explicit_dl = explicit_dl,
    row_dl = row_dl,
    censored = censored,
    detected = detected,
    unparsed_nonmissing = !is.na(normalized) & !censored & is.na(numeric_value)
  )
}

parsed_values <- pmap_dfr(
  fecal_long[c("raw_value", "technical_dl", "zero_is_censored")],
  parse_measurement
)
fecal_long <- bind_cols(fecal_long, parsed_values)
fecal_long <- fecal_long %>%
  mutate(
    # GH101 is already supplied as log-intensity; any finite non-BDL value is a
    # detected quantitative result and must not be log-transformed again.
    detected = if_else(
      outcome == "GH101_LOG-INT" & !censored & is.finite(numeric_value),
      TRUE,
      detected
    )
  )

if (!is.finite(GH101_LOG_BASE) || GH101_LOG_BASE <= 1) {
  stop("GH101_LOG_BASE must be greater than 1.")
}
gh101_empirical_dl <- suppressWarnings(min(
  fecal_long$numeric_value[
    fecal_long$outcome == "GH101_LOG-INT" & fecal_long$detected
  ],
  na.rm = TRUE
))
if (!is.finite(gh101_empirical_dl)) {
  stop("GH101 has BDL values but no detected value from which to define an empirical censoring threshold.")
}
fecal_long <- fecal_long %>%
  mutate(
    row_dl = if_else(outcome == "GH101_LOG-INT", gh101_empirical_dl, row_dl),
    detection_limit_source = case_when(
      outcome == "GH101_LOG-INT" ~ "empirical_minimum_detected_log_intensity",
      !is.na(explicit_dl) ~ "explicit_in_cell",
      !is.na(technical_dl) ~ "configured_technical_limit",
      TRUE ~ NA_character_
    )
  )
write.csv(
  tibble(
    outcome = "GH101_LOG-INT",
    empirical_censoring_threshold = gh101_empirical_dl,
    log_base_assumed_for_substitution = GH101_LOG_BASE,
    n_detected = sum(fecal_long$outcome == "GH101_LOG-INT" & fecal_long$detected),
    n_BDL = sum(fecal_long$outcome == "GH101_LOG-INT" & fecal_long$censored),
    note = paste(
      "Threshold is the lowest detected log-intensity; substitutions correspond",
      "to DL/2, DL/sqrt(2), and DL on the underlying intensity scale."
    )
  ),
  file.path(output_dir, "GH101_empirical_censoring_threshold.csv"),
  row.names = FALSE
)

parse_audit <- fecal_long %>%
  group_by(outcome_family, outcome) %>%
  summarise(
    n_rows = n(),
    n_numeric_positive = sum(detected, na.rm = TRUE),
    n_censored = sum(censored, na.rm = TRUE),
    n_missing = sum(is.na(raw_value) | trimws(as.character(raw_value)) %in% c("", "NA", "N/A")),
    n_unparsed_nonmissing = sum(unparsed_nonmissing, na.rm = TRUE),
    explicit_dl_values = paste(sort(unique(explicit_dl[!is.na(explicit_dl)])), collapse = ";"),
    configured_technical_dl = first(technical_dl),
    .groups = "drop"
  )

write.csv(
  parse_audit,
  file.path(output_dir, "fecal_detection_limit_parse_audit.csv"),
  row.names = FALSE
)

if (any(fecal_long$unparsed_nonmissing, na.rm = TRUE)) {
  bad <- fecal_long %>%
    filter(unparsed_nonmissing) %>%
    distinct(outcome, raw_value)
  write.csv(
    bad,
    file.path(output_dir, "fecal_unparsed_values.csv"),
    row.names = FALSE
  )
  stop("Unparsed nonmissing values found; see fecal_unparsed_values.csv")
}

missing_dl <- fecal_long %>%
  filter(censored, is.na(row_dl)) %>%
  distinct(outcome)
if (nrow(missing_dl) > 0) {
  write.csv(
    detection_limits,
    file.path(output_dir, "detection_limits_to_complete.csv"),
    row.names = FALSE
  )
  stop(
    "Technical DL is required for censored BDL/BLQ/ND values in: ",
    paste(missing_dl$outcome, collapse = ", "),
    ". Complete detection_limits at the top of the script."
  )
}

if (any(fecal_long$row_dl <= 0, na.rm = TRUE)) {
  stop("All detection limits must be greater than zero for log-scale models.")
}

# Primary crossover data only. Retain participants represented under both HF
# and LF, while retaining every biological replicate within each visit.
crossover_data <- fecal_long %>%
  filter(!is.na(Diet), !is.na(Period), !is.na(Sequence)) %>%
  group_by(outcome, NID) %>%
  filter(n_distinct(Diet[detected | censored]) == 2) %>%
  ungroup() %>%
  mutate(
    # HF is the reference level so the model coefficient is DietLF (LF vs HF).
    Diet = factor(Diet, levels = c("HF", "LF")),
    Period = factor(Period, levels = c("1", "2")),
    Sequence = factor(Sequence, levels = c("L2H", "H2L"))
  )

write.csv(
  crossover_data,
  file.path(output_dir, "fecal_crossover_values_with_censoring_flags.csv"),
  row.names = FALSE
)

censoring_summary <- crossover_data %>%
  group_by(outcome_family, outcome, Diet) %>%
  summarise(
    n_measurements = sum(detected | censored),
    n_participants = n_distinct(NID[detected | censored]),
    n_detected = sum(detected),
    n_censored = sum(censored),
    percent_censored = 100 * n_censored / n_measurements,
    .groups = "drop"
  )
write.csv(
  censoring_summary,
  file.path(output_dir, "fecal_censoring_summary_by_diet.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 3. Model helpers
# -----------------------------------------------------------------------------

fixed_formula <- log_value ~ Diet + Period + Sequence
mixed_formula <- log_value ~ Diet + Period + Sequence + (1 | NID)

extract_effect <- function(fit, engine, method, component, n_obs, n_participants,
                           n_censored, effect_scale, exponentiate = TRUE) {
  if (engine == "lme4") {
    beta <- lme4::fixef(fit)
    variance <- as.matrix(vcov(fit))
  } else if (engine == "GLMMadaptive") {
    beta <- GLMMadaptive::fixef(fit)
    variance <- as.matrix(vcov(fit))
  } else {
    stop("Unknown model engine: ", engine)
  }

  term <- "DietLF"
  if (!term %in% names(beta) || !term %in% rownames(variance)) {
    stop("DietLF coefficient was not estimable.")
  }

  estimate_log <- unname(beta[term])
  std_error <- sqrt(variance[term, term])
  # Linear mixed models (lmerTest): t-test with Satterthwaite df. Other engines
  # (glmer, GLMMadaptive) have no df concept and keep the Wald z-test.
  if (engine == "lme4" && inherits(fit, "lmerModLmerTest")) {
    cf <- coef(summary(fit))
    std_error <- unname(cf[term, "Std. Error"])
    df_term <- unname(cf[term, "df"])
    crit <- qt(0.975, df_term)
    conf_low_log <- estimate_log - crit * std_error
    conf_high_log <- estimate_log + crit * std_error
    p_value <- unname(cf[term, "Pr(>|t|)"])
  } else {
    conf_low_log <- estimate_log - qnorm(0.975) * std_error
    conf_high_log <- estimate_log + qnorm(0.975) * std_error
    p_value <- 2 * pnorm(abs(estimate_log / std_error), lower.tail = FALSE)
  }

  tibble(
    method = method,
    component = component,
    term = term,
    contrast = "LF vs HF",
    effect_scale = effect_scale,
    estimate_log = estimate_log,
    std_error_log = std_error,
    conf_low_log = conf_low_log,
    conf_high_log = conf_high_log,
    estimate = if (exponentiate) exp(estimate_log) else estimate_log,
    conf_low = if (exponentiate) exp(conf_low_log) else conf_low_log,
    conf_high = if (exponentiate) exp(conf_high_log) else conf_high_log,
    p_value = p_value,
    n_observations = n_obs,
    n_participants = n_participants,
    n_censored = n_censored,
    convergence = "converged"
  )
}

failed_result <- function(method, component, data, effect_scale, message) {
  tibble(
    method = method,
    component = component,
    term = "DietLF",
    contrast = "LF vs HF",
    effect_scale = effect_scale,
    estimate_log = NA_real_,
    std_error_log = NA_real_,
    conf_low_log = NA_real_,
    conf_high_log = NA_real_,
    estimate = NA_real_,
    conf_low = NA_real_,
    conf_high = NA_real_,
    p_value = NA_real_,
    n_observations = nrow(data),
    n_participants = n_distinct(data$NID),
    n_censored = sum(data$censored, na.rm = TRUE),
    convergence = message
  )
}

fit_substitution <- function(data, multiplier, label) {
  prelogged <- first(data$outcome) == "GH101_LOG-INT"
  effect_scale <- if (prelogged) {
    "difference_in_log_intensity_LF_minus_HF"
  } else {
    "geometric_mean_ratio_LF_over_HF"
  }
  if (any(data$censored & is.na(data$row_dl), na.rm = TRUE)) {
    return(failed_result(
      label, "substituted_abundance", data,
      effect_scale,
      "Skipped: censored observations have no quantitative detection limit"
    ))
  }

  model_data <- data %>% filter(detected | censored)
  if (prelogged) {
    # If x = log_b(intensity), substitution by DL*k on the underlying scale is
    # x_DL + log_b(k). This avoids logging an already logged measurement.
    model_data <- model_data %>%
      mutate(
        analysis_value = if_else(
          censored,
          row_dl + log(multiplier) / log(GH101_LOG_BASE),
          numeric_value
        ),
        log_value = analysis_value
      )
  } else {
    model_data <- model_data %>%
      mutate(
        analysis_value = if_else(censored, row_dl * multiplier, numeric_value),
        log_value = log(analysis_value)
      )
  }
  model_data <- model_data %>% filter(is.finite(log_value))

  tryCatch({
    fit <- lmerTest::lmer(mixed_formula, data = model_data, REML = TRUE)
    extract_effect(
      fit, "lme4", label, "substituted_abundance",
      nrow(model_data), n_distinct(model_data$NID),
      sum(model_data$censored), effect_scale, exponentiate = !prelogged
    )
  }, error = function(e) {
    failed_result(
      label, "substituted_abundance", model_data,
      effect_scale, conditionMessage(e)
    )
  })
}

fit_detected_only <- function(data) {
  prelogged <- first(data$outcome) == "GH101_LOG-INT"
  positive_data <- data %>%
    filter(detected, if (prelogged) is.finite(numeric_value) else numeric_value > 0) %>%
    mutate(log_value = if (prelogged) numeric_value else log(numeric_value))

  abundance_scale <- if (prelogged) {
    "difference_in_log_intensity_LF_minus_HF"
  } else {
    "geometric_mean_ratio_LF_over_HF"
  }

  abundance_result <- if (
    nrow(positive_data) < 6 || n_distinct(positive_data$Diet) < 2
  ) {
    failed_result(
      "sensitivity_detected_only", "abundance_among_detected", positive_data,
      abundance_scale, "Insufficient detected observations"
    )
  } else {
    tryCatch({
      fit <- lmerTest::lmer(mixed_formula, data = positive_data, REML = TRUE)
      extract_effect(
        fit, "lme4", "sensitivity_detected_only", "abundance_among_detected",
        nrow(positive_data), n_distinct(positive_data$NID),
        0, abundance_scale, exponentiate = !prelogged
      )
    }, error = function(e) {
      failed_result(
        "sensitivity_detected_only", "abundance_among_detected", positive_data,
        abundance_scale, conditionMessage(e)
      )
    })
  }

  abundance_result
}

# Two-part model (reviewer request), run only for outcomes with below-detection
# values: part 1 = probability of detection (logistic mixed model, odds ratio
# LF/HF); part 2 = abundance among detected samples (the detected-only model);
# joint = Wald chi-square (z1^2 + z2^2, 2 df) of the LF-vs-HF effect across both
# parts, treating the parts as independent (p-value only).
fit_two_part <- function(data) {
  det_scale <- "odds_ratio_detection_LF_over_HF"
  detection_data <- data %>%
    filter(detected | censored) %>%
    mutate(detected = as.integer(detected))
  detection_result <- if (n_distinct(detection_data$detected) < 2) {
    failed_result("two_part", "detection_probability", detection_data,
                  det_scale, "Detection status has no variation")
  } else {
    tryCatch({
      fit <- lme4::glmer(
        detected ~ Diet + Period + Sequence + (1 | NID),
        data = detection_data, family = binomial(link = "logit"),
        control = glmerControl(optimizer = "bobyqa")
      )
      extract_effect(
        fit, "lme4", "two_part", "detection_probability",
        nrow(detection_data), n_distinct(detection_data$NID),
        sum(detection_data$censored), det_scale
      )
    }, error = function(e) {
      failed_result("two_part", "detection_probability", detection_data,
                    det_scale, conditionMessage(e))
    })
  }
  abundance_result <- fit_detected_only(data) %>% mutate(method = "two_part")
  z1 <- detection_result$estimate_log / detection_result$std_error_log
  z2 <- abundance_result$estimate_log / abundance_result$std_error_log
  joint_p <- if (all(is.finite(c(z1, z2)))) {
    pchisq(z1^2 + z2^2, df = 2, lower.tail = FALSE)
  } else NA_real_
  joint_result <- failed_result(
    "two_part", "joint_diet_effect_2df", detection_data, "joint_wald_chisq_2df",
    "Not estimable: a component failed"
  ) %>%
    mutate(estimate = if (is.finite(joint_p)) z1^2 + z2^2 else NA_real_,
           p_value = joint_p,
           convergence = if (is.finite(joint_p)) "converged" else convergence)
  bind_rows(detection_result, abundance_result, joint_result)
}

fit_censored <- function(data) {
  prelogged <- first(data$outcome) == "GH101_LOG-INT"
  effect_scale <- if (prelogged) {
    "difference_in_log_intensity_LF_minus_HF"
  } else {
    "geometric_mean_ratio_LF_over_HF"
  }
  if (any(data$censored & is.na(data$row_dl), na.rm = TRUE)) {
    return(failed_result(
      "left_censored_mixed_model", "censored_abundance", data,
      effect_scale,
      "Skipped: censored observations have no quantitative detection limit"
    ))
  }

  model_data <- data %>%
    filter(detected | censored) %>%
    mutate(
      analysis_value = if_else(censored, row_dl, numeric_value),
      log_value = if (prelogged) analysis_value else log(analysis_value),
      censored_indicator = as.integer(censored)
    ) %>%
    filter(is.finite(log_value))

  tryCatch({
    fit <- GLMMadaptive::mixed_model(
      fixed = cbind(log_value, censored_indicator) ~ Diet + Period + Sequence,
      random = ~ 1 | NID,
      data = model_data,
      family = GLMMadaptive::censored.normal()
    )
    extract_effect(
      fit, "GLMMadaptive", "left_censored_mixed_model", "censored_abundance",
      nrow(model_data), n_distinct(model_data$NID),
      sum(model_data$censored), effect_scale, exponentiate = !prelogged
    )
  }, error = function(e) {
    failed_result(
      "left_censored_mixed_model", "censored_abundance", model_data,
      effect_scale, conditionMessage(e)
    )
  })
}

# -----------------------------------------------------------------------------
# 4. Fit all sensitivity analyses and export estimates with 95% CIs
# -----------------------------------------------------------------------------

results <- crossover_data %>%
  group_by(outcome_family, outcome) %>%
  group_split() %>%
  map_dfr(function(data) {
    identifiers <- data %>%
      summarise(
        outcome_family = first(outcome_family),
        outcome = first(outcome)
      )

    bind_rows(
      fit_substitution(data, 0.5, "substitution_DL_over_2"),
      fit_substitution(data, 1 / sqrt(2), "substitution_DL_over_sqrt2"),
      fit_substitution(data, 1, "substitution_DL"),
      fit_detected_only(data),
      if (any(data$censored, na.rm = TRUE)) fit_two_part(data) else NULL,
      fit_censored(data)
    ) %>%
      mutate(
        outcome_family = identifiers$outcome_family,
        outcome = identifiers$outcome,
        .before = 1
      )
  }) %>%
  group_by(outcome_family, method, component) %>%
  mutate(q_value_BH_within_family = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  arrange(outcome_family, outcome, method, component)

write.csv(
  results,
  file.path(output_dir, "fecal_detection_limit_sensitivity_estimates.csv"),
  row.names = FALSE
)

# Compact comparison table focused on effect estimates and confidence limits.
comparison_table <- results %>%
  select(
    outcome_family, outcome, method, component, contrast, effect_scale,
    estimate, conf_low, conf_high, p_value, q_value_BH_within_family,
    n_observations, n_participants, n_censored, convergence
  )
write.csv(
  comparison_table,
  file.path(output_dir, "fecal_detection_limit_method_comparison.csv"),
  row.names = FALSE
)

gh101_sensitivity_table <- comparison_table %>%
  filter(outcome == "GH101_LOG-INT") %>%
  mutate(
    censoring_threshold = gh101_empirical_dl,
    threshold_definition = "lowest detected GH101 log-intensity",
    assumed_log_base_for_substitution = GH101_LOG_BASE
  )
write.csv(
  gh101_sensitivity_table,
  file.path(output_dir, "GH101_detection_limit_sensitivity_estimates.csv"),
  row.names = FALSE
)
write.csv(
  crossover_data %>%
    filter(outcome == "GH101_LOG-INT") %>%
    group_by(NID, Diet) %>%
    summarise(n_measurements = n(), n_detected = sum(detected),
              n_BDL = sum(censored), .groups = "drop"),
  file.path(output_dir, "GH101_donor_diet_coverage.csv"),
  row.names = FALSE
)

message(
  "Fecal detection-limit sensitivity analyses complete: ",
  normalizePath(output_dir)
)

# =============================================================================
# 5. Systemic markers (Table S6, header row 29) and stool metabolites
# =============================================================================
# These datasets contain one value per participant and visit. Their primary
# crossover estimate is therefore obtained from the participant-level LF-HF
# log difference. Sequence is effect-coded so the intercept is the adjusted
# mean dietary contrast rather than the contrast in only one sequence.
# No Tobit model is fitted here. Sensitivity analyses use complete quantified
# pairs and three conventional lower-limit substitutions.

systemic_outcomes <- c(
  "Glucose_mg.dL", "Insulin_mU.L", "Triglycerides_mg.dL",
  "Cholesterol_total_mg.dL", "HDL-C_mg.dL", "LDL-C_mg.dL",
  "Triglyceride-HDL_ratio", "HOMA-IR", "hsCRP_mg.dL", "LPS_pg.mL",
  "Zonulin_ng.mL", "LBP_ng.mL", "IL-12p70_fg.mL", "IFN-gamma_fg.mL",
  "IL-10_fg.mL", "IL-17A_fg.mL", "IL-2_fg.mL", "IL-6_fg.mL",
  "IL-1beta_fg.mL", "TNF-alpha_fg.mL", "IL-4_fg.mL"
)

systemic_limits <- tribble(
  ~outcome,              ~llod, ~ulod,
  "LPS_pg.mL",             9.4, 1000,
  "LBP_ng.mL",             0.8,   50,
  "Zonulin_ng.mL",       0.156,   40,
  "IL-12p70_fg.mL",        187,   NA_real_,
  "IFN-gamma_fg.mL",      10.8,   NA_real_,
  "IL-10_fg.mL",          44.8,   NA_real_,
  "IL-17A_fg.mL",          165,   NA_real_,
  "IL-2_fg.mL",           23.3,   NA_real_,
  "IL-6_fg.mL",           36.4,   NA_real_,
  "IL-1beta_fg.mL",        180,   NA_real_,
  "TNF-alpha_fg.mL",      19.8,   NA_real_,
  "IL-4_fg.mL",           33.8,   NA_real_
)

normalize_visit <- function(x) {
  recode(
    toupper(trimws(as.character(x))),
    REF = "RE", HFD = "HF", HFW = "HW", LFD = "LF", LFW = "LW",
    .default = toupper(trimws(as.character(x)))
  )
}

# Fixed participant colors and crossover-sequence shapes used consistently in
# metabolite PCoAs and participant-level metabolite plots.
id_colors <- c(
  "1"="#f3d0ce", "2"="#f26d6a", "3"="#f5a76b", "4"="#f3d0ce",
  "5"="#f26d6a", "6"="#f5a76b", "7"="#e6e560", "8"="#97996e",
  "9"="#6aa77a", "10"="#e6e560", "11"="#97996e", "12"="#6aa77a",
  "13"="#90d9e4", "14"="#7886bf", "15"="#90d9e4", "16"="#7886bf",
  "17"="#9885be", "18"="#c3b8c7", "19"="#dd82b8", "20"="#9885be",
  "21"="#a3a2a1", "22"="#957a6f", "23"="#c3b8c7", "24"="#dd82b8",
  "25"="#a3a2a1", "26"="#957a6f", "27"="#778482", "28"="#99d27e",
  "29"="#778482", "30"="#99d27e"
)
shape_map <- c("H2L" = 16, "L2H" = 15)

parse_systemic_value <- function(raw_value, llod, ulod) {
  raw <- trimws(as.character(raw_value))
  missing <- is.na(raw) | toupper(raw) %in% c("", "NA", "N/A", "NAN", ".")
  normalized <- str_replace_all(raw, ",", ".")
  explicit_limit <- suppressWarnings(as.numeric(str_match(
    normalized, "^\\s*[<>]\\s*([0-9]+(?:\\.[0-9]+)?(?:[eE][-+]?[0-9]+)?)"
  )[, 2]))
  value <- suppressWarnings(as.numeric(normalized))
  lower_token <- !missing & str_detect(
    str_to_upper(normalized),
    "^\\s*(<|BDL|BLQ|BLOQ|<LOD|<LOQ|ND\\b|NOT DETECTED)"
  )
  upper_token <- !missing & str_detect(str_to_upper(normalized), "^\\s*(>|ULOQ|>ULOQ)")
  row_llod <- ifelse(lower_token & !is.na(explicit_limit), explicit_limit, llod)
  row_ulod <- ifelse(upper_token & !is.na(explicit_limit), explicit_limit, ulod)
  below <- lower_token | (!is.na(value) & !is.na(row_llod) & value < row_llod)
  above <- upper_token | (!is.na(value) & !is.na(row_ulod) & value > row_ulod)
  quantified <- !missing & !below & !above & is.finite(value)
  tibble(
    numeric_value = value, row_llod = row_llod, row_ulod = row_ulod,
    below_llod = below, above_ulod = above, quantified = quantified,
    missing = missing,
    unparsed = !missing & !lower_token & !upper_token & is.na(value)
  )
}

paired_sensitivity <- function(data, family) {
  scenarios <- tribble(
    ~method, ~multiplier,
    "complete_quantified_pairs", NA_real_,
    "substitution_LLOD_over_2", 0.5,
    "substitution_LLOD_over_sqrt2", 1 / sqrt(2),
    "substitution_LLOD", 1
  )

  map_dfr(seq_len(nrow(scenarios)), function(i) {
    method <- scenarios$method[[i]]
    multiplier <- scenarios$multiplier[[i]]

    d <- data
    if (is.na(multiplier)) {
      d <- d %>%
        filter(quantified) %>%
        mutate(analysis_value = numeric_value)
    } else {
      if (any(d$below_llod & is.na(d$row_llod), na.rm = TRUE)) {
        return(tibble(
          outcome = first(data$outcome), outcome_family = family,
          method = method, contrast = "LF vs HF", estimate_log = NA_real_,
          std_error_log = NA_real_, conf_low_log = NA_real_,
          conf_high_log = NA_real_, estimate_ratio = NA_real_,
          conf_low_ratio = NA_real_, conf_high_ratio = NA_real_,
          p_value = NA_real_, n_pairs = 0L,
          n_below_llod = sum(data$below_llod, na.rm = TRUE),
          n_above_ulod = sum(data$above_ulod, na.rm = TRUE),
          status = "Skipped: BDL observations lack a quantitative LLOD"
        ))
      }
      d <- d %>%
        filter(quantified | below_llod | above_ulod) %>%
        mutate(analysis_value = case_when(
          below_llod ~ row_llod * multiplier,
          above_ulod & !is.na(row_ulod) ~ row_ulod,
          TRUE ~ numeric_value
        ))
    }

    paired <- d %>%
      filter(Diet %in% c("HF", "LF"), analysis_value > 0) %>%
      transmute(
        NID, Sequence,
        Diet = factor(Diet, levels = c("HF", "LF")),
        log_value = log(analysis_value)
      ) %>%
      distinct(NID, Diet, .keep_all = TRUE) %>%
      pivot_wider(
        names_from = Diet, values_from = log_value,
        names_expand = TRUE
      ) %>%
      filter(!is.na(HF), !is.na(LF)) %>%
      mutate(
        difference = LF - HF,
        sequence_code = if_else(Sequence == "H2L", 0.5, -0.5)
      )

    if (nrow(paired) < 4 || n_distinct(paired$sequence_code) < 2) {
      return(tibble(
        outcome = first(data$outcome), outcome_family = family,
        method = method, contrast = "LF vs HF", estimate_log = NA_real_,
        std_error_log = NA_real_, conf_low_log = NA_real_,
        conf_high_log = NA_real_, estimate_ratio = NA_real_,
        conf_low_ratio = NA_real_, conf_high_ratio = NA_real_,
        p_value = NA_real_, n_pairs = nrow(paired),
        n_below_llod = sum(data$below_llod, na.rm = TRUE),
        n_above_ulod = sum(data$above_ulod, na.rm = TRUE),
        status = "Insufficient complete pairs or sequence variation"
      ))
    }

    fit <- lm(difference ~ sequence_code, data = paired)
    term <- broom::tidy(fit, conf.int = TRUE) %>% filter(term == "(Intercept)")
    tibble(
      outcome = first(data$outcome), outcome_family = family,
      method = method, contrast = "LF vs HF",
      estimate_log = term$estimate, std_error_log = term$std.error,
      conf_low_log = term$conf.low, conf_high_log = term$conf.high,
      estimate_ratio = exp(term$estimate), conf_low_ratio = exp(term$conf.low),
      conf_high_ratio = exp(term$conf.high), p_value = term$p.value,
      n_pairs = nrow(paired),
      n_below_llod = sum(data$below_llod, na.rm = TRUE),
      n_above_ulod = sum(data$above_ulod, na.rm = TRUE), status = "completed"
    )
  })
}

make_visit_summary <- function(data, domain) {
  visit_stats <- data %>%
    mutate(
      summary_value = case_when(
        below_llod & !is.na(row_llod) ~ row_llod / sqrt(2),
        above_ulod & !is.na(row_ulod) ~ row_ulod,
        quantified ~ numeric_value,
        TRUE ~ NA_real_
      ),
      Visit = factor(Visit, levels = c("RE", "HF", "HW", "LF", "LW"))
    ) %>%
    group_by(outcome, Visit) %>%
    summarise(
      visit_value = if (sum(!is.na(summary_value)) == 0) "NA" else sprintf(
        "%.2f ± %.2f", mean(summary_value, na.rm = TRUE),
        sd(summary_value, na.rm = TRUE)
      ),
      .groups = "drop"
    ) %>%
    pivot_wider(names_from = Visit, values_from = visit_value)

  counts <- data %>%
    group_by(outcome) %>%
    summarise(
      n = sum(quantified | below_llod | above_ulod, na.rm = TRUE),
      BDL = sum(below_llod, na.rm = TRUE),
      Above_ULOD = sum(above_ulod, na.rm = TRUE),
      MAR = sum(missing, na.rm = TRUE),
      LLOD = paste(sort(unique(row_llod[!is.na(row_llod)])), collapse = ";"),
      ULOD = paste(sort(unique(row_ulod[!is.na(row_ulod)])), collapse = ";"),
      .groups = "drop"
    )

  visit_stats %>%
    left_join(counts, by = "outcome") %>%
    mutate(Domain = domain, .before = 1)
}

# ---- 5a. Plasma/serum markers ------------------------------------------------
table_s6 <- read_sheet_table("Table S6", skip = 28)
names(table_s6)[1] <- "NID_VISIT_2"
missing_systemic <- setdiff(c("NID_VISIT_2", systemic_outcomes), names(table_s6))
if (length(missing_systemic) > 0) {
  stop("Missing Table S6 systemic-marker columns: ", paste(missing_systemic, collapse = ", "))
}

systemic_long <- table_s6 %>%
  transmute(
    NID_VISIT_2 = trimws(as.character(NID_VISIT_2)),
    across(all_of(systemic_outcomes), as.character)
  ) %>%
  pivot_longer(all_of(systemic_outcomes), names_to = "outcome", values_to = "raw_value") %>%
  extract(
    NID_VISIT_2, into = c("NID", "Visit_raw"),
    regex = "^([0-9]+)_(REF|RE|HFD|HF|HFW|HW|LFD|LF|LFW|LW)$",
    remove = FALSE
  ) %>%
  filter(!is.na(NID), !is.na(Visit_raw)) %>%
  mutate(
    Visit = normalize_visit(Visit_raw), NID = factor(NID),
    Sequence = case_when(
      str_detect(NID_VISIT_2, "_") & NID %in% levels(fecal_long$NID) ~
        as.character(fecal_long$Sequence[match(as.character(NID), as.character(fecal_long$NID))]),
      TRUE ~ NA_character_
    ),
    Sequence = factor(Sequence, levels = c("L2H", "H2L")),
    Diet = recode(Visit, HF = "HF", LF = "LF", .default = NA_character_)
  ) %>%
  left_join(systemic_limits, by = "outcome") %>%
  mutate(llod = if_else(is.na(llod), NA_real_, llod),
         ulod = if_else(is.na(ulod), NA_real_, ulod))

systemic_parsed <- pmap_dfr(
  systemic_long[c("raw_value", "llod", "ulod")], parse_systemic_value
)
systemic_long <- bind_cols(systemic_long, systemic_parsed)

if (any(systemic_long$unparsed, na.rm = TRUE)) {
  write.csv(
    systemic_long %>% filter(unparsed) %>% distinct(outcome, raw_value),
    file.path(output_dir, "systemic_unparsed_values.csv"), row.names = FALSE
  )
  stop("Unparsed systemic-marker values found; see systemic_unparsed_values.csv")
}

systemic_results <- systemic_long %>%
  filter(Diet %in% c("HF", "LF"), !is.na(Sequence)) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(~ paired_sensitivity(.x, "systemic_markers")) %>%
  group_by(method) %>% mutate(q_value_BH = p.adjust(p_value, method = "BH")) %>%
  ungroup()

systemic_summary <- make_visit_summary(systemic_long, "Plasma/serum")
write.csv(systemic_results, file.path(output_dir, "systemic_marker_sensitivity_estimates.csv"), row.names = FALSE)
write.csv(systemic_summary, file.path(output_dir, "systemic_marker_visit_summary.csv"), row.names = FALSE)

# ---- Systemic-marker spaghetti figures and visit statistics -----------------
systemic_plot_map <- tribble(
  ~outcome, ~display, ~domain, ~panel_row,
  "Glucose_mg.dL", "Glucose (mg/dL)", "Serum", 1,
  "Insulin_mU.L", "Insulin (mU/L)", "Serum", 2,
  "Triglycerides_mg.dL", "Triglycerides (mg/dL)", "Serum", 3,
  "HDL-C_mg.dL", "HDL-C (mg/dL)", "Serum", 4,
  "LDL-C_mg.dL", "LDL-C (mg/dL)", "Serum", 5,
  "hsCRP_mg.dL", "hs-CRP (mg/L)", "Serum", 6,
  "LPS_pg.mL", "LPS (pg/mL)", "Serum", 7,
  "LBP_ng.mL", "LBP (ng/mL)", "Serum", 8,
  "Zonulin_ng.mL", "Zonulin (ng/mL)", "Serum", 9,
  "IFN-gamma_fg.mL", "IFNγ (fg/mL)", "Plasma", 1,
  "IL-12p70_fg.mL", "IL-12p70 (fg/mL)", "Plasma", 2,
  "IL-10_fg.mL", "IL-10 (fg/mL)", "Plasma", 3,
  "IL-17A_fg.mL", "IL-17A (fg/mL)", "Plasma", 4,
  "IL-2_fg.mL", "IL-2 (fg/mL)", "Plasma", 5,
  "IL-6_fg.mL", "IL-6 (fg/mL)", "Plasma", 6,
  "TNF-alpha_fg.mL", "TNF-α (fg/mL)", "Plasma", 7,
  "IL-4_fg.mL", "IL-4 (fg/mL)", "Plasma", 8,
  "IL-1beta_fg.mL", "IL-1β (fg/mL)", "Plasma", 9
)
panel_levels <- systemic_plot_map %>%
  arrange(panel_row, factor(domain, levels = c("Serum", "Plasma"))) %>% pull(display)

systemic_plot_data <- systemic_long %>%
  semi_join(systemic_plot_map, by = "outcome") %>%
  mutate(
    plot_value = case_when(
      below_llod & !is.na(row_llod) ~ row_llod / sqrt(2),
      above_ulod & !is.na(row_ulod) ~ row_ulod,
      quantified ~ numeric_value,
      TRUE ~ NA_real_
    ),
    Visit = factor(Visit, levels = c("RE", "HF", "HW", "LF", "LW"))
  ) %>%
  left_join(systemic_plot_map, by = "outcome") %>%
  mutate(display = factor(display, levels = panel_levels))

systemic_visit_tests <- systemic_plot_data %>%
  filter(!is.na(plot_value), plot_value > 0, Visit %in% c("RE", "HF", "LF")) %>%
  group_by(outcome) %>%
  group_modify(~ {
    d <- .x %>%
      mutate(log_value = log(plot_value),
             Visit3 = factor(as.character(Visit), levels = c("RE", "HF", "LF")))
    tryCatch({
      fit <- lmerTest::lmer(log_value ~ Visit3 + Sequence + (1 | NID), data = d, REML = TRUE)
      em <- emmeans::emmeans(fit, ~ Visit3, lmer.df = "satterthwaite")
      as.data.frame(emmeans::contrast(
        em,
        method = list(
          "LF - HF" = c(0, -1, 1),
          "HF - RE" = c(-1, 1, 0),
          "LF - RE" = c(-1, 0, 1)
        ), adjust = "none"
      )) %>% transmute(contrast, estimate_log = estimate, SE, df,
                       statistic = t.ratio, p_value = p.value,
                       n_participants = n_distinct(d$NID))
    }, error = function(e) {
      tibble(contrast = c("LF - HF", "HF - RE", "LF - RE"),
             estimate_log = NA_real_, SE = NA_real_, df = NA_real_,
             statistic = NA_real_, p_value = NA_real_,
             n_participants = n_distinct(d$NID))
    })
  }) %>% ungroup() %>%
  group_by(contrast) %>% mutate(q_value_BH = p.adjust(p_value, method = "BH")) %>%
  ungroup()
write.csv(systemic_visit_tests, file.path(output_dir, "systemic_marker_visit_tests.csv"), row.names = FALSE)

# Exact LF-HF crossover model used for the nominal p<0.1 selection and a
# leave-one-participant-out influence analysis.
fit_systemic_hf_lf <- function(d) {
  z <- d %>%
    filter(Visit %in% c("HF", "LF"), !is.na(plot_value), plot_value > 0,
           !is.na(Sequence)) %>%
    mutate(
      Diet2 = factor(as.character(Visit), levels = c("HF", "LF")),
      Period2 = case_when(
        Sequence == "H2L" & Diet2 == "HF" ~ "1",
        Sequence == "H2L" & Diet2 == "LF" ~ "2",
        Sequence == "L2H" & Diet2 == "LF" ~ "1",
        Sequence == "L2H" & Diet2 == "HF" ~ "2",
        TRUE ~ NA_character_
      ),
      Period2 = factor(Period2, levels = c("1", "2")),
      log_value = log(plot_value)
    )
  if (nrow(z) < 6 || n_distinct(z$Diet2) < 2 || n_distinct(z$NID) < 3) {
    return(tibble(estimate_log_LF_over_HF = NA_real_, standard_error = NA_real_,
                  df = NA_real_, p_value = NA_real_, n_participants = n_distinct(z$NID),
                  status = "insufficient_data"))
  }
  tryCatch({
    fit <- lmerTest::lmer(
      log_value ~ Diet2 + Period2 + Sequence + (1 | NID), data = z, REML = TRUE
    )
    coefs <- as.data.frame(summary(fit)$coefficients)
    tibble(
      estimate_log_LF_over_HF = coefs["Diet2LF", "Estimate"],
      standard_error = coefs["Diet2LF", "Std. Error"],
      df = coefs["Diet2LF", "df"],
      p_value = coefs["Diet2LF", "Pr(>|t|)"],
      n_participants = n_distinct(z$NID),
      status = if_else(lme4::isSingular(fit), "completed_singular", "completed")
    )
  }, error = function(e) {
    tibble(estimate_log_LF_over_HF = NA_real_, standard_error = NA_real_,
           df = NA_real_, p_value = NA_real_, n_participants = n_distinct(z$NID),
           status = paste0("failed: ", conditionMessage(e)))
  })
}

systemic_hf_lf_results <- systemic_plot_data %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(~ fit_systemic_hf_lf(.x) %>% mutate(outcome = first(.x$outcome), .before = 1)) %>%
  mutate(BH_adjusted_p = p.adjust(p_value, method = "BH"))

systemic_hf_lf_loo <- systemic_plot_data %>%
  filter(Visit %in% c("HF", "LF"), !is.na(plot_value), plot_value > 0) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(function(d) {
    map_dfr(unique(as.character(d$NID)), function(id_drop) {
      fit_systemic_hf_lf(filter(d, as.character(NID) != id_drop)) %>%
        mutate(outcome = first(d$outcome), omitted_NID = id_drop, .before = 1)
    })
  })

systemic_hf_lf_loo_summary <- systemic_hf_lf_loo %>%
  group_by(outcome) %>%
  summarise(
    min_leave_one_out_p = if_else(any(is.finite(p_value)), min(p_value, na.rm = TRUE), NA_real_),
    max_leave_one_out_p = if_else(any(is.finite(p_value)), max(p_value, na.rm = TRUE), NA_real_),
    min_leave_one_out_effect = if_else(any(is.finite(estimate_log_LF_over_HF)),
                                       min(estimate_log_LF_over_HF, na.rm = TRUE), NA_real_),
    max_leave_one_out_effect = if_else(any(is.finite(estimate_log_LF_over_HF)),
                                       max(estimate_log_LF_over_HF, na.rm = TRUE), NA_real_),
    n_omissions_p_below_0.1 = sum(p_value < 0.1, na.rm = TRUE),
    n_successful_omissions = sum(is.finite(p_value)),
    influential_NID = if_else(
      any(is.finite(p_value)),
      omitted_NID[which.max(replace(p_value, !is.finite(p_value), -Inf))],
      NA_character_
    ),
    robust_p_below_0.1 = all(p_value < 0.1, na.rm = TRUE) && any(is.finite(p_value)),
    effect_direction_consistent = all(estimate_log_LF_over_HF >= 0, na.rm = TRUE) ||
      all(estimate_log_LF_over_HF <= 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(systemic_hf_lf_results, by = "outcome")
write.csv(systemic_hf_lf_results,
          file.path(output_dir, "systemic_marker_LF_HF_crossover_results.csv"), row.names = FALSE)
write.csv(systemic_hf_lf_loo,
          file.path(output_dir, "systemic_marker_LF_HF_leave_one_out.csv"), row.names = FALSE)
write.csv(systemic_hf_lf_loo_summary,
          file.path(output_dir, "systemic_marker_LF_HF_leave_one_out_summary.csv"), row.names = FALSE)

systemic_actual_annotations <- systemic_plot_data %>%
  group_by(outcome, display) %>%
  summarise(y = max(plot_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(systemic_hf_lf_loo_summary, by = "outcome") %>%
  mutate(label = sprintf(
    "LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g",
    p_value, BH_adjusted_p, max_leave_one_out_p
  ))

make_systemic_actual_plot <- function(data, annotations, title, ncol = 3, nrow = 4, page = 1) {
  ggplot(data, aes(Visit, plot_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25", linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 2.2) +
    geom_text(data = annotations, aes(x = 3, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.15, size = 3.6) +
    ggforce::facet_wrap_paginate(
      ~ display, ncol = ncol, nrow = nrow, page = page,
      scales = "free_y", drop = FALSE
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.38))) +
    coord_cartesian(clip = "off") + theme_classic(base_size = 20) +
    scale_color_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Measured value", title = title) +
    theme(legend.position = "none", plot.title = element_text(size = 14), axis.title = element_text(size = 14), strip.text = element_text(size = 12),
          axis.text.x = element_text(size = 10), axis.text.y = element_text(size = 10),
          plot.margin = margin(4, 8, 4, 4, unit = "mm"))
}

build_systemic_actual <- function(page) make_systemic_actual_plot(
  systemic_plot_data %>% filter(!is.na(plot_value)),
  systemic_actual_annotations,
  "Serum and plasma markers across study visits", page = page
)
save_paged_plot(file.path(output_dir, "systemic_markers_actual_values_A4.pdf"),
       build_systemic_actual, n_panels = n_distinct(systemic_plot_data$display), per_page = 12, width = 8.27, height = 11.69)

# Relative values use each participant's available RE/HW/LW average as the
# stable reference. A baseline average is required; missing components are not
# imputed, and n_baseline records how many of the three visits contributed.
systemic_relative <- systemic_plot_data %>%
  group_by(outcome, NID) %>%
  mutate(
    reference_average = mean(plot_value[Visit %in% c("RE", "HW", "LW")], na.rm = TRUE),
    n_baseline = sum(!is.na(plot_value[Visit %in% c("RE", "HW", "LW")])),
    percent_from_reference_average = 100 * (plot_value / reference_average - 1)
  ) %>%
  ungroup() %>%
  filter(n_baseline > 0, is.finite(percent_from_reference_average))

# Plot only the synthesized R/W reference followed by HF and LF. RE, HW and LW
# remain separate in the actual-value figure above.
systemic_relative_plot_data <- bind_rows(
  systemic_relative %>% filter(Visit %in% c("HF", "LF")) %>%
    mutate(RelativeVisit = as.character(Visit)),
  systemic_relative %>%
    group_by(outcome, NID) %>%
    summarise(
      Sequence = first(Sequence), display = first(display), domain = first(domain),
      panel_row = first(panel_row), reference_average = first(reference_average),
      n_baseline = first(n_baseline), percent_from_reference_average = 0,
      RelativeVisit = "R/W", .groups = "drop"
    )
) %>%
  mutate(RelativeVisit = factor(RelativeVisit, levels = c("R/W", "HF", "LF")))

# R/W vs HF and R/W vs LF: repeated-measures linear mixed model on log
# values with R/W, HF and LF as within-participant conditions:
#   log_value ~ Condition + Period2 + Sequence + (1 | NID)   (REML, Satterthwaite)
# R/W = mean of the participant's RE/HW/LW visit values (no imputation).
# Period2 is 1 for the second intervention period (HF in L2H, LF in H2L), else
# 0, so the contrasts are period-adjusted. LF vs HF is NOT reported here: it comes
# from the primary crossover model (HF and LF visits only). Contrasts come from
# emmeans (unadjusted); BH is applied once across ALL markers x both contrasts in
# the dataset passed in (one family; see multiple_comparison_families.csv).
# Estimates are log ratios (fold_change = exp(estimate_log)).
rw_visit_tests <- function(plot_data) {
  contrast_names <- c("HF vs R/W average", "LF vs R/W average")
  plot_data %>%
    filter(!is.na(Sequence)) %>%
    group_by(outcome) %>%
    group_modify(~ {
      d <- .x
      na_result <- function(n) {
        tibble(contrast = contrast_names, estimate_log = NA_real_,
               fold_change = NA_real_, SE = NA_real_, df = NA_real_,
               p_value = NA_real_, n_participants = n)
      }
      rw <- d %>%
        filter(as.character(Visit) %in% c("RE", "HW", "LW")) %>%
        group_by(NID, Sequence) %>%
        summarise(value = mean(plot_value, na.rm = TRUE), .groups = "drop") %>%
        mutate(Cond = "R/W")
      diet <- d %>%
        filter(as.character(Visit) %in% c("HF", "LF")) %>%
        transmute(NID, Sequence, value = plot_value, Cond = as.character(Visit))
      m <- bind_rows(rw, diet) %>%
        filter(is.finite(value), value > 0) %>%
        mutate(
          Cond = factor(Cond, levels = c("R/W", "HF", "LF")),
          Period2 = as.numeric(
            (Sequence == "H2L" & Cond == "LF") | (Sequence == "L2H" & Cond == "HF")
          ),
          log_value = log(value)
        )
      if (nrow(m) < 6 || n_distinct(m$Cond) < 3 || n_distinct(m$NID) < 4 ||
          n_distinct(m$Sequence) < 2) {
        return(na_result(n_distinct(m$NID)))
      }
      tryCatch({
        fit <- lmerTest::lmer(
          log_value ~ Cond + Period2 + Sequence + (1 | NID),
          data = m, REML = TRUE
        )
        em <- emmeans::emmeans(fit, ~ Cond, lmer.df = "satterthwaite")
        ct <- as.data.frame(emmeans::contrast(
          em,
          method = list(
            "HF vs R/W average" = c(-1, 1, 0),
            "LF vs R/W average" = c(-1, 0, 1)
          ),
          adjust = "none"
        ))
        tibble(contrast = as.character(ct$contrast), estimate_log = ct$estimate,
               fold_change = exp(ct$estimate), SE = ct$SE, df = ct$df,
               p_value = ct$p.value, n_participants = n_distinct(m$NID))
      }, error = function(e) na_result(n_distinct(m$NID)))
    }) %>%
    ungroup() %>%
    mutate(q_value_BH = p.adjust(p_value, method = "BH")) %>%
    ungroup()
}

systemic_relative_tests <- rw_visit_tests(systemic_plot_data)
write.csv(systemic_relative_tests,
          file.path(output_dir, "systemic_marker_relative_tests.csv"), row.names = FALSE)

systemic_relative_annotations <- systemic_relative_plot_data %>%
  group_by(outcome, display) %>%
  summarise(y = max(percent_from_reference_average, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    systemic_relative_tests %>%
      mutate(
        short_contrast = recode(
          contrast,
          "HF vs R/W average" = "HF-R/W",
          "LF vs R/W average" = "LF-R/W",
          "LF - HF" = "LF-HF"
        ),
        line = sprintf("%s p=%.2g q=%.2g", short_contrast, p_value, q_value_BH)
      ) %>%
      group_by(outcome) %>% summarise(label = paste(line, collapse = "\n"), .groups = "drop"),
    by = "outcome"
  )

make_systemic_relative_plot <- function(data, annotations, title, ncol = 3, nrow = 4, page = 1) {
  ggplot(data, aes(RelativeVisit, percent_from_reference_average, group = NID)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = RelativeVisit), width = 0.5, fill = NA, colour = "grey25", linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 2.2) +
    geom_text(data = annotations, aes(x = 2, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.15, size = 2.7) +
    ggforce::facet_wrap_paginate(
      ~ display, ncol = ncol, nrow = nrow, page = page,
      scales = "free_y", drop = FALSE
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.55))) +
    coord_cartesian(clip = "off") + theme_classic(base_size = 20) +
    scale_color_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "% change from RE/HW/LW average", title = title) +
    theme(legend.position = "none", plot.title = element_text(size = 14), axis.title = element_text(size = 14), strip.text = element_text(size = 9.6),
          axis.text.x = element_text(size = 9), axis.text.y = element_text(size = 9),
          plot.margin = margin(4, 8, 4, 4, unit = "mm"))
}

build_systemic_relative <- function(page) make_systemic_relative_plot(
  systemic_relative_plot_data, systemic_relative_annotations,
  "Serum and plasma markers relative to each participant's RE/HW/LW average", page = page
)
save_paged_plot(file.path(output_dir, "systemic_markers_relative_values_A4.pdf"),
       build_systemic_relative, n_panels = n_distinct(systemic_relative_plot_data$display), per_page = 12, width = 8.27, height = 11.69)

# ---- Extra Table S7 stool measures: BSS, READS, predicted load 1 and 2 -------
# Parsed at sample level (no detection limits; technical NA stays missing).
# They join calprotectin and LCN2 in the stool spaghetti plots and tests below,
# and BSS and READS also enter the correlation heatmaps (predicted load already
# does). BSS is an ordinal 1-7 scale: the main results analyse visit-averaged scores
# on the log scale like the others, and an ordinal mixed-model sensitivity analysis
# (ordinal::clmm on individual sample scores) is added to the stool-marker results.
s7_extra_outcomes <- c("BSS", "PREDICTED_LOAD_1", "PREDICTED_LOAD_2", "READS")
missing_s7_extra <- setdiff(s7_extra_outcomes, names(table_s7))
if (length(missing_s7_extra) > 0L) {
  stop("Table S7 lacks columns: ", paste(missing_s7_extra, collapse = ", "))
}
s7_extra_long <- table_s7 %>%
  transmute(
    SampleID = trimws(as.character(NID_VISIT_DAY)),
    across(all_of(s7_extra_outcomes), as.character)
  ) %>%
  pivot_longer(all_of(s7_extra_outcomes),
               names_to = "outcome", values_to = "raw_value") %>%
  extract(
    SampleID, into = c("NID", "VISITCODE", "DAY"),
    regex = "^([0-9]+)_(REF|HFD|HFW|LFD|LFW)_([0-9]+)$", remove = FALSE
  ) %>%
  filter(!is.na(NID), !is.na(VISITCODE)) %>%
  mutate(
    NID = factor(NID),
    numeric_value = suppressWarnings(as.numeric(
      str_replace_all(trimws(raw_value), ",", ".")
    )),
    detected = is.finite(numeric_value) & numeric_value > 0,
    censored = FALSE,
    row_dl = NA_real_
  ) %>%
  select(NID, VISITCODE, outcome, numeric_value, detected, censored, row_dl)

# ---- 5a-ii. Stool markers (calprotectin, LCN2, BSS, READS, predicted load) ---
# Same design as the serum/plasma figures above. Biological replicate samples
# within a visit are averaged to one participant-visit value (linear scale);
# BDL samples enter at DL/sqrt(2) for display only. The LF-HF p-value comes
# from the HF/LF crossover mixed model (fit_systemic_hf_lf) on those visit
# values, with leave-one-participant-out max p.
fecal_marker_map <- tribble(
  ~outcome,                 ~display,                          ~domain, ~panel_row,
  "STL_CALPROTECTIN_UG.G",  "Calprotectin (ug/g)",             "Stool", 1,
  "STL_LCN2_UG.G",          "LCN2 (ug/g)",                     "Stool", 2,
  "BSS",                    "Bristol stool scale",             "Stool", 3,
  "READS",                  "Sequencing reads",                "Stool", 4,
  "PREDICTED_LOAD_1",       "Predicted microbial load 1",      "Stool", 5,
  "PREDICTED_LOAD_2",       "Predicted microbial load 2",      "Stool", 6
)
fecal_participant_sequence <- fecal_long %>%
  filter(!is.na(Sequence)) %>%
  group_by(NID) %>%
  summarise(Sequence_nid = as.character(first(Sequence)), .groups = "drop")

fecal_plot_data <- bind_rows(
  fecal_long %>% select(NID, VISITCODE, outcome, numeric_value, detected, censored, row_dl),
  s7_extra_long
) %>%
  semi_join(fecal_marker_map, by = "outcome") %>%
  mutate(
    Visit = normalize_visit(VISITCODE),
    sample_value = case_when(
      censored & !is.na(row_dl) ~ row_dl / sqrt(2),
      detected ~ numeric_value,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(Visit %in% c("RE", "HF", "HW", "LF", "LW"), is.finite(sample_value)) %>%
  left_join(fecal_participant_sequence, by = "NID") %>%
  mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L"))) %>%
  group_by(outcome, NID, Sequence, Visit) %>%
  summarise(
    plot_value = mean(sample_value), n_samples = n(),
    n_BDL = sum(censored), .groups = "drop"
  ) %>%
  left_join(fecal_marker_map, by = "outcome") %>%
  mutate(
    display = factor(display, levels = fecal_marker_map$display),
    Visit = factor(Visit, levels = c("RE", "HF", "HW", "LF", "LW"))
  )
write.csv(fecal_plot_data,
          file.path(output_dir, "stool_markers_participant_visit_values.csv"),
          row.names = FALSE)

fecal_hf_lf_results <- fecal_plot_data %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(~ fit_systemic_hf_lf(.x) %>% mutate(outcome = first(.x$outcome), .before = 1)) %>%
  mutate(BH_adjusted_p = p.adjust(p_value, method = "BH"))

# ---- BSS: ordinal sensitivity model (cumulative link mixed model) --------------
# BSS is an ordinal 1-7 scale. The main BSS results above treat visit-averaged
# scores as continuous on the log scale; this sensitivity analysis uses the
# individual sample scores at the HF and LF visits without assuming equal spacing:
#   BSS (ordered) ~ Diet + Period + Sequence + (1 | NID)   (ordinal::clmm, logit)
# The Diet effect is a cumulative odds ratio (LF vs HF): OR > 1 means higher odds
# of a higher (looser) BSS category on LF. Wald z-test; proportional odds assumed.
bss_ordinal_data <- s7_extra_long %>%
  filter(outcome == "BSS", VISITCODE %in% c("HFD", "LFD"), is.finite(numeric_value)) %>%
  mutate(NID = as.character(NID),
         Diet = factor(if_else(VISITCODE == "HFD", "HF", "LF"), levels = c("HF", "LF"))) %>%
  left_join(fecal_participant_sequence %>% mutate(NID = as.character(NID)), by = "NID") %>%
  mutate(
    Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
    Period = factor(case_when(
      Sequence == "H2L" & Diet == "HF" ~ "1", Sequence == "H2L" & Diet == "LF" ~ "2",
      Sequence == "L2H" & Diet == "LF" ~ "1", Sequence == "L2H" & Diet == "HF" ~ "2"
    ), levels = c("1", "2")),
    BSS_ord = factor(numeric_value, levels = sort(unique(numeric_value)), ordered = TRUE)
  ) %>%
  filter(!is.na(Sequence), !is.na(Period))
bss_ordinal_result <- tibble(
  outcome = "BSS", bss_ordinal_odds_ratio_LF_over_HF = NA_real_,
  bss_ordinal_OR_conf_low = NA_real_, bss_ordinal_OR_conf_high = NA_real_,
  bss_ordinal_p = NA_real_, bss_ordinal_n_samples = nrow(bss_ordinal_data),
  bss_ordinal_n_participants = n_distinct(bss_ordinal_data$NID),
  bss_ordinal_n_categories = n_distinct(bss_ordinal_data$BSS_ord),
  bss_ordinal_status = "insufficient_data"
)
if (requireNamespace("ordinal", quietly = TRUE) && nrow(bss_ordinal_data) >= 20 &&
    n_distinct(bss_ordinal_data$BSS_ord) >= 3 && n_distinct(bss_ordinal_data$NID) >= 5) {
  bss_ordinal_result <- tryCatch({
    fit <- ordinal::clmm(BSS_ord ~ Diet + Period + Sequence + (1 | NID),
                         data = droplevels(bss_ordinal_data), link = "logit", Hess = TRUE)
    cf <- coef(summary(fit))["DietLF", ]
    est <- unname(cf["Estimate"]); se <- unname(cf["Std. Error"])
    bss_ordinal_result %>% mutate(
      bss_ordinal_odds_ratio_LF_over_HF = exp(est),
      bss_ordinal_OR_conf_low = exp(est - qnorm(0.975) * se),
      bss_ordinal_OR_conf_high = exp(est + qnorm(0.975) * se),
      bss_ordinal_p = unname(cf["Pr(>|z|)"]), bss_ordinal_status = "completed"
    )
  }, error = function(e) {
    bss_ordinal_result %>% mutate(bss_ordinal_status = paste0("failed: ", conditionMessage(e)))
  })
} else if (!requireNamespace("ordinal", quietly = TRUE)) {
  bss_ordinal_result$bss_ordinal_status <- "package 'ordinal' not installed"
}
fecal_hf_lf_results <- fecal_hf_lf_results %>%
  left_join(bss_ordinal_result, by = "outcome")
fecal_hf_lf_loo <- fecal_plot_data %>%
  filter(Visit %in% c("HF", "LF")) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(function(d) {
    map_dfr(unique(as.character(d$NID)), function(id_drop) {
      fit_systemic_hf_lf(filter(d, as.character(NID) != id_drop)) %>%
        mutate(outcome = first(d$outcome), omitted_NID = id_drop, .before = 1)
    })
  })
fecal_hf_lf_loo_summary <- fecal_hf_lf_loo %>%
  group_by(outcome) %>%
  summarise(
    max_leave_one_out_p = if (any(is.finite(p_value))) max(p_value, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )
write.csv(fecal_hf_lf_results,
          file.path(output_dir, "stool_markers_LF_HF_crossover_results.csv"),
          row.names = FALSE)
write.csv(fecal_hf_lf_loo,
          file.path(output_dir, "stool_markers_LF_HF_leave_one_out.csv"),
          row.names = FALSE)

fecal_actual_annotations <- fecal_plot_data %>%
  group_by(outcome, display) %>%
  summarise(y = max(plot_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(fecal_hf_lf_results, by = "outcome") %>%
  left_join(fecal_hf_lf_loo_summary, by = "outcome") %>%
  mutate(label = sprintf(
    "LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g",
    p_value, BH_adjusted_p, max_leave_one_out_p
  ))

p_fecal_actual <- make_systemic_actual_plot(
  fecal_plot_data, fecal_actual_annotations,
  "Stool markers across study visits", ncol = 3, nrow = 2
)
safe_ggsave(file.path(output_dir, "stool_markers_actual_values.pdf"),
       p_fecal_actual, width = 9, height = 6)

# Relative values: percent change from each participant's RE/HW/LW average.
fecal_relative <- fecal_plot_data %>%
  group_by(outcome, NID) %>%
  mutate(
    reference_average = mean(plot_value[Visit %in% c("RE", "HW", "LW")], na.rm = TRUE),
    n_baseline = sum(!is.na(plot_value[Visit %in% c("RE", "HW", "LW")])),
    percent_from_reference_average = 100 * (plot_value / reference_average - 1)
  ) %>%
  ungroup() %>%
  filter(n_baseline > 0, is.finite(percent_from_reference_average))

fecal_relative_plot_data <- bind_rows(
  fecal_relative %>% filter(Visit %in% c("HF", "LF")) %>%
    mutate(RelativeVisit = as.character(Visit)),
  fecal_relative %>%
    group_by(outcome, NID) %>%
    summarise(
      Sequence = first(Sequence), display = first(display), domain = first(domain),
      panel_row = first(panel_row), reference_average = first(reference_average),
      n_baseline = first(n_baseline), percent_from_reference_average = 0,
      RelativeVisit = "R/W", .groups = "drop"
    )
) %>%
  mutate(RelativeVisit = factor(RelativeVisit, levels = c("R/W", "HF", "LF")))

fecal_relative_tests <- rw_visit_tests(fecal_plot_data)
write.csv(fecal_relative_tests,
          file.path(output_dir, "stool_markers_relative_tests.csv"), row.names = FALSE)

fecal_relative_annotations <- fecal_relative_plot_data %>%
  group_by(outcome, display) %>%
  summarise(y = max(percent_from_reference_average, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    fecal_relative_tests %>%
      mutate(
        short_contrast = recode(
          contrast,
          "HF vs R/W average" = "HF-R/W",
          "LF vs R/W average" = "LF-R/W",
          "LF - HF" = "LF-HF"
        ),
        line = sprintf("%s p=%.2g q=%.2g", short_contrast, p_value, q_value_BH)
      ) %>%
      group_by(outcome) %>% summarise(label = paste(line, collapse = "\n"), .groups = "drop"),
    by = "outcome"
  )

p_fecal_relative <- make_systemic_relative_plot(
  fecal_relative_plot_data, fecal_relative_annotations,
  "Stool markers relative to each participant's RE/HW/LW average",
  ncol = 3, nrow = 2
)
safe_ggsave(file.path(output_dir, "stool_markers_relative_values.pdf"),
       p_fecal_relative, width = 9, height = 6)

# ---- 5a-iii. Glycan-targeting enzyme activities (Table S12) ------------------
# Spaghetti plots (R/W, HF, LF; participant colour = ID, shape = sequence,
# black line = cohort average) and a summary of the average log2(LF/HF) and the
# percentage of the cohort with higher activity on HF or on LF. Replicates
# within a visit are averaged; R/W is the mean of each participant's RE/HW/LW
# visit means. No imputation is used (enzyme DLs are not configured).
enzyme_marker_map <- tribble(
  ~outcome,           ~display,
  "GLU_nKat_per_mg",  "β-Glucosidase (nkat/mg)",
  "GAL_nKat_per_mg",  "α-Galactosidase (nkat/mg)",
  "FUC_nKat_per_mg",  "α-L-Fucosidase (nkat/mg)",
  "NAG_nKat_per_mg",  "β-N-Acetylglucosaminidase (nkat/mg)",
  "SULF_nKat_per_g",  "Sulfatase (nkat/g)",
  "GGN_nKat_per_mg",  "endo-α-N-Acetylgalactosaminidase (nkat/mg)"
) %>% mutate(domain = "Enzyme", panel_row = row_number())

enzyme_plot_data <- fecal_long %>%
  semi_join(enzyme_marker_map, by = "outcome") %>%
  mutate(
    Visit = normalize_visit(VISITCODE),
    sample_value = case_when(
      detected ~ numeric_value,
      censored & !is.na(row_dl) ~ row_dl / sqrt(2),
      TRUE ~ NA_real_
    )
  ) %>%
  filter(Visit %in% c("RE", "HF", "HW", "LF", "LW"), is.finite(sample_value)) %>%
  left_join(fecal_participant_sequence, by = "NID") %>%
  mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L"))) %>%
  group_by(outcome, NID, Sequence, Visit) %>%
  summarise(plot_value = mean(sample_value), n_samples = n(),
            n_BDL = sum(censored), .groups = "drop") %>%
  left_join(enzyme_marker_map, by = "outcome") %>%
  mutate(
    display = factor(display, levels = enzyme_marker_map$display),
    Visit = factor(Visit, levels = c("RE", "HF", "HW", "LF", "LW"))
  )
write.csv(enzyme_plot_data,
          file.path(output_dir, "enzyme_activity_participant_visit_values.csv"),
          row.names = FALSE)

# Crossover mixed-model LF vs HF (same model as the other markers).
enzyme_hf_lf_results <- enzyme_plot_data %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(~ fit_systemic_hf_lf(.x) %>% mutate(outcome = first(.x$outcome), .before = 1)) %>%
  mutate(BH_adjusted_p = p.adjust(p_value, method = "BH"))

# Leave-one-participant-out (each pass drops ALL data from one participant) for
# the crossover mixed model; summarised into loo_* columns of the summary below.
enzyme_loo_summary <- enzyme_plot_data %>%
  filter(Visit %in% c("HF", "LF")) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(function(d) {
    loo <- map_dfr(unique(as.character(d$NID)), function(id_drop) {
      fit_systemic_hf_lf(filter(d, as.character(NID) != id_drop)) %>%
        mutate(omitted_NID = id_drop)
    })
    ok <- is.finite(loo$p_value)
    tibble(
      outcome = first(d$outcome),
      loo_n_omissions = nrow(loo),
      loo_n_successful = sum(ok),
      loo_min_p = if (any(ok)) min(loo$p_value[ok]) else NA_real_,
      loo_max_p = if (any(ok)) max(loo$p_value[ok]) else NA_real_,
      loo_min_estimate_log_LF_over_HF =
        if (any(ok)) min(loo$estimate_log_LF_over_HF[ok]) else NA_real_,
      loo_max_estimate_log_LF_over_HF =
        if (any(ok)) max(loo$estimate_log_LF_over_HF[ok]) else NA_real_,
      loo_n_omissions_p_below_0.05 = sum(loo$p_value < 0.05, na.rm = TRUE),
      loo_influential_NID = if (any(ok)) {
        loo$omitted_NID[which.max(replace(loo$p_value, !ok, -Inf))]
      } else NA_character_,
      loo_direction_consistent = any(ok) &&
        (all(loo$estimate_log_LF_over_HF[ok] >= 0) || all(loo$estimate_log_LF_over_HF[ok] <= 0)),
      loo_robust_p_below_0.05 = any(ok) && all(loo$p_value[ok] < 0.05)
    )
  })

# Summary as in the manuscript panel: average log2(LF/HF) and the percentage of
# participants (with both HF and LF values) higher on HF or higher on LF.
enzyme_summary <- enzyme_plot_data %>%
  filter(Visit %in% c("HF", "LF"), plot_value > 0) %>%
  select(outcome, display, NID, Visit, plot_value) %>%
  mutate(Visit = as.character(Visit)) %>%
  pivot_wider(names_from = Visit, values_from = plot_value) %>%
  filter(is.finite(HF), is.finite(LF)) %>%
  group_by(outcome, display) %>%
  summarise(
    n_participants = n(),
    avg_log2_LF_over_HF = mean(log2(LF / HF)),
    fold_change_LF_over_HF_geometric_mean = 2^avg_log2_LF_over_HF,
    n_higher_on_HF = sum(HF > LF),
    n_higher_on_LF = sum(LF > HF),
    n_equal = sum(LF == HF),
    percent_higher_on_HF = 100 * n_higher_on_HF / n_participants,
    percent_higher_on_LF = 100 * n_higher_on_LF / n_participants,
    .groups = "drop"
  ) %>%
  left_join(
    enzyme_hf_lf_results %>%
      select(outcome, crossover_mixed_model_p = p_value,
             crossover_BH_q = BH_adjusted_p, status),
    by = "outcome"
  ) %>%
  left_join(enzyme_loo_summary, by = "outcome") %>%
  arrange(match(outcome, enzyme_marker_map$outcome))
write.csv(enzyme_summary,
          file.path(output_dir, "enzyme_activity_LF_HF_summary.csv"),
          row.names = FALSE)
write.csv(enzyme_hf_lf_results,
          file.path(output_dir, "enzyme_activity_LF_HF_crossover_results.csv"),
          row.names = FALSE)

# R/W-referenced values and tests.
enzyme_relative <- enzyme_plot_data %>%
  group_by(outcome, NID) %>%
  mutate(
    reference_average = mean(plot_value[Visit %in% c("RE", "HW", "LW")], na.rm = TRUE),
    n_baseline = sum(!is.na(plot_value[Visit %in% c("RE", "HW", "LW")])),
    percent_from_reference_average = 100 * (plot_value / reference_average - 1)
  ) %>%
  ungroup() %>%
  filter(n_baseline > 0, is.finite(percent_from_reference_average))

enzyme_relative_plot_data <- bind_rows(
  enzyme_relative %>% filter(Visit %in% c("HF", "LF")) %>%
    mutate(RelativeVisit = as.character(Visit), abs_value = plot_value),
  enzyme_relative %>%
    group_by(outcome, NID) %>%
    summarise(
      Sequence = first(Sequence), display = first(display), domain = first(domain),
      panel_row = first(panel_row), reference_average = first(reference_average),
      n_baseline = first(n_baseline), percent_from_reference_average = 0,
      abs_value = first(reference_average), RelativeVisit = "R/W", .groups = "drop"
    )
) %>%
  mutate(RelativeVisit = factor(RelativeVisit, levels = c("R/W", "HF", "LF")))

enzyme_relative_tests <- rw_visit_tests(enzyme_plot_data)
write.csv(enzyme_relative_tests,
          file.path(output_dir, "enzyme_activity_relative_tests.csv"), row.names = FALSE)

enzyme_p_label <- enzyme_relative_tests %>%
  mutate(short_contrast = recode(
    contrast, "HF vs R/W average" = "HF-R/W", "LF vs R/W average" = "LF-R/W",
    "LF - HF" = "LF-HF"
  ),
  line = sprintf("%s p=%.2g q=%.2g", short_contrast, p_value, q_value_BH)) %>%
  group_by(outcome) %>% summarise(label = paste(line, collapse = "\n"), .groups = "drop")

enzyme_relative_annotations <- enzyme_relative_plot_data %>%
  group_by(outcome, display) %>%
  summarise(y = max(percent_from_reference_average, na.rm = TRUE), .groups = "drop") %>%
  left_join(enzyme_p_label, by = "outcome")
enzyme_lfhf_label <- enzyme_hf_lf_results %>%
  left_join(enzyme_loo_summary %>% select(outcome, loo_max_p), by = "outcome") %>%
  transmute(outcome,
            lfhf = sprintf("LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g",
                           p_value, BH_adjusted_p, loo_max_p))
enzyme_actual_annotations <- enzyme_relative_plot_data %>%
  group_by(outcome, display) %>%
  summarise(y = max(abs_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(enzyme_p_label, by = "outcome") %>%
  left_join(enzyme_lfhf_label, by = "outcome") %>%
  mutate(label = paste(lfhf, label, sep = "\n")) %>%
  select(-lfhf)

make_enzyme_actual_plot <- function(data, annotations, title, ncol = 3, nrow = 2, page = 1) {
  ggplot(data, aes(RelativeVisit, abs_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_point(aes(color = NID, shape = Sequence), size = 3.2) +
    stat_summary(aes(group = 1), fun = mean, geom = "line",
                 color = "black", linewidth = 1.2) +
    stat_summary(aes(group = 1), fun = mean, geom = "point",
                 color = "black", size = 3.6) +
    geom_text(data = annotations, aes(x = 2, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.15, size = 3.8) +
    ggforce::facet_wrap_paginate(
      ~ display, ncol = ncol, nrow = nrow, page = page,
      scales = "free_y", drop = FALSE
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.85))) +
    coord_cartesian(clip = "off") + theme_classic(base_size = 20) +
    scale_color_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Enzyme activity (nkat)", title = title) +
    theme(legend.position = "none", plot.title = element_text(size = 14), axis.title = element_text(size = 14), strip.text = element_text(size = 12),
          axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
          plot.margin = margin(4, 8, 4, 4, unit = "mm"))
}
p_enzyme_actual <- make_enzyme_actual_plot(
  enzyme_relative_plot_data, enzyme_actual_annotations,
  "Glycan-targeting enzyme activities: R/W, HF and LF"
)
safe_ggsave(file.path(output_dir, "enzyme_activity_actual_values.pdf"),
       p_enzyme_actual, width = 9, height = 6)

p_enzyme_relative <- make_systemic_relative_plot(
  enzyme_relative_plot_data, enzyme_relative_annotations,
  "Enzyme activities relative to each participant's RE/HW/LW average",
  ncol = 3, nrow = 2
)
safe_ggsave(file.path(output_dir, "enzyme_activity_relative_values.pdf"),
       p_enzyme_relative, width = 9, height = 6)

# ---- Enzyme activities: donor-level log2FC (LF/HF) heatmap -------------------
# One row per donor, one column per enzyme; fill = log2(LF / HF) of that donor's
# HF and LF visit means (both must be present and > 0). Red = higher on LF,
# green = higher on HF. Donors are ordered by their mean log2FC across enzymes
# (most HF-high at the top, most LF-high at the bottom).
enzyme_short_labels <- c(
  GLU_nKat_per_mg  = "\u03b2-Glucosidase",
  GAL_nKat_per_mg  = "\u03b1-Galactosidase",
  FUC_nKat_per_mg  = "\u03b1-L-Fucosidase",
  NAG_nKat_per_mg  = "\u03b2-N-acetylglucosaminidase",
  SULF_nKat_per_g  = "Sulfatase",
  GGN_nKat_per_mg  = "endo-\u03b1-GalNAcase"
)
enzyme_donor_lfc <- enzyme_plot_data %>%
  filter(Visit %in% c("HF", "LF"), plot_value > 0) %>%
  mutate(Visit = as.character(Visit), NID = as.character(NID)) %>%
  select(outcome, NID, Visit, plot_value) %>%
  pivot_wider(names_from = Visit, values_from = plot_value) %>%
  filter(is.finite(HF), is.finite(LF)) %>%
  mutate(
    log2FC_LF_over_HF = log2(LF / HF),
    enzyme = factor(enzyme_short_labels[outcome], levels = enzyme_short_labels)
  )
enzyme_donor_order <- enzyme_donor_lfc %>%
  group_by(NID) %>%
  summarise(mean_log2FC = mean(log2FC_LF_over_HF), .groups = "drop") %>%
  arrange(mean_log2FC) %>% pull(NID)
write.csv(
  enzyme_donor_lfc %>%
    select(NID, enzyme, log2FC_LF_over_HF) %>%
    pivot_wider(names_from = enzyme, values_from = log2FC_LF_over_HF) %>%
    arrange(match(NID, enzyme_donor_order)),
  file.path(output_dir, "enzyme_activity_donor_level_log2FC_LF_over_HF.csv"),
  row.names = FALSE
)
p_enzyme_donor_lfc <- ggplot(
  enzyme_donor_lfc %>%
    mutate(NID = factor(NID, levels = rev(enzyme_donor_order))),
  aes(enzyme, NID, fill = log2FC_LF_over_HF)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  scale_fill_gradient2(
    low = "#118A42", mid = "white", high = "#D0202A", midpoint = 0,
    limits = c(-1, 1), oob = scales::squish,
    breaks = c(-1, -0.5, 0, 0.5, 1), name = "LFC(LF/HF)"
  ) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = "Donor ID") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 0, vjust = 0),
    axis.text.y = element_text(face = "bold"),
    axis.title.y = element_text(hjust = 1, face = "plain")
  )
safe_ggsave(file.path(output_dir, "enzyme_activity_donor_level_log2FC_heatmap.pdf"),
            p_enzyme_donor_lfc, width = 5, height = 9)

# ---- 5a-iv. All five visits (RE, HF, HW, LF, LW): omnibus + post hoc ---------
# For the serum/plasma markers, stool markers and enzyme activities. Per marker,
# a repeated-measures linear mixed model on log values at the participant-visit
# level:  log_value ~ Visit + Period2 + Sequence + (1 | NID)  (REML, Satterthwaite).
# Period2 = 1 for the second intervention period (HF in L2H, LF in H2L), else 0.
#   Omnibus: F-test of the Visit effect (BH across markers within each group).
#   Post hoc: all pairwise visit contrasts from emmeans (later - earlier visit,
#   so e.g. "LF - HF" and "HF - RE" are log ratios), unadjusted p, then BH
#   across ALL markers x pairwise contrasts within the group (one family per
#   group; see multiple_comparison_families.csv). Brackets on the figures mark post hoc contrasts with BH q < 0.05.
five_visit_levels <- c("RE", "HF", "HW", "LF", "LW")

five_visit_tests <- function(plot_data, group_label) {
  posthoc_template <- tibble(
    outcome = character(), contrast = character(), estimate_log = double(),
    fold_change = double(), SE = double(), df = double(), p_value = double()
  )
  results <- plot_data %>%
    filter(!is.na(Sequence)) %>%
    group_by(outcome) %>% group_split() %>%
    map(function(d) {
      oc <- as.character(first(d$outcome))
      m <- d %>%
        filter(as.character(Visit) %in% five_visit_levels,
               is.finite(plot_value), plot_value > 0) %>%
        mutate(
          Visit = factor(as.character(Visit),
                         levels = five_visit_levels[five_visit_levels %in% as.character(Visit)]),
          log_value = log(plot_value),
          Period2 = as.numeric((Sequence == "H2L" & Visit == "LF") |
                                 (Sequence == "L2H" & Visit == "HF"))
        )
      omnibus_na <- function(status) {
        tibble(outcome = oc, omnibus_F = NA_real_, omnibus_df1 = NA_real_,
               omnibus_df2 = NA_real_, omnibus_p = NA_real_,
               n_participants = n_distinct(m$NID), n_visits = n_distinct(m$Visit),
               n_observations = nrow(m), status = status)
      }
      if (nrow(m) < 10 || n_distinct(m$Visit) < 3 || n_distinct(m$NID) < 5 ||
          n_distinct(m$Sequence) < 2) {
        return(list(omnibus = omnibus_na("insufficient_data"), posthoc = posthoc_template))
      }
      tryCatch({
        fit <- lmerTest::lmer(log_value ~ Visit + Period2 + Sequence + (1 | NID),
                              data = m, REML = TRUE)
        an <- as.data.frame(anova(fit))["Visit", ]
        ph <- as.data.frame(emmeans::contrast(
          emmeans::emmeans(fit, ~ Visit, lmer.df = "satterthwaite"), method = "revpairwise", adjust = "none"
        ))
        list(
          omnibus = tibble(
            outcome = oc, omnibus_F = an[["F value"]], omnibus_df1 = an[["NumDF"]],
            omnibus_df2 = an[["DenDF"]], omnibus_p = an[["Pr(>F)"]],
            n_participants = n_distinct(m$NID), n_visits = n_distinct(m$Visit),
            n_observations = nrow(m),
            status = if_else(lme4::isSingular(fit), "completed_singular", "completed")
          ),
          posthoc = tibble(
            outcome = oc, contrast = as.character(ph$contrast),
            estimate_log = ph$estimate, fold_change = exp(ph$estimate),
            SE = ph$SE, df = ph$df, p_value = ph$p.value
          )
        )
      }, error = function(e) {
        list(omnibus = omnibus_na(paste0("failed: ", conditionMessage(e))),
             posthoc = posthoc_template)
      })
    })
  list(
    omnibus = bind_rows(map(results, "omnibus")) %>%
      mutate(omnibus_q_BH = p.adjust(omnibus_p, method = "BH"), group = group_label,
             .before = 1),
    posthoc = bind_rows(posthoc_template, bind_rows(map(results, "posthoc"))) %>%
      mutate(q_value_BH = p.adjust(p_value, method = "BH")) %>%
      ungroup() %>%
      mutate(group = group_label, .before = 1)
  )
}

make_five_visit_plot <- function(data, omnibus, posthoc, title,
                                 ncol = 3, nrow = 4, page = 1, crossover = NULL) {
  # crossover: outcome, xo_p, xo_q, xo_loo = LF vs HF from the primary crossover model
  if (is.null(crossover)) {
    crossover <- tibble(outcome = character(), xo_p = double(), xo_q = double(), xo_loo = double())
  }
  rng <- data %>%
    group_by(outcome, display) %>%
    summarise(ymax = max(plot_value, na.rm = TRUE),
              ymin = min(plot_value, na.rm = TRUE), .groups = "drop") %>%
    mutate(step = if_else(ymax > ymin, 0.1 * (ymax - ymin), 0.1 * abs(ymax) + 1e-9))
  brackets <- posthoc %>%
    filter(contrast != "LF - HF", is.finite(q_value_BH), q_value_BH < 0.05) %>%
    mutate(parts = strsplit(contrast, " - ", fixed = TRUE),
           v2 = vapply(parts, `[`, character(1), 1),
           v1 = vapply(parts, `[`, character(1), 2),
           x1 = match(v1, five_visit_levels), x2 = match(v2, five_visit_levels),
           xmin = pmin(x1, x2), xmax = pmax(x1, x2), span = xmax - xmin,
           label = sprintf("q=%.2g", q_value_BH)) %>%
    group_by(outcome) %>%
    arrange(span, xmin, .by_group = TRUE) %>%
    mutate(k = row_number()) %>%
    ungroup() %>%
    inner_join(rng, by = "outcome") %>%
    mutate(y = ymax + k * step)
  n_brackets <- brackets %>% count(outcome, name = "n_b")
  omnibus_ann <- rng %>%
    left_join(omnibus %>% select(outcome, omnibus_p, omnibus_q_BH), by = "outcome") %>%
    left_join(n_brackets, by = "outcome") %>%
    left_join(crossover, by = "outcome") %>%
    mutate(n_b = coalesce(n_b, 0L),
           has_xo = is.finite(xo_p),
           top = ymax + (n_b + if_else(has_xo, 3.8, 1.8)) * step,
           label = if_else(
             has_xo,
             sprintf("Visit effect: p=%.2g; q=%.2g\nLF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g",
                     omnibus_p, omnibus_q_BH, xo_p, xo_q, xo_loo),
             sprintf("Visit effect: p=%.2g; q=%.2g", omnibus_p, omnibus_q_BH)))
  ggplot(data, aes(Visit, plot_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25",
                 linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 2.2) +
    geom_segment(data = brackets, aes(x = xmin, xend = xmax, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = brackets, aes(x = (xmin + xmax) / 2, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.3, size = 2.6) +
    geom_text(data = omnibus_ann, aes(x = 0.6, y = top, label = label),
              inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3) +
    geom_blank(data = omnibus_ann, aes(x = 1, y = top), inherit.aes = FALSE) +
    ggforce::facet_wrap_paginate(
      ~ display, ncol = ncol, nrow = nrow, page = page,
      scales = "free_y", drop = FALSE
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    coord_cartesian(clip = "off") + theme_classic(base_size = 16) +
    scale_color_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Measured value", title = title) +
    theme(legend.position = "none", plot.title = element_text(size = 14),
          axis.title = element_text(size = 14), strip.text = element_text(size = 12),
          axis.text.x = element_text(size = 10), axis.text.y = element_text(size = 10),
          plot.margin = margin(4, 8, 4, 4, unit = "mm"))
}

five_visit_groups <- list(
  list(label = "Serum and plasma markers", file = "systemic_markers_all_visits.pdf",
       data = systemic_plot_data %>% filter(!is.na(plot_value)),
       per_page = 12, ncol = 3, nrow = 4, width = 11, height = 11,
       crossover = systemic_hf_lf_loo_summary %>%
         transmute(outcome = as.character(outcome), xo_p = p_value,
                   xo_q = BH_adjusted_p, xo_loo = max_leave_one_out_p)),
  list(label = "Stool markers", file = "stool_markers_all_visits.pdf",
       data = fecal_plot_data, per_page = 6, ncol = 3, nrow = 2, width = 11, height = 7,
       crossover = fecal_hf_lf_results %>%
         left_join(fecal_hf_lf_loo_summary, by = "outcome") %>%
         transmute(outcome = as.character(outcome), xo_p = p_value,
                   xo_q = BH_adjusted_p, xo_loo = max_leave_one_out_p)),
  list(label = "Enzyme activities", file = "enzyme_activity_all_visits.pdf",
       data = enzyme_plot_data, per_page = 6, ncol = 3, nrow = 2, width = 11, height = 7,
       crossover = enzyme_hf_lf_results %>%
         left_join(enzyme_loo_summary %>% select(outcome, loo_max_p), by = "outcome") %>%
         transmute(outcome = as.character(outcome), xo_p = p_value,
                   xo_q = BH_adjusted_p, xo_loo = loo_max_p))
)
five_visit_results <- lapply(five_visit_groups, function(g) {
  tests <- five_visit_tests(g$data, g$label)
  local({
    gg <- g; tt <- tests
    save_paged_plot(
      file.path(output_dir, gg$file),
      function(page) make_five_visit_plot(
        gg$data, tt$omnibus, tt$posthoc,
        paste0(gg$label, " across all visits (RE, HF, HW, LF, LW)"),
        ncol = gg$ncol, nrow = gg$nrow, page = page, crossover = gg$crossover
      ),
      n_panels = n_distinct(gg$data$display), per_page = gg$per_page,
      width = gg$width, height = gg$height
    )
  })
  tests
})
write.csv(bind_rows(lapply(five_visit_results, `[[`, "omnibus")),
          file.path(output_dir, "all_visits_omnibus_tests.csv"), row.names = FALSE)
write.csv(bind_rows(lapply(five_visit_results, `[[`, "posthoc")),
          file.path(output_dir, "all_visits_posthoc_contrasts.csv"), row.names = FALSE)

# ---- BSS by visit: dedicated figure with a fixed 1-7 axis ------------------------------
# Bristol stool scale across the five visits with the y-axis fixed to the scale: ticks at
# 1-7 (labelled), axis extended one unit either side (0-8, unlabelled buffer). Same design
# and statistics as the stool all-visit figure: visit-effect p and q and post hoc brackets
# (BH q < 0.05, from the all-visit model), plus LF vs HF (HF/LF crossover model) with LOO
# max p in the title. Points are donor visit means, so values between integers occur.
bss_visit_data <- fecal_plot_data %>%
  filter(outcome == "BSS") %>%
  mutate(Visit = factor(as.character(Visit), levels = five_visit_levels))
if (nrow(bss_visit_data) > 0L) {
  bss_stool_res <- five_visit_results[[which(vapply(five_visit_groups, function(g) g$label, "") == "Stool markers")]]
  bss_omnibus <- bss_stool_res$omnibus %>% filter(outcome == "BSS")
  bss_brackets <- bss_stool_res$posthoc %>%
    filter(outcome == "BSS", contrast != "LF - HF", is.finite(q_value_BH), q_value_BH < 0.05) %>%
    mutate(parts = strsplit(contrast, " - ", fixed = TRUE),
           v2 = vapply(parts, `[`, character(1), 1), v1 = vapply(parts, `[`, character(1), 2),
           xmin = pmin(match(v1, five_visit_levels), match(v2, five_visit_levels)),
           xmax = pmax(match(v1, five_visit_levels), match(v2, five_visit_levels)),
           label = sprintf("q=%.2g", q_value_BH)) %>%
    arrange(xmax - xmin, xmin) %>%
    mutate(k = row_number(), y = 7.6 + (k - 1) * 0.45)
  bss_xo <- fecal_hf_lf_results %>%
    left_join(fecal_hf_lf_loo_summary, by = "outcome") %>%
    filter(outcome == "BSS")
  bss_title <- paste(c(
    "Bristol stool scale",
    if (nrow(bss_omnibus) == 1) sprintf("Visit effect: p=%.2g; q=%.2g", bss_omnibus$omnibus_p, bss_omnibus$omnibus_q_BH),
    if (nrow(bss_xo) == 1) sprintf("LF vs HF (crossover): p=%.3g; q=%.3g; LOO max p=%.3g",
                                   bss_xo$p_value, bss_xo$BH_adjusted_p, bss_xo$max_leave_one_out_p)
  ), collapse = "\n")
  p_bss_visits <- ggplot(bss_visit_data, aes(Visit, plot_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25",
                 linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 2.6) +
    geom_segment(data = bss_brackets, aes(x = xmin, xend = xmax, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = bss_brackets, aes(x = (xmin + xmax) / 2, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.3, size = 3) +
    scale_y_continuous(breaks = 1:7, labels = 1:7) +
    coord_cartesian(ylim = c(0, 8), expand = FALSE, clip = "off") +
    scale_color_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Bristol stool scale", title = bss_title) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, size = 10, margin = margin(b = 26)),
          plot.margin = margin(6, 6, 6, 6, unit = "mm"))
  safe_ggsave(file.path(output_dir, "stool_BSS_all_visits.pdf"),
              p_bss_visits, width = 5.5, height = 6)
}

# ---- Supplementary table: HF vs R/W, LF vs R/W and LF vs HF (% difference, log2FC) --
# Built from the SAME results as the figures, so p and q match the plots exactly:
#   HF vs R/W and LF vs R/W: R/W model on log values, Condition + Period2 + Sequence +
#     (1 | NID), R/W = each donor's mean of the RE, HW and LW visits (rw_visit_tests);
#     BH across markers x both contrasts within the marker group.
#   LF vs HF: HF/LF crossover model, Diet + Period + Sequence + (1 | NID);
#     BH across the markers in the group.
# Groups: serum/plasma markers (18) and stool markers (6). Estimates are percent
# differences, (ratio of geometric means - 1) x 100, with 95% CIs (t, Satterthwaite df); the
# fold change is kept in the numeric CSV. BDL values
# are as in the figures (DL/sqrt(2)); stool values are participant-visit means.
summary_table_labels <- bind_rows(
  systemic_plot_map %>%
    transmute(outcome, label = display, domain,
              order = (domain == "Plasma") * 100 + panel_row),
  fecal_marker_map %>%
    transmute(outcome, label = display, domain = "Stool", order = 200 + panel_row)
) %>% arrange(order)

summary_rw <- bind_rows(systemic_relative_tests, fecal_relative_tests) %>%
  transmute(
    outcome = as.character(outcome),
    contrast = recode(contrast, "HF vs R/W average" = "HF vs R/W",
                      "LF vs R/W average" = "LF vs R/W"),
    estimate_log, fold_change,
    ci_low = exp(estimate_log - qt(0.975, df) * SE),
    ci_high = exp(estimate_log + qt(0.975, df) * SE),
    raw_p = p_value, adj_p = q_value_BH, n_participants
  )
summary_lfhf <- bind_rows(systemic_hf_lf_results, fecal_hf_lf_results) %>%
  transmute(
    outcome = as.character(outcome), contrast = "LF vs HF",
    estimate_log = estimate_log_LF_over_HF,
    fold_change = exp(estimate_log_LF_over_HF),
    ci_low = exp(estimate_log_LF_over_HF - qt(0.975, df) * standard_error),
    ci_high = exp(estimate_log_LF_over_HF + qt(0.975, df) * standard_error),
    raw_p = p_value, adj_p = BH_adjusted_p, n_participants
  )
summary_table_numeric <- bind_rows(summary_rw, summary_lfhf) %>%
  inner_join(summary_table_labels, by = "outcome") %>%
  mutate(pct_diff = (fold_change - 1) * 100,
         pct_ci_low = (ci_low - 1) * 100, pct_ci_high = (ci_high - 1) * 100,
         log2fc = log2(fold_change),
         log2fc_ci_low = log2(ci_low), log2fc_ci_high = log2(ci_high)) %>%
  arrange(order, match(contrast, c("HF vs R/W", "LF vs R/W", "LF vs HF")))
write.csv(summary_table_numeric,
          file.path(output_dir, "table_HF_LF_vs_RW_percent_diff_log2FC_numeric.csv"),
          row.names = FALSE)

# Table cells: % difference (no CI), log2 fold change with its 95% CI (symmetric on the
# log scale), raw p and BH-adjusted p, for each of the three contrasts.
format_pct <- function(est) ifelse(is.finite(est), sprintf("%.1f", est), "NA")
format_lfc_ci <- function(est, lo, hi) {
  ifelse(is.finite(est), sprintf("%.2f (%.2f, %.2f)", est, lo, hi), "NA")
}
format_p <- function(p) {
  ifelse(is.finite(p), toupper(formatC(p, format = "g", digits = 3)), "NA")
}
summary_table_wide <- summary_table_numeric %>%
  mutate(cell_pct = format_pct(pct_diff),
         cell_lfc = format_lfc_ci(log2fc, log2fc_ci_low, log2fc_ci_high),
         cell_p = format_p(raw_p), cell_q = format_p(adj_p),
         key = c("hf_rw", "lf_rw", "lf_hf")[match(contrast, c("HF vs R/W", "LF vs R/W", "LF vs HF"))]) %>%
  select(label, domain, order, key, cell_pct, cell_lfc, cell_p, cell_q) %>%
  pivot_wider(names_from = key, values_from = c(cell_pct, cell_lfc, cell_p, cell_q),
              names_glue = "{key}_{.value}") %>%
  arrange(order)
summary_display_cols <- c(
  "marker",
  "hf_rw_cell_pct", "hf_rw_cell_lfc", "hf_rw_cell_p", "hf_rw_cell_q",
  "lf_rw_cell_pct", "lf_rw_cell_lfc", "lf_rw_cell_p", "lf_rw_cell_q",
  "lf_hf_cell_pct", "lf_hf_cell_lfc", "lf_hf_cell_p", "lf_hf_cell_q"
)
summary_table_rows <- bind_rows(lapply(c("Serum", "Plasma", "Stool"), function(dom) {
  part <- summary_table_wide %>% filter(domain == dom) %>% rename(marker = label)
  bind_rows(
    tibble(marker = dom, is_section = TRUE),
    part %>% mutate(is_section = FALSE) %>% select(any_of(c(summary_display_cols, "is_section")))
  )
})) %>%
  mutate(across(all_of(setdiff(summary_display_cols, "marker")), ~ coalesce(.x, "")))
section_rows <- which(summary_table_rows$is_section)

summary_footnote <- paste(
  "Abbreviations: HF, high-fiber diet; LF, low-fiber diet; R/W, reference and",
  "washout; CI, confidence interval; LFC, log2 fold change; HDL-C, high-density",
  "lipoprotein cholesterol; LDL-C, low-density lipoprotein cholesterol; hs-CRP,",
  "high-sensitivity C-reactive protein; LBP, lipopolysaccharide-binding protein; LCN2,",
  "lipocalin-2; IL, interleukin; IFN, interferon; TNF, tumor necrosis factor.",
  "Values below the detection limit (BDL) were imputed as DL/\u221a2 prior to",
  "analysis. Biomarkers were analyzed on the log scale with linear mixed-effects",
  "models (R packages lme4 and lmerTest; REML, Satterthwaite degrees of freedom) with",
  "donor ID as a random intercept. HF vs R/W and LF vs R/W come from a model with",
  "condition (R/W, HF, LF), period and study arm as fixed effects, where R/W is each",
  "donor's mean of the RE, HW and LW visits. LF vs HF comes from the HF/LF crossover",
  "model (diet, period and study arm). % difference = (ratio of geometric means - 1) x",
  "100. LFC = log2 of the ratio of geometric means, with a 95% confidence interval",
  "(unadjusted for multiple comparisons). P-values were adjusted with the BH method,",
  "separately for serum/plasma (n = 18) and stool (n = 6) markers: HF vs R/W and LF vs",
  "R/W jointly across markers and both contrasts, and LF vs HF across markers. Stool",
  "values are participant-visit means."
)
summary_ft <- flextable::flextable(summary_table_rows, col_keys = summary_display_cols)
summary_ft <- flextable::set_header_labels(
  summary_ft, marker = "",
  hf_rw_cell_pct = "% diff.", hf_rw_cell_lfc = "LFC (95% CI)", hf_rw_cell_p = "Raw p", hf_rw_cell_q = "Adj. p",
  lf_rw_cell_pct = "% diff.", lf_rw_cell_lfc = "LFC (95% CI)", lf_rw_cell_p = "Raw p", lf_rw_cell_q = "Adj. p",
  lf_hf_cell_pct = "% diff.", lf_hf_cell_lfc = "LFC (95% CI)", lf_hf_cell_p = "Raw p", lf_hf_cell_q = "Adj. p"
)
summary_ft <- flextable::add_header_row(
  summary_ft, values = c("", "HF vs. R/W", "LF vs. R/W", "LF vs. HF"),
  colwidths = c(1, 4, 4, 4)
)
summary_ft <- flextable::theme_box(summary_ft)
summary_ft <- flextable::fontsize(summary_ft, size = 8, part = "all")
summary_ft <- flextable::italic(summary_ft, part = "header")
summary_ft <- flextable::align(summary_ft, align = "center", part = "header")
summary_ft <- flextable::align(summary_ft, j = summary_display_cols[-1],
                               align = "center", part = "body")
for (r in section_rows) {
  summary_ft <- flextable::merge_h_range(summary_ft, i = r, j1 = 1,
                                         j2 = length(summary_display_cols), part = "body")
  summary_ft <- flextable::italic(summary_ft, i = r, part = "body")
}
summary_ft <- flextable::add_footer_lines(summary_ft, values = summary_footnote)
summary_ft <- flextable::fontsize(summary_ft, size = 7, part = "footer")
summary_ft <- flextable::autofit(summary_ft)
summary_doc <- officer::read_docx()
summary_doc <- tryCatch(
  officer::body_set_default_section(
    summary_doc,
    officer::prop_section(page_size = officer::page_size(orient = "landscape"),
                          type = "continuous")
  ),
  error = function(e) summary_doc
)
summary_doc <- flextable::body_add_flextable(summary_doc, summary_ft)
tryCatch(
  print(summary_doc, target = file.path(output_dir, "table_HF_LF_vs_RW_percent_diff_log2FC.docx")),
  error = function(e) warning(
    "Could not write the Word table (is the .docx open?): ", conditionMessage(e)
  )
)

# ---- 5b. Stool metabolites: Table S8 -----------------------------------------
# Table S8 has metabolites in rows: KEGG ID in column B, compound in column C,
# participant samples in D:CO, and blank controls in CP:CS. N.D. is a true
# non-detect. No quantitative LLOD is supplied, so N.D. is never treated as NA
# and no LLOD-based univariate substitution analysis is claimed. Half of the
# minimum detected value is used only to create complete matrices for
# visualization/ordination and is explicitly labelled as an ordination value.
table_s8 <- read_excel(
  workbook_file, sheet = "Table S8", range = "B4:CS1000",
  col_names = TRUE, col_types = "text", .name_repair = "minimal"
) %>% as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

names(table_s8) <- make.unique(names(table_s8), sep = "__dup")
names(table_s8)[1:2] <- c("KEGG_ID", "Compound")
table_s8 <- table_s8 %>%
  filter(!is.na(Compound), trimws(as.character(Compound)) != "")
if (nrow(table_s8) == 0) stop("No metabolites found in Table S8.")

# Within B:CS, D:CO correspond to positions 3:92 and CP:CS to 93:96.
if (ncol(table_s8) < 96) stop("Table S8 range B:CS did not return 96 columns.")
sample_cols <- names(table_s8)[3:92]
blank_cols <- names(table_s8)[93:96]
valid_sample_header <- str_detect(
  sample_cols, "^[0-9]+_(REF|RE|HFD|HF|HFW|HW|LFD|LF|LFW|LW)_[0-9]+$"
)
if (!all(valid_sample_header)) {
  stop("Unexpected Table S8 sample headers: ",
       paste(sample_cols[!valid_sample_header], collapse = ", "))
}
write.csv(
  table_s8 %>% select(KEGG_ID, Compound, all_of(blank_cols)),
  file.path(output_dir, "stool_metabolite_blank_controls.csv"), row.names = FALSE
)

compound_labels <- make.unique(trimws(as.character(table_s8$Compound)), sep = "__dup")
table_s8$outcome <- compound_labels

metabolite_long <- table_s8 %>%
  select(KEGG_ID, outcome, all_of(sample_cols)) %>%
  pivot_longer(all_of(sample_cols), names_to = "SampleID", values_to = "raw_value") %>%
  extract(
    SampleID, into = c("NID", "Visit_raw", "Day"),
    regex = "^([0-9]+)_(REF|RE|HFD|HF|HFW|HW|LFD|LF|LFW|LW)_([0-9]+)$",
    remove = FALSE
  ) %>%
  mutate(
    Visit = normalize_visit(Visit_raw), NID = factor(NID),
    Sequence = case_when(
      NID %in% levels(fecal_long$NID) ~
        as.character(fecal_long$Sequence[match(as.character(NID), as.character(fecal_long$NID))]),
      TRUE ~ NA_character_
    ),
    Sequence = factor(Sequence, levels = c("L2H", "H2L")),
    Diet = recode(Visit, HF = "HF", LF = "LF", .default = NA_character_),
    normalized_raw = str_to_upper(trimws(as.character(raw_value))),
    below_llod = !is.na(normalized_raw) & normalized_raw %in% c("N.D.", "N.D", "ND", "NOT DETECTED"),
    missing = is.na(raw_value) | normalized_raw %in% c("", "NA", "N/A", "NAN", "."),
    numeric_value = suppressWarnings(as.numeric(str_replace_all(as.character(raw_value), ",", "."))),
    row_llod = NA_real_, row_ulod = NA_real_, above_ulod = FALSE,
    quantified = !missing & !below_llod & is.finite(numeric_value),
    unparsed = !missing & !below_llod & is.na(numeric_value)
  )

if (any(metabolite_long$unparsed, na.rm = TRUE)) {
  write.csv(
    metabolite_long %>% filter(unparsed) %>% distinct(outcome, raw_value),
    file.path(output_dir, "metabolite_unparsed_values.csv"), row.names = FALSE
  )
  stop("Unparsed Table S8 metabolite values found; see metabolite_unparsed_values.csv")
}

# ---- Metabolite N.D. handling when assay LODs are unavailable ---------------
# The lowest detected value is NOT treated as an assay LOD. Quantified-only
# abundance modelling is primary. Explicit N.D. entries are retained for a
# separate detection model and for empirical-minimum substitution sensitivity
# analyses. True technical NA remains missing throughout.
metabolite_minimums <- metabolite_long %>%
  group_by(outcome) %>%
  summarise(
    empirical_minimum_detected = {
      z <- numeric_value[quantified & is.finite(numeric_value) & numeric_value > 0]
      if (length(z) == 0L) NA_real_ else min(z)
    },
    .groups = "drop"
  )

metabolite_long <- metabolite_long %>%
  left_join(metabolite_minimums, by = "outcome") %>%
  mutate(
    censored = below_llod,
    nonpositive_numeric = !missing & !below_llod &
      is.finite(numeric_value) & numeric_value <= 0,
    quantified = !missing & !below_llod &
      is.finite(numeric_value) & numeric_value > 0,
    # Used only for descriptive ordination/correlation. It is not an LOD-based
    # primary analysis and is labelled accordingly in the output audit.
    ordination_value = case_when(
      quantified ~ numeric_value,
      censored & is.finite(empirical_minimum_detected) ~
        empirical_minimum_detected / sqrt(2),
      TRUE ~ NA_real_
    )
  )

nonpositive_metabolite_values <- metabolite_long %>%
  filter(nonpositive_numeric) %>%
  distinct(outcome, SampleID, raw_value, numeric_value)
if (nrow(nonpositive_metabolite_values) > 0L) {
  write.csv(
    nonpositive_metabolite_values,
    file.path(output_dir, "metabolite_nonpositive_numeric_values_audit.csv"),
    row.names = FALSE
  )
  warning(
    "Non-positive numeric metabolite values were excluded because their ",
    "detection status is undocumented; see metabolite_nonpositive_numeric_values_audit.csv"
  )
}

write.csv(
  metabolite_minimums %>%
    mutate(note = paste(
      "Lowest positive measured value; not an assay LOD.",
      "Used only for substitution sensitivity analyses and descriptive",
      "ordination/correlation."
    )),
  file.path(output_dir, "stool_metabolite_empirical_minimums_NOT_LOD.csv"),
  row.names = FALSE
)

metabolite_summary <- make_visit_summary(metabolite_long, "Stool metabolite")
write.csv(
  metabolite_summary,
  file.path(output_dir, "stool_metabolite_visit_summary.csv"), row.names = FALSE
)

# Apply the original manuscript filtering rule for consistency: exclude
# metabolites detected (quantified with a positive value) in fewer than 20% of
# all Table S8 samples. Explicit N.D. and technical missing values are not
# counted as detected; all sample columns remain in the denominator.
MIN_METABOLITE_SAMPLE_DETECTION_FRACTION <- 0.20

metabolite_overall_detection <- metabolite_long %>%
  group_by(outcome) %>%
  summarise(
    overall_n_samples = n(),
    overall_n_detected = sum(quantified, na.rm = TRUE),
    overall_n_ND = sum(censored, na.rm = TRUE),
    overall_n_missing = sum(missing | nonpositive_numeric, na.rm = TRUE),
    overall_detection_fraction = overall_n_detected / overall_n_samples,
    .groups = "drop"
  )

metabolite_intervention <- metabolite_long %>%
  filter(Diet %in% c("HF", "LF"), !is.na(Sequence)) %>%
  mutate(
    Diet = factor(Diet, levels = c("HF", "LF")),
    Period = case_when(
      Sequence == "H2L" & Diet == "HF" ~ "1",
      Sequence == "H2L" & Diet == "LF" ~ "2",
      Sequence == "L2H" & Diet == "LF" ~ "1",
      Sequence == "L2H" & Diet == "HF" ~ "2",
      TRUE ~ NA_character_
    ),
    Period = factor(Period, levels = c("1", "2"))
  )
total_intervention_participants <- n_distinct(metabolite_intervention$NID)

metabolite_participant_coverage <- metabolite_intervention %>%
  group_by(outcome, NID) %>%
  summarise(
    informative_HF = any(Diet == "HF" & (quantified | censored), na.rm = TRUE),
    informative_LF = any(Diet == "LF" & (quantified | censored), na.rm = TRUE),
    quantified_HF = any(Diet == "HF" & quantified, na.rm = TRUE),
    quantified_LF = any(Diet == "LF" & quantified, na.rm = TRUE),
    .groups = "drop"
  )

metabolite_detection_by_diet <- metabolite_intervention %>%
  filter(quantified | censored) %>%
  group_by(outcome, Diet) %>%
  summarise(
    n_informative = n(),
    n_quantified = sum(quantified),
    n_ND = sum(censored),
    detection_fraction = n_quantified / n_informative,
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Diet,
    values_from = c(n_informative, n_quantified, n_ND, detection_fraction),
    names_glue = "{.value}_{Diet}"
  )

metabolite_eligibility <- metabolite_intervention %>%
  group_by(outcome) %>%
  summarise(
    empirical_minimum_detected = first(empirical_minimum_detected),
    n_samples_total = n(),
    n_samples_informative = sum(quantified | censored, na.rm = TRUE),
    n_samples_quantified = sum(quantified, na.rm = TRUE),
    n_samples_ND = sum(censored, na.rm = TRUE),
    n_samples_missing = sum(missing, na.rm = TRUE),
    ND_fraction_among_informative = if_else(
      n_samples_informative > 0,
      n_samples_ND / n_samples_informative,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  left_join(metabolite_overall_detection, by = "outcome") %>%
  left_join(
    metabolite_participant_coverage %>%
      group_by(outcome) %>%
      summarise(
        n_participants_quantified_HF = sum(quantified_HF),
        n_participants_quantified_LF = sum(quantified_LF),
        n_participants_both_diets_informative =
          sum(informative_HF & informative_LF),
        .groups = "drop"
      ),
    by = "outcome"
  ) %>%
  left_join(metabolite_detection_by_diet, by = "outcome") %>%
  mutate(
    quantified_participant_fraction_HF =
      n_participants_quantified_HF / total_intervention_participants,
    quantified_participant_fraction_LF =
      n_participants_quantified_LF / total_intervention_participants,
    maximum_quantified_participant_fraction = pmax(
      quantified_participant_fraction_HF,
      quantified_participant_fraction_LF
    ),
    eligible = is.finite(overall_detection_fraction) &
      overall_detection_fraction >=
        MIN_METABOLITE_SAMPLE_DETECTION_FRACTION,
    exclusion_reason = case_when(
      !is.finite(overall_detection_fraction) ~
        "detection_fraction_not_estimable",
      overall_detection_fraction <
        MIN_METABOLITE_SAMPLE_DETECTION_FRACTION ~
        "detected_in_fewer_than_20_percent_of_all_samples",
      TRUE ~ NA_character_
    )
  )
write.csv(
  metabolite_eligibility,
  file.path(output_dir, "stool_metabolite_censoring_eligibility_audit.csv"),
  row.names = FALSE
)

metabolite_filter_summary <- tibble(
  detection_threshold = MIN_METABOLITE_SAMPLE_DETECTION_FRACTION,
  denominator_definition = "all Table S8 sample columns",
  detection_definition = "finite positive quantified value",
  n_metabolites_measured = nrow(metabolite_eligibility),
  n_metabolites_retained = sum(metabolite_eligibility$eligible)
)
write.csv(
  metabolite_filter_summary,
  file.path(output_dir, "stool_metabolite_20_percent_filter_summary.csv"),
  row.names = FALSE
)
message(
  "20% sample-detection filter retained ",
  metabolite_filter_summary$n_metabolites_retained, " of ",
  metabolite_filter_summary$n_metabolites_measured, " metabolites."
)

empty_metabolite_fit <- function(method, d, status) {
  tibble(
    method = method,
    estimate_log_LF_over_HF = NA_real_,
    standard_error = NA_real_,
    conf_low_log = NA_real_,
    conf_high_log = NA_real_,
    ratio_LF_over_HF = NA_real_,
    ratio_conf_low = NA_real_,
    ratio_conf_high = NA_real_,
    raw_p = NA_real_,
    n_observations = nrow(d),
    n_participants = n_distinct(d$NID),
    n_censored = sum(d$censored, na.rm = TRUE),
    status = status
  )
}

extract_metabolite_effect <- function(beta, vc, method, d, status, df = NA_real_) {
  term <- "DietLF"
  if (!term %in% names(beta) || !term %in% rownames(vc)) {
    stop("DietLF was not estimable")
  }
  estimate <- unname(beta[term])
  se <- sqrt(vc[term, term])
  # t-test with Satterthwaite df when supplied (lmerTest fits); else Wald z.
  crit <- if (is.finite(df)) qt(0.975, df) else qnorm(0.975)
  p_raw <- if (is.finite(df)) 2 * pt(abs(estimate / se), df, lower.tail = FALSE) else
    2 * pnorm(abs(estimate / se), lower.tail = FALSE)
  low <- estimate - crit * se
  high <- estimate + crit * se
  tibble(
    method = method,
    estimate_log_LF_over_HF = estimate,
    standard_error = se,
    conf_low_log = low,
    conf_high_log = high,
    ratio_LF_over_HF = exp(estimate),
    ratio_conf_low = exp(low),
    ratio_conf_high = exp(high),
    raw_p = p_raw,
    n_observations = nrow(d),
    n_participants = n_distinct(d$NID),
    n_censored = sum(d$censored, na.rm = TRUE),
    status = status
  )
}

fit_metabolite_lmer <- function(d, method, nd_multiplier = NA_real_) {
  model_data <- d %>%
    mutate(
      analysis_value = case_when(
        quantified ~ numeric_value,
        censored & is.finite(nd_multiplier) &
          is.finite(empirical_minimum_detected) ~
            empirical_minimum_detected * nd_multiplier,
        TRUE ~ NA_real_
      ),
      log_value = log(analysis_value)
    ) %>%
    filter(is.finite(log_value), !is.na(Period))
  if (nrow(model_data) < 6 || n_distinct(model_data$Diet) < 2 ||
      n_distinct(model_data$NID) < 3) {
    return(empty_metabolite_fit(method, model_data, "insufficient_data"))
  }
  tryCatch({
    fit <- lmerTest::lmer(
      log_value ~ Diet + Period + Sequence + (1 | NID),
      data = model_data, REML = TRUE
    )
    extract_metabolite_effect(
      lme4::fixef(fit), as.matrix(vcov(fit)), method, model_data,
      if_else(lme4::isSingular(fit), "completed_singular", "completed"),
      df = unname(coef(summary(fit))["DietLF", "df"])
    )
  }, error = function(e) {
    empty_metabolite_fit(method, model_data,
                         paste0("failed: ", conditionMessage(e)))
  })
}

eligible_metabolites <- metabolite_eligibility %>%
  filter(eligible) %>% pull(outcome)
if (length(eligible_metabolites) == 0L) {
  stop(
    "No stool metabolites passed the 20% sample-detection filter; ",
    "review stool_metabolite_censoring_eligibility_audit.csv"
  )
}
metabolite_method_comparison <- metabolite_intervention %>%
  filter(outcome %in% eligible_metabolites) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(function(d) {
    bind_rows(
      fit_metabolite_lmer(
        d, "primary_quantified_only_mixed_model"
      ),
      fit_metabolite_lmer(
        d, "sensitivity_empirical_min_over_2_mixed_model", nd_multiplier = 0.5
      ),
      fit_metabolite_lmer(
        d, "sensitivity_empirical_min_over_sqrt2_mixed_model",
        nd_multiplier = 1 / sqrt(2)
      ),
      fit_metabolite_lmer(
        d, "sensitivity_empirical_min_mixed_model", nd_multiplier = 1
      )
    ) %>% mutate(metabolite = first(d$outcome), .before = 1)
  }) %>%
  group_by(method) %>%
  mutate(
    BH_adjusted_p = p.adjust(raw_p, method = "BH"),
    rank_by_raw_p = rank(raw_p, ties.method = "min", na.last = "keep")
  ) %>%
  ungroup() %>%
  arrange(method, raw_p)

write.csv(
  metabolite_method_comparison,
  file.path(output_dir, "stool_metabolite_method_comparison_long.csv"),
  row.names = FALSE
)
write.csv(
  metabolite_method_comparison,
  file.path(output_dir, "stool_metabolite_sensitivity_estimates.csv"),
  row.names = FALSE
)

metabolite_sensitivity_consistency <- metabolite_method_comparison %>%
  filter(status %in% c("completed", "completed_singular"),
         is.finite(estimate_log_LF_over_HF)) %>%
  group_by(metabolite) %>%
  summarise(
    n_methods_completed = n(),
    all_four_methods_completed = n() == 4L,
    direction_consistent = n_distinct(sign(estimate_log_LF_over_HF)) == 1L,
    minimum_estimate_log_LF_over_HF = min(estimate_log_LF_over_HF),
    maximum_estimate_log_LF_over_HF = max(estimate_log_LF_over_HF),
    .groups = "drop"
  ) %>%
  left_join(
    metabolite_method_comparison %>%
      filter(method == "primary_quantified_only_mixed_model") %>%
      select(metabolite, primary_estimate_log_LF_over_HF = estimate_log_LF_over_HF,
             primary_raw_p = raw_p, primary_BH_adjusted_p = BH_adjusted_p,
             primary_status = status),
    by = "metabolite"
  )
write.csv(
  metabolite_sensitivity_consistency,
  file.path(output_dir, "stool_metabolite_sensitivity_consistency.csv"),
  row.names = FALSE
)
metabolite_rank_comparison <- metabolite_method_comparison %>%
  select(metabolite, method, estimate_log_LF_over_HF, standard_error,
         raw_p, BH_adjusted_p, rank_by_raw_p, n_participants, n_censored,
         status) %>%
  pivot_wider(
    names_from = method,
    values_from = c(estimate_log_LF_over_HF, standard_error, raw_p,
                    BH_adjusted_p, rank_by_raw_p, n_participants,
                    n_censored, status),
    names_glue = "{method}__{.value}"
  )
write.csv(
  metabolite_rank_comparison,
  file.path(output_dir, "stool_metabolite_method_and_rank_comparison_wide.csv"),
  row.names = FALSE
)

# ---- Leave-one-participant-out (LOO) for the primary quantified-only model ----
# Each pass drops ALL data from one participant (both diets, all visits) and
# refits the primary model. Only participants contributing at least one
# quantified value for that metabolite are omitted (others leave the fit
# unchanged). Summaries are added as loo_* columns to the crossover results table.
metabolite_loo <- metabolite_intervention %>%
  filter(outcome %in% eligible_metabolites) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(function(d) {
    ids <- unique(as.character(d$NID[d$quantified]))
    map_dfr(ids, function(id_drop) {
      fit_metabolite_lmer(
        filter(d, as.character(NID) != id_drop),
        "primary_quantified_only_mixed_model_LOO"
      ) %>%
        mutate(metabolite = first(d$outcome), omitted_NID = id_drop, .before = 1)
    })
  })
metabolite_loo_summary <- metabolite_loo %>%
  group_by(metabolite) %>%
  summarise(
    loo_n_omissions = n(),
    loo_n_successful = sum(is.finite(raw_p)),
    loo_min_p = if (any(is.finite(raw_p))) min(raw_p, na.rm = TRUE) else NA_real_,
    loo_max_p = if (any(is.finite(raw_p))) max(raw_p, na.rm = TRUE) else NA_real_,
    loo_min_estimate_log_LF_over_HF =
      if (any(is.finite(estimate_log_LF_over_HF))) min(estimate_log_LF_over_HF, na.rm = TRUE) else NA_real_,
    loo_max_estimate_log_LF_over_HF =
      if (any(is.finite(estimate_log_LF_over_HF))) max(estimate_log_LF_over_HF, na.rm = TRUE) else NA_real_,
    loo_n_omissions_p_below_0.05 = sum(raw_p < 0.05, na.rm = TRUE),
    loo_influential_NID = if (any(is.finite(raw_p))) {
      omitted_NID[which.max(replace(raw_p, !is.finite(raw_p), -Inf))]
    } else NA_character_,
    loo_direction_consistent = any(is.finite(estimate_log_LF_over_HF)) &&
      (all(estimate_log_LF_over_HF >= 0, na.rm = TRUE) ||
         all(estimate_log_LF_over_HF <= 0, na.rm = TRUE)),
    loo_robust_p_below_0.05 = any(is.finite(raw_p)) && all(raw_p < 0.05, na.rm = TRUE),
    .groups = "drop"
  )

# ---- Two-part model (reviewer request) for stool metabolites -----------------
# Part 1: probability of detection (quantified vs N.D.), logistic mixed model
#         detected ~ Diet + Period + Sequence + (1 | NID); effect = odds ratio LF/HF.
# Part 2: abundance among quantified samples = the primary quantified-only model.
# Joint test: Wald chi-square (z1^2 + z2^2, 2 df) of the LF-vs-HF effect across
# both parts, treating the parts as independent. Added as columns to the
# crossover results table; BH is across eligible metabolites.
fit_metabolite_two_part <- function(d) {
  model_data <- d %>%
    filter(quantified | censored, !is.na(Period)) %>%
    mutate(detected_indicator = as.integer(quantified))
  out <- function(status, log_or = NA_real_, se = NA_real_, p = NA_real_) {
    tibble(
      detection_log_odds_LF_over_HF = log_or,
      detection_odds_ratio_LF_over_HF = exp(log_or),
      detection_OR_conf_low = exp(log_or - qnorm(0.975) * se),
      detection_OR_conf_high = exp(log_or + qnorm(0.975) * se),
      detection_standard_error = se,
      detection_p = p,
      detection_n_detected = sum(model_data$detected_indicator == 1L),
      detection_n_ND = sum(model_data$detected_indicator == 0L),
      detection_status = status
    )
  }
  if (nrow(model_data) < 6L || n_distinct(model_data$Diet) < 2L ||
      n_distinct(model_data$NID) < 3L ||
      n_distinct(model_data$detected_indicator) < 2L) {
    return(out("insufficient_detection_variation"))
  }
  tryCatch({
    fit <- lme4::glmer(
      detected_indicator ~ Diet + Period + Sequence + (1 | NID),
      data = model_data, family = binomial,
      control = lme4::glmerControl(optimizer = "bobyqa")
    )
    beta <- lme4::fixef(fit)
    vc <- as.matrix(vcov(fit))
    if (!"DietLF" %in% names(beta)) stop("DietLF was not estimable")
    est <- unname(beta["DietLF"]); se <- sqrt(vc["DietLF", "DietLF"])
    out(if_else(lme4::isSingular(fit), "completed_singular", "completed"),
        est, se, 2 * pnorm(abs(est / se), lower.tail = FALSE))
  }, error = function(e) out(paste0("failed: ", conditionMessage(e))))
}
metabolite_two_part <- metabolite_intervention %>%
  filter(outcome %in% eligible_metabolites) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(function(d) {
    fit_metabolite_two_part(d) %>% mutate(metabolite = first(d$outcome), .before = 1)
  }) %>%
  left_join(
    metabolite_method_comparison %>%
      filter(method == "primary_quantified_only_mixed_model") %>%
      select(metabolite, abundance_estimate = estimate_log_LF_over_HF,
             abundance_se = standard_error),
    by = "metabolite"
  ) %>%
  mutate(
    two_part_joint_chisq_2df =
      (detection_log_odds_LF_over_HF / detection_standard_error)^2 +
      (abundance_estimate / abundance_se)^2,
    two_part_joint_p = pchisq(two_part_joint_chisq_2df, df = 2, lower.tail = FALSE),
    detection_BH_adjusted_p = p.adjust(detection_p, method = "BH"),
    two_part_joint_BH_adjusted_p = p.adjust(two_part_joint_p, method = "BH")
  ) %>%
  select(-detection_log_odds_LF_over_HF, -detection_standard_error,
         -abundance_estimate, -abundance_se)

# ---- Three-visit (RE, HF, LF) omnibus + post hoc for stool metabolites -------
# Sample-level model on log quantified concentrations (replicates retained):
#   log_value ~ Visit + Period2 + Sequence + (1 | NID)   (REML, Satterthwaite)
# Visit has levels RE, HF, LF; Period2 is 1 for the second intervention period
# (HF in L2H, LF in H2L), else 0, so LF-HF is period-adjusted. Omnibus = F-test
# of Visit; post hoc = HF-RE, LF-RE, LF-HF (later minus earlier visit; ratios),
# unadjusted p, then BH across eligible metabolites (omnibus and each contrast).
# Added as threevisit_* columns to the crossover results table. The LF-HF term can
# differ slightly from the primary model (RE rows are included here).
fit_metabolite_three_visit <- function(d) {
  m <- d %>%
    filter(Visit %in% c("RE", "HF", "LF"), quantified, numeric_value > 0,
           !is.na(Sequence)) %>%
    mutate(
      Visit = factor(Visit, levels = c("RE", "HF", "LF")),
      Period2 = as.numeric((Sequence == "H2L" & Visit == "LF") |
                             (Sequence == "L2H" & Visit == "HF")),
      log_value = log(numeric_value)
    )
  out <- tibble(
    metabolite = first(d$outcome),
    threevisit_omnibus_F = NA_real_, threevisit_omnibus_p = NA_real_,
    threevisit_HF_vs_RE_ratio = NA_real_, threevisit_HF_vs_RE_p = NA_real_,
    threevisit_LF_vs_RE_ratio = NA_real_, threevisit_LF_vs_RE_p = NA_real_,
    threevisit_LF_vs_HF_ratio = NA_real_, threevisit_LF_vs_HF_p = NA_real_,
    threevisit_n_participants = n_distinct(m$NID),
    threevisit_status = "insufficient_data"
  )
  if (nrow(m) < 10 || n_distinct(m$Visit) < 3 || n_distinct(m$NID) < 5 ||
      n_distinct(m$Sequence) < 2) {
    return(out)
  }
  tryCatch({
    fit <- lmerTest::lmer(log_value ~ Visit + Period2 + Sequence + (1 | NID),
                          data = m, REML = TRUE)
    an <- as.data.frame(anova(fit))["Visit", ]
    ph <- as.data.frame(emmeans::contrast(
      emmeans::emmeans(fit, ~ Visit, lmer.df = "satterthwaite"), method = "revpairwise", adjust = "none"
    ))
    get <- function(name, column) ph[[column]][as.character(ph$contrast) == name]
    out$threevisit_omnibus_F <- an[["F value"]]
    out$threevisit_omnibus_p <- an[["Pr(>F)"]]
    out$threevisit_HF_vs_RE_ratio <- exp(get("HF - RE", "estimate"))
    out$threevisit_HF_vs_RE_p <- get("HF - RE", "p.value")
    out$threevisit_LF_vs_RE_ratio <- exp(get("LF - RE", "estimate"))
    out$threevisit_LF_vs_RE_p <- get("LF - RE", "p.value")
    out$threevisit_LF_vs_HF_ratio <- exp(get("LF - HF", "estimate"))
    out$threevisit_LF_vs_HF_p <- get("LF - HF", "p.value")
    out$threevisit_status <- if_else(lme4::isSingular(fit), "completed_singular", "completed")
    out
  }, error = function(e) {
    out$threevisit_status <- paste0("failed: ", conditionMessage(e))
    out
  })
}
metabolite_three_visit <- metabolite_long %>%
  filter(outcome %in% eligible_metabolites) %>%
  group_by(outcome) %>% group_split() %>%
  map_dfr(fit_metabolite_three_visit) %>%
  mutate(
    threevisit_omnibus_q_BH = p.adjust(threevisit_omnibus_p, method = "BH"),
    threevisit_HF_vs_RE_q_BH = p.adjust(threevisit_HF_vs_RE_p, method = "BH"),
    threevisit_LF_vs_RE_q_BH = p.adjust(threevisit_LF_vs_RE_p, method = "BH"),
    threevisit_LF_vs_HF_q_BH = p.adjust(threevisit_LF_vs_HF_p, method = "BH")
  )

# Primary manuscript table: quantified positive measurements only. Explicit
# N.D. results enter only the empirical-minimum sensitivity analyses above.
metabolite_crossover_results <- metabolite_method_comparison %>%
  filter(method == "primary_quantified_only_mixed_model") %>%
  transmute(
    metabolite,
    log_fold_change_LF_over_HF = estimate_log_LF_over_HF,
    standard_error,
    conf_low_log,
    conf_high_log,
    ratio_LF_over_HF,
    ratio_conf_low,
    ratio_conf_high,
    raw_p,
    BH_adjusted_p,
    n_observations,
    n_participants,
    n_censored,
    status
  ) %>%
  left_join(metabolite_loo_summary, by = "metabolite") %>%
  left_join(metabolite_two_part, by = "metabolite") %>%
  left_join(metabolite_three_visit, by = "metabolite") %>%
  arrange(raw_p)
write.csv(
  metabolite_crossover_results,
  file.path(output_dir, "stool_metabolite_crossover_all_results_LF_over_HF.csv"),
  row.names = FALSE
)

# Retain the original exploratory FDR threshold (BH q < 0.20), but do not force 50 entries.
# The loo_* columns (leave-one-participant-out) are carried through from the results table.
top50_diet_responsive_metabolites <- metabolite_crossover_results %>%
  filter(!is.na(BH_adjusted_p), BH_adjusted_p < 0.20) %>%
  slice_head(n = 50)
write.csv(
  top50_diet_responsive_metabolites,
  file.path(output_dir, "top50_diet_responsive_stool_metabolites_LF_over_HF.csv"),
  row.names = FALSE
)

# ---- Multivariate metabolite profile: RE, HF and LF --------------------------
metab_ord_long <- metabolite_long %>%
  filter(Visit %in% c("RE", "HF", "LF"), !is.na(ordination_value)) %>%
  group_by(SampleID, NID, Sequence, Visit, outcome) %>%
  summarise(value = first(ordination_value), .groups = "drop")

complete_metabolites <- metab_ord_long %>%
  count(outcome, name = "n_present") %>%
  filter(n_present == n_distinct(metab_ord_long$SampleID)) %>% pull(outcome)
if (length(complete_metabolites) < 2) {
  stop("Fewer than two Table S8 metabolites can form a complete ordination matrix.")
}

metab_meta <- metab_ord_long %>%
  distinct(SampleID, NID, Sequence, Visit) %>%
  mutate(Visit = factor(Visit, levels = c("RE", "HF", "LF"))) %>%
  arrange(SampleID)
metab_matrix <- metab_ord_long %>%
  filter(outcome %in% complete_metabolites) %>%
  select(SampleID, outcome, value) %>%
  pivot_wider(names_from = outcome, values_from = value) %>%
  right_join(metab_meta %>% select(SampleID), by = "SampleID") %>%
  arrange(match(SampleID, metab_meta$SampleID)) %>%
  column_to_rownames("SampleID") %>% as.matrix()

# Match the original metabolite PCoA: Euclidean distance on the unscaled
# natural-log concentration matrix. The earlier revised version z-scaled each
# metabolite and used an additive correction, which changes axis eigenvalues
# and therefore the reported percentages of variance explained.
metab_log <- log(metab_matrix)
keep_variable <- apply(metab_log, 2, function(x) all(is.finite(x)) && sd(x) > 0)
metab_log <- metab_log[, keep_variable, drop = FALSE]
metab_distance <- dist(metab_log, method = "euclidean")

permutation_design <- permute::how(nperm = 9999)
permute::setBlocks(permutation_design) <- metab_meta$NID
permanova_global <- adonis2(
  metab_distance ~ Visit, data = metab_meta,
  permutations = permutation_design, by = "margin"
)
write.csv(
  as.data.frame(permanova_global) %>% rownames_to_column("term"),
  file.path(output_dir, "stool_metabolite_PERMANOVA_global.csv"), row.names = FALSE
)

dispersion_global <- betadisper(metab_distance, metab_meta$Visit)
permdisp_global <- permutest(
  dispersion_global, permutations = permutation_design, pairwise = FALSE
)
write.csv(
  as.data.frame(permdisp_global$tab) %>% rownames_to_column("term"),
  file.path(output_dir, "stool_metabolite_PERMDISP_global.csv"), row.names = FALSE
)

pairwise_profile_tests <- map_dfr(
  combn(c("RE", "HF", "LF"), 2, simplify = FALSE),
  function(pair) {
    take <- metab_meta$Visit %in% pair
    meta_pair <- droplevels(metab_meta[take, , drop = FALSE])
    matrix_pair <- metab_log[take, , drop = FALSE]
    distance_pair <- dist(matrix_pair)
    pair_perm <- permute::how(nperm = 9999)
    permute::setBlocks(pair_perm) <- meta_pair$NID
    a <- adonis2(distance_pair ~ Visit, data = meta_pair, permutations = pair_perm)
    bd <- betadisper(distance_pair, meta_pair$Visit)
    pd <- permutest(bd, permutations = pair_perm, pairwise = FALSE)
    tibble(
      contrast = paste(pair, collapse = " vs "),
      permanova_R2 = a$R2[1], permanova_F = a$F[1], permanova_p = a$`Pr(>F)`[1],
      permdisp_F = pd$tab[1, "F"], permdisp_p = pd$tab[1, "Pr(>F)"]
    )
  }
) %>%
  mutate(
    permanova_q_BH = p.adjust(permanova_p, method = "BH"),
    permdisp_q_BH = p.adjust(permdisp_p, method = "BH")
  )
write.csv(
  pairwise_profile_tests,
  file.path(output_dir, "stool_metabolite_pairwise_PERMANOVA_PERMDISP.csv"),
  row.names = FALSE
)

pcoa <- cmdscale(metab_distance, k = 2, eig = TRUE)
pcoa_variance <- 100 * pcoa$eig / sum(pcoa$eig)
pcoa_df <- as.data.frame(pcoa$points) %>%
  setNames(c("PCoA1", "PCoA2")) %>%
  rownames_to_column("SampleID") %>%
  left_join(metab_meta, by = "SampleID")

loading_fit <- envfit(pcoa$points, metab_log, permutations = 0)
metabolite_loadings <- as.data.frame(scores(loading_fit, display = "vectors"))[, 1:2, drop = FALSE]
names(metabolite_loadings) <- c("PCoA1", "PCoA2")
metabolite_loadings$outcome <- rownames(metabolite_loadings)
arrow_multiplier <- 0.8 * max(abs(pcoa_df$PCoA1), abs(pcoa_df$PCoA2))
top25_loadings <- metabolite_loadings %>%
  mutate(strength = sqrt(PCoA1^2 + PCoA2^2)) %>%
  arrange(desc(strength)) %>% slice_head(n = 25) %>%
  mutate(PCoA1 = PCoA1 * arrow_multiplier,
         PCoA2 = PCoA2 * arrow_multiplier)
write.csv(top25_loadings, file.path(output_dir, "stool_metabolite_PCoA_top25_loadings.csv"), row.names = FALSE)

p_pcoa_visit <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Visit, shape = Sequence)) +
  geom_point(size = 3) +
  geom_segment(data = top25_loadings,
               aes(x = 0, y = 0, xend = PCoA1, yend = PCoA2),
               inherit.aes = FALSE, color = "grey35",
               arrow = arrow(length = grid::unit(0.15, "cm"))) +
  ggrepel::geom_text_repel(data = top25_loadings,
                           aes(PCoA1, PCoA2, label = outcome),
                           inherit.aes = FALSE, size = 2.7, color = "black") +
  coord_fixed() + theme_classic() +
  scale_color_manual(values = c(RE = "#777777", HF = "#1E5B2E", LF = "#9f1c20")) +
  scale_shape_manual(values = shape_map) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pcoa_variance[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance[2]),
       title = "Stool metabolite profiles by diet regimen")
safe_ggsave(file.path(output_dir, "stool_metabolite_PCoA_by_diet.pdf"), p_pcoa_visit, width = 7, height = 7)

p_pcoa_donor <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = NID, shape = Sequence)) +
  geom_point(size = 3) +
  geom_segment(data = top25_loadings,
               aes(x = 0, y = 0, xend = PCoA1, yend = PCoA2),
               inherit.aes = FALSE, color = "grey35",
               arrow = arrow(length = grid::unit(0.15, "cm"))) +
  ggrepel::geom_text_repel(data = top25_loadings,
                           aes(PCoA1, PCoA2, label = outcome),
                           inherit.aes = FALSE, size = 2.7, color = "black") +
  coord_fixed() + theme_classic() +
  scale_color_manual(values = id_colors) +
  scale_shape_manual(values = shape_map) +
  guides(color = guide_legend(ncol = 2)) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pcoa_variance[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance[2]),
       title = "Stool metabolite profiles by participant")
safe_ggsave(file.path(output_dir, "stool_metabolite_PCoA_by_donor.pdf"), p_pcoa_donor, width = 8, height = 8)

# Dispersion boxplot with post-hoc PERMDISP p values printed on the panel.
dispersion_df <- tibble(
  SampleID = names(dispersion_global$distances),
  distance_to_centroid = as.numeric(dispersion_global$distances)
) %>% left_join(metab_meta, by = "SampleID")
permdisp_label <- pairwise_profile_tests %>%
  transmute(label = sprintf("%s: p=%.3g; BH q=%.3g", contrast, permdisp_p, permdisp_q_BH)) %>%
  pull(label) %>% paste(collapse = "\n")
p_dispersion <- ggplot(dispersion_df, aes(Visit, distance_to_centroid, fill = Visit)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.45) +
  geom_jitter(width = 0.08, size = 1.7) + theme_classic() +
  scale_fill_manual(values = c(RE = "#777777", HF = "#1E5B2E", LF = "#9f1c20")) +
  annotate("text", x = 2, y = Inf, label = permdisp_label, vjust = 1.1, size = 3.2) +
  labs(x = NULL, y = "Distance to group centroid",
       title = "Dispersion of stool metabolite profiles") +
  theme(legend.position = "none")
safe_ggsave(file.path(output_dir, "stool_metabolite_PERMDISP_boxplot.pdf"), p_dispersion, width = 7, height = 7)

# Raw quantified concentrations for the 50 strongest LF-HF metabolite results.
top50_metabolite_results <- top50_diet_responsive_metabolites %>%
  transmute(
    outcome = metabolite,
    p_value = raw_p,
    q_value_BH = BH_adjusted_p,
    estimate_log_LF_over_HF = log_fold_change_LF_over_HF,
    loo_max_p
  )
top50_raw <- metabolite_long %>%
  filter(outcome %in% top50_metabolite_results$outcome,
         Visit %in% c("HF", "LF"), quantified, numeric_value > 0) %>%
  mutate(Visit = factor(Visit, levels = c("HF", "LF")))
top50_raw_annotations <- top50_raw %>%
  group_by(outcome) %>%
  summarise(y = max(numeric_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    top50_metabolite_results %>%
      transmute(outcome,
                label = sprintf("LF vs HF: p=%.3g; BH q=%.3g\nLOO max p=%.3g",
                                p_value, q_value_BH, loo_max_p)),
    by = "outcome"
  )
if (nrow(top50_raw) > 0) {
  build_top50 <- function(page) ggplot(top50_raw, aes(Visit, numeric_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25", linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 3) +
    geom_text(data = top50_raw_annotations,
              aes(x = 1.5, y = y, label = label), inherit.aes = FALSE,
              vjust = -0.2, size = 5) +
    ggforce::facet_wrap_paginate(~ outcome, ncol = 3, nrow = 3, page = page, scales = "free_y") + theme_classic() +
    scale_color_manual(values = id_colors) +
    scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Concentration (nmol/g)",
         title = "Top 50 stool metabolites differing between HF and LF") +
    theme(legend.position = "none")
  save_paged_plot(file.path(output_dir, "top50_stool_metabolites_raw_concentrations.pdf"),
         build_top50, n_panels = n_distinct(top50_raw$outcome), per_page = 9, width = 9, height = 9)
}

# Actual (quantified) concentrations of the strongest LF-HF metabolites that are
# also robust to leave-one-participant-out, shown for all three visits (RE, HF, LF)
# with the three-visit omnibus and post hoc results. Selection: BH q < 0.20 in the
# primary model AND LOO max p < 0.05, ranked by raw p, first 25 (fewer if fewer
# qualify). Points are the participant's single concentration per visit (the
# averaging step below is a no-op when there is one value per participant-visit).
top25_loo_metabolite_results <- metabolite_crossover_results %>%
  filter(!is.na(BH_adjusted_p), BH_adjusted_p < 0.20,
         is.finite(loo_max_p), loo_max_p < 0.05) %>%
  arrange(raw_p) %>%
  slice_head(n = 25) %>%
  transmute(
    outcome = metabolite,
    p_value = raw_p,
    q_value_BH = BH_adjusted_p,
    loo_max_p,
    threevisit_omnibus_p, threevisit_omnibus_q_BH,
    threevisit_HF_vs_RE_p, threevisit_HF_vs_RE_q_BH,
    threevisit_LF_vs_RE_p, threevisit_LF_vs_RE_q_BH
  )
message(nrow(top25_loo_metabolite_results),
        " stool metabolites meet BH q < 0.20 and LOO max p < 0.05 (plotted, max 25).")
top25_loo_raw <- metabolite_long %>%
  filter(outcome %in% top25_loo_metabolite_results$outcome,
         Visit %in% c("RE", "HF", "LF"), quantified, numeric_value > 0) %>%
  group_by(outcome, NID, Sequence, Visit) %>%
  summarise(numeric_value = mean(numeric_value), .groups = "drop") %>%
  mutate(
    Visit = factor(Visit, levels = c("RE", "HF", "LF")),
    outcome = factor(outcome, levels = top25_loo_metabolite_results$outcome)
  )
top25_loo_annotations <- top25_loo_raw %>%
  group_by(outcome) %>%
  summarise(y = max(numeric_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    top25_loo_metabolite_results %>%
      mutate(outcome = factor(outcome, levels = top25_loo_metabolite_results$outcome)) %>%
      transmute(
        outcome,
        label = sprintf(
          paste0("Visit effect: p=%.2g; q=%.2g\nHF-RE p=%.2g q=%.2g\nLF-RE p=%.2g q=%.2g\n",
                 "LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g"),
          threevisit_omnibus_p, threevisit_omnibus_q_BH,
          threevisit_HF_vs_RE_p, threevisit_HF_vs_RE_q_BH,
          threevisit_LF_vs_RE_p, threevisit_LF_vs_RE_q_BH,
          p_value, q_value_BH, loo_max_p
        )
      ),
    by = "outcome"
  )
if (nrow(top25_loo_raw) > 0) {
  build_top25_loo <- function(page) ggplot(top25_loo_raw, aes(Visit, numeric_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25",
                 linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 3) +
    geom_text(data = top25_loo_annotations,
              aes(x = 0.6, y = y, label = label), inherit.aes = FALSE,
              hjust = 0, vjust = -0.2, size = 2.6) +
    ggforce::facet_wrap_paginate(~ outcome, ncol = 5, nrow = 5, page = page,
                                 scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.95))) +
    coord_cartesian(clip = "off") + theme_classic() +
    scale_color_manual(values = id_colors) +
    scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Concentration (nmol/g)",
         title = "Top stool metabolites differing between HF and LF (LOO max p < 0.05): RE, HF and LF") +
    theme(legend.position = "none")
  save_paged_plot(
    file.path(output_dir, "top25_LOO_robust_stool_metabolites_actual_values.pdf"),
    build_top25_loo, n_panels = n_distinct(top25_loo_raw$outcome), per_page = 25,
    width = 20, height = 16
  )
}

# ---- Top-25 LOO-robust metabolites: percent difference from each donor's RE --------
# Same subset as the measured-values figure above; percent difference from the donor's
# RE concentration (quantified values only; donors need a positive RE value). Panel
# statistics as for the other relative panels: HF-RE and LF-RE p and BH q from the
# three-visit model (BH across all eligible stool metabolites), LF vs HF p and q from
# the primary crossover model, and LOO max p.
top25_percent <- metabolite_long %>%
  filter(outcome %in% top25_loo_metabolite_results$outcome, Visit %in% c("RE", "HF", "LF"),
         quantified, numeric_value > 0) %>%
  mutate(plot_value = numeric_value) %>%
  select(outcome, NID, Sequence, Visit, plot_value) %>%
  mutate(Visit = factor(Visit, levels = c("RE", "HF", "LF"))) %>%
  pivot_wider(names_from = Visit, values_from = plot_value, names_expand = TRUE) %>%
  filter(!is.na(RE), RE > 0) %>%
  mutate(reference_value = RE) %>%
  pivot_longer(c(RE, HF, LF), names_to = "Visit", values_to = "plot_value") %>%
  filter(!is.na(plot_value)) %>%
  mutate(
    Visit = factor(Visit, levels = c("RE", "HF", "LF")),
    percent_difference_from_RE = 100 * (plot_value / reference_value - 1),
    outcome = factor(outcome, levels = top25_loo_metabolite_results$outcome)
  )
top25_percent_annotations <- top25_percent %>%
  group_by(outcome) %>%
  summarise(y = max(percent_difference_from_RE, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    top25_loo_metabolite_results %>%
      mutate(outcome = factor(outcome, levels = top25_loo_metabolite_results$outcome)) %>%
      transmute(
        outcome,
        label = sprintf(
          paste0("HF-RE p=%.2g q=%.2g\nLF-RE p=%.2g q=%.2g\n",
                 "LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g"),
          threevisit_HF_vs_RE_p, threevisit_HF_vs_RE_q_BH,
          threevisit_LF_vs_RE_p, threevisit_LF_vs_RE_q_BH,
          p_value, q_value_BH, loo_max_p
        )
      ),
    by = "outcome"
  )
if (nrow(top25_percent) > 0) {
  build_top25_percent <- function(page) ggplot(
    top25_percent, aes(Visit, percent_difference_from_RE, group = NID)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25",
                 linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 3) +
    geom_text(data = top25_percent_annotations,
              aes(x = 0.6, y = y, label = label), inherit.aes = FALSE,
              hjust = 0, vjust = -0.1, size = 2.6, lineheight = 0.95) +
    ggforce::facet_wrap_paginate(~ outcome, ncol = 5, nrow = 5, page = page,
                                 scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.8))) +
    coord_cartesian(clip = "off") + theme_classic() +
    scale_color_manual(values = id_colors) +
    scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "% difference from participant RE",
         title = "Top stool metabolites (LOO max p < 0.05) relative to RE") +
    theme(legend.position = "none")
  save_paged_plot(
    file.path(output_dir, "top25_LOO_robust_stool_metabolites_percent_difference_from_RE.pdf"),
    build_top25_percent, n_panels = n_distinct(top25_percent$outcome), per_page = 25,
    width = 20, height = 16
  )
}

# ---- Selected metabolites as percent difference from participant RE ----------
selected_metabolites <- c(
  "Propionate", "Butyrate", "Nicotinate", "Pantothenate", "Pyridoxamine", "DCA"
)
selected_lookup <- metabolite_long %>%
  distinct(outcome) %>%
  mutate(match_name = str_to_lower(str_trim(outcome))) %>%
  filter(match_name %in% str_to_lower(selected_metabolites))
if (nrow(selected_lookup) < length(selected_metabolites)) {
  warning("Some requested selected metabolites were not found by exact compound name: ",
          paste(setdiff(str_to_lower(selected_metabolites), selected_lookup$match_name), collapse = ", "))
}

selected_percent <- metabolite_long %>%
  # Quantified values only (N.D. excluded, no substitution), the same values as the
  # top-25 LOO-robust figure and the three-visit tests.
  filter(outcome %in% selected_lookup$outcome, Visit %in% c("RE", "HF", "LF"),
         quantified, numeric_value > 0) %>%
  mutate(plot_value = numeric_value) %>%
  select(outcome, NID, Sequence, Visit, plot_value) %>%
  mutate(Visit = factor(Visit, levels = c("RE", "HF", "LF"))) %>%
  pivot_wider(names_from = Visit, values_from = plot_value, names_expand = TRUE) %>%
  filter(!is.na(RE), RE > 0) %>%
  mutate(reference_value = RE) %>%
  pivot_longer(c(RE, HF, LF), names_to = "Visit", values_to = "plot_value") %>%
  filter(!is.na(plot_value)) %>%
  mutate(
    Visit = factor(Visit, levels = c("RE", "HF", "LF")),
    percent_difference_from_RE = 100 * (plot_value / reference_value - 1)
  )

# A mixed model on log concentration supplies HF-vs-RE, LF-vs-RE and HF-vs-LF
# tests. Testing plotted RE values against zero would be invalid because RE is
# zero by construction after normalization.
selected_visit_tests <- selected_percent %>%
  group_by(outcome) %>%
  group_modify(~ {
    d <- .x %>% filter(plot_value > 0) %>%
      mutate(log_value = log(plot_value),
             Period2 = as.numeric((Sequence == "H2L" & Visit == "LF") |
                                    (Sequence == "L2H" & Visit == "HF")))
    tryCatch({
      fit <- lmerTest::lmer(log_value ~ Visit + Period2 + Sequence + (1 | NID), data = d, REML = TRUE)
      em <- emmeans::emmeans(fit, ~ Visit, lmer.df = "satterthwaite")
      as.data.frame(emmeans::contrast(
        em,
        method = list(
          "HF - RE" = c(-1, 1, 0),
          "LF - RE" = c(-1, 0, 1),
          "LF - HF" = c(0, -1, 1)
        ),
        adjust = "none"
      )) %>%
        transmute(contrast, estimate_log = estimate, SE, df,
                  statistic = t.ratio, p_value = p.value,
                  n_participants = n_distinct(d$NID))
    }, error = function(e) {
      tibble(contrast = c("HF - RE", "LF - RE", "LF - HF"),
             estimate_log = NA_real_, SE = NA_real_, df = NA_real_,
             statistic = NA_real_, p_value = NA_real_,
             n_participants = n_distinct(d$NID))
    })
  }) %>% ungroup() %>%
  group_by(contrast) %>% mutate(q_value_BH = p.adjust(p_value, method = "BH")) %>%
  ungroup()
write.csv(selected_visit_tests, file.path(output_dir, "selected_metabolite_visit_tests.csv"), row.names = FALSE)

# Panel statistics (p and BH q per contrast, as for the systemic markers): taken
# from the three-visit sample-level model (Visit + Period2 + Sequence, REML,
# Satterthwaite; BH across all eligible stool metabolites). Metabolites without a
# three-visit result fall back to the selected-set test above (BH across the
# selected metabolites only).
selected_stats <- metabolite_three_visit %>%
  left_join(
    metabolite_crossover_results %>%
      select(metabolite, primary_p = raw_p, primary_q = BH_adjusted_p, loo_max_p),
    by = "metabolite"
  ) %>%
  transmute(
    outcome = metabolite,
    label = sprintf(
      paste0("HF-RE p=%.2g q=%.2g\nLF-RE p=%.2g q=%.2g\n",
             "LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g"),
      threevisit_HF_vs_RE_p, threevisit_HF_vs_RE_q_BH,
      threevisit_LF_vs_RE_p, threevisit_LF_vs_RE_q_BH,
      primary_p, primary_q, loo_max_p
    ),
    has_three_visit = is.finite(threevisit_HF_vs_RE_p)
  ) %>%
  filter(has_three_visit) %>%
  select(outcome, label)
selected_fallback <- selected_visit_tests %>%
  mutate(line = sprintf("%s p=%.2g q=%.2g", sub(" - ", "-", contrast), p_value, q_value_BH)) %>%
  group_by(outcome) %>% summarise(label_fb = paste(line, collapse = "\n"), .groups = "drop")
selected_annotations <- selected_percent %>%
  group_by(outcome) %>%
  summarise(y = max(percent_difference_from_RE, na.rm = TRUE), .groups = "drop") %>%
  left_join(selected_stats, by = "outcome") %>%
  left_join(selected_fallback, by = "outcome") %>%
  mutate(label = coalesce(label, label_fb)) %>%
  select(outcome, y, label)

build_selected <- function(page) ggplot(
  selected_percent,
  aes(Visit, percent_difference_from_RE, group = NID)
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
  geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25", linewidth = 0.4, outlier.shape = NA) +
  geom_point(aes(color = NID, shape = Sequence), size = 3.6) +
  geom_text(data = selected_annotations,
            aes(x = 0.6, y = y, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = -0.1, size = 3.6, lineheight = 0.95) +
  ggforce::facet_wrap_paginate(~ outcome, ncol = 3, nrow = 3, page = page, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.8))) +
  coord_cartesian(clip = "off") + theme_classic() +
  scale_color_manual(values = id_colors) +
  scale_shape_manual(values = shape_map) +
  labs(x = NULL, y = "% difference from participant RE",
       title = "Selected stool metabolites relative to RE") +
  theme(legend.position = "none")
save_paged_plot(file.path(output_dir, "selected_metabolites_percent_difference_from_RE.pdf"),
       build_selected, n_panels = n_distinct(selected_percent$outcome), per_page = 9, width = 9, height = 9)

# ---- Selected metabolites: measured (quantified) concentrations -----------------
# Same metabolites as the relative-to-RE figure, shown as measured values at RE, HF
# and LF (N.D. excluded, no substitution), with the same statistics as the actual-
# value panels of the systemic markers: LF vs HF raw p, BH q and LOO max p from the
# primary crossover model, plus the three-visit omnibus and the HF-RE / LF-RE
# contrasts (BH across all eligible stool metabolites).
selected_actual <- metabolite_long %>%
  filter(outcome %in% selected_lookup$outcome, Visit %in% c("RE", "HF", "LF"),
         quantified, numeric_value > 0) %>%
  group_by(outcome, NID, Sequence, Visit) %>%
  summarise(numeric_value = mean(numeric_value), .groups = "drop") %>%
  mutate(
    Visit = factor(Visit, levels = c("RE", "HF", "LF")),
    outcome = factor(outcome, levels = unique(selected_lookup$outcome))
  )
selected_actual_stats <- metabolite_three_visit %>%
  left_join(
    metabolite_crossover_results %>%
      select(metabolite, primary_p = raw_p, primary_q = BH_adjusted_p, loo_max_p),
    by = "metabolite"
  ) %>%
  transmute(
    outcome = metabolite,
    label = sprintf(
      paste0("Visit effect: p=%.2g; q=%.2g\nHF-RE p=%.2g q=%.2g\nLF-RE p=%.2g q=%.2g\n",
             "LF vs HF: p=%.3g; q=%.3g\nLOO max p=%.3g"),
      threevisit_omnibus_p, threevisit_omnibus_q_BH,
      threevisit_HF_vs_RE_p, threevisit_HF_vs_RE_q_BH,
      threevisit_LF_vs_RE_p, threevisit_LF_vs_RE_q_BH,
      primary_p, primary_q, loo_max_p
    )
  )
selected_actual_annotations <- selected_actual %>%
  group_by(outcome) %>%
  summarise(y = max(numeric_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    selected_actual_stats %>%
      mutate(outcome = factor(outcome, levels = levels(selected_actual$outcome))),
    by = "outcome"
  ) %>%
  mutate(label = if_else(is.na(label), "Statistics not available", label))
if (nrow(selected_actual) > 0) {
  build_selected_actual <- function(page) ggplot(selected_actual, aes(Visit, numeric_value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.25, alpha = 0.8) +
    geom_boxplot(aes(group = Visit), width = 0.5, fill = NA, colour = "grey25",
                 linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(color = NID, shape = Sequence), size = 3.6) +
    geom_text(data = selected_actual_annotations,
              aes(x = 0.6, y = y, label = label), inherit.aes = FALSE,
              hjust = 0, vjust = -0.1, size = 3.6, lineheight = 0.95) +
    ggforce::facet_wrap_paginate(~ outcome, ncol = 3, nrow = 3, page = page, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.95))) +
    coord_cartesian(clip = "off") + theme_classic() +
    scale_color_manual(values = id_colors) +
    scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = "Concentration (nmol/g)",
         title = "Selected stool metabolites: measured values") +
    theme(legend.position = "none")
  save_paged_plot(file.path(output_dir, "selected_metabolites_actual_values.pdf"),
                  build_selected_actual, n_panels = n_distinct(selected_actual$outcome),
                  per_page = 9, width = 9, height = 9)
}

combined_visit_summary <- bind_rows(
  systemic_summary,
  make_visit_summary(fecal_long %>% transmute(
    outcome, Visit = normalize_visit(VISITCODE), numeric_value,
    row_llod = row_dl, row_ulod = NA_real_, below_llod = censored,
    above_ulod = FALSE, quantified = detected,
    missing = !detected & !censored
  ), "Stool biomarker/enzyme"),
  metabolite_summary
)
write.csv(
  combined_visit_summary,
  file.path(output_dir, "all_readouts_visit_summary.csv"), row.names = FALSE
)

# =============================================================================
# 6. Donor-level taxon-response correlations with functional readouts
# =============================================================================
correlation_dir <- file.path(output_dir, "taxon_marker_correlations")
dir.create(correlation_dir, recursive = TRUE, showWarnings = FALSE)

microbiome_output_dir <- file.path(output_root, "metagenomic_analysis")
maaslin_output_dir <- file.path(microbiome_output_dir, "maaslin3")
required_microbiome_files <- c(
  # Tidy long file (contains p-values, model_id, prevalence); the wide S10
  # table is a presentation layout and is not used for selection.
  maaslin = file.path(maaslin_output_dir, "maaslin3_diet_effects_table_S10_long.csv"),
  filter = file.path(maaslin_output_dir, "maaslin3_taxon_filter.csv"),
  abundance = file.path(microbiome_output_dir, "participant_period_mean_relative_abundance.csv"),
  metadata = file.path(microbiome_output_dir, "participant_period_profile_metadata.csv"),
  shannon = file.path(microbiome_output_dir, "alpha_diversity_all_visit_participant_means.csv")
)
missing_microbiome_files <- required_microbiome_files[!file.exists(required_microbiome_files)]
if (length(missing_microbiome_files) > 0) {
  stop(
    "Run 04_microbiome_crossover_reanalysis.R first; missing correlation inputs: ",
    paste(missing_microbiome_files, collapse = ", ")
  )
}

maaslin_diet <- read.csv(
  required_microbiome_files[["maaslin"]], check.names = FALSE,
  stringsAsFactors = FALSE
)
taxon_filter <- read.csv(
  required_microbiome_files[["filter"]], check.names = FALSE,
  stringsAsFactors = FALSE
)

# The Table S10 export can be wide: one block of columns per model, suffixed
# by model (e.g. coef_primary_log, model_id_primary_log). Reshape to one row
# per feature x model with unsuffixed column names. No-op if already long.
if (!"model_id" %in% names(maaslin_diet)) {
  model_id_cols <- grep("^model_id_", names(maaslin_diet), value = TRUE)
  if (length(model_id_cols) == 0) {
    stop("MaAsLin diet table has neither model_id nor model_id_<model> columns. ",
         "Available columns: ", paste(names(maaslin_diet), collapse = ", "))
  }
  model_suffixes <- sub("^model_id_", "", model_id_cols)
  # Assign each column to its longest matching model suffix (if any).
  col_suffix <- vapply(names(maaslin_diet), function(nm) {
    hits <- model_suffixes[endsWith(nm, paste0("_", model_suffixes))]
    if (length(hits) == 0) NA_character_ else hits[which.max(nchar(hits))]
  }, character(1))
  shared_cols <- names(maaslin_diet)[is.na(col_suffix)]
  maaslin_diet <- bind_rows(lapply(model_suffixes, function(s) {
    cols <- names(maaslin_diet)[!is.na(col_suffix) & col_suffix == s]
    block <- maaslin_diet[, c(shared_cols, cols), drop = FALSE]
    names(block) <- c(shared_cols, sub(paste0("_", s, "$"), "", cols))
    block
  })) %>%
    filter(!is.na(model_id))
  message("Reshaped wide MaAsLin table to long: ", nrow(maaslin_diet),
          " feature x model rows; models: ",
          paste(unique(maaslin_diet$model_id), collapse = ", "))
}

# MaAsLin3 reports coefficient-specific and joint-test p-values separately.
# For the specific diet coefficient (LF versus HF), use the individual values.
# Keep this normalization conditional so the section is safe to rerun.
if (!"pval" %in% names(maaslin_diet) &&
    "pval_individual" %in% names(maaslin_diet)) {
  names(maaslin_diet)[names(maaslin_diet) == "pval_individual"] <- "pval"
}
if (!"qval" %in% names(maaslin_diet) &&
    "qval_individual" %in% names(maaslin_diet)) {
  names(maaslin_diet)[names(maaslin_diet) == "qval_individual"] <- "qval"
}

required_maaslin_cols <- c("feature", "model_id", "pval")
if (!all(required_maaslin_cols %in% names(maaslin_diet))) {
  stop(
    "MaAsLin diet table lacks: ",
    paste(setdiff(required_maaslin_cols, names(maaslin_diet)), collapse = ", "),
    ". Available columns: ", paste(names(maaslin_diet), collapse = ", ")
  )
}
maaslin_diet$pval <- suppressWarnings(as.numeric(maaslin_diet$pval))
if ("qval" %in% names(maaslin_diet)) {
  maaslin_diet$qval <- suppressWarnings(as.numeric(maaslin_diet$qval))
}
if (all(is.na(maaslin_diet$pval))) {
  stop("All coefficient-specific MaAsLin diet p-values are missing or non-numeric.")
}
if (any(maaslin_diet$pval < 0 | maaslin_diet$pval > 1, na.rm = TRUE)) {
  stop("Some coefficient-specific MaAsLin diet p-values fall outside 0-1.")
}
if (!all(c("taxon", "participant_prevalence") %in% names(taxon_filter))) {
  stop("maaslin3_taxon_filter.csv lacks taxon or participant_prevalence.")
}

# The exported MaAsLin diet table may already contain the participant-level
# prevalence annotations. Join only annotations that are genuinely absent;
# otherwise dplyr creates .x/.y columns and participant_prevalence disappears.
maaslin_selection_data <- maaslin_diet
annotation_cols <- c(
  "participant_prevalence",
  "mean_abundance_among_prevalent_participants"
)
missing_annotation_cols <- setdiff(annotation_cols, names(maaslin_selection_data))
if (length(missing_annotation_cols) > 0) {
  maaslin_selection_data <- maaslin_selection_data %>%
    left_join(
      taxon_filter %>%
        select(taxon, all_of(missing_annotation_cols)) %>%
        distinct(taxon, .keep_all = TRUE),
      by = c("feature" = "taxon")
    )
}
if (!all(annotation_cols %in% names(maaslin_selection_data))) {
  stop(
    "MaAsLin selection data lack: ",
    paste(setdiff(annotation_cols, names(maaslin_selection_data)), collapse = ", ")
  )
}

selected_taxa <- maaslin_selection_data %>%
  filter(model_id == "primary_log", pval < 0.05) %>%
  filter(participant_prevalence > 0.50) %>%
  group_by(feature) %>% slice_min(pval, n = 1, with_ties = FALSE) %>%
  ungroup()
if (nrow(selected_taxa) == 0) {
  stop("No primary MaAsLin taxa met raw p < 0.05 and participant prevalence >50%.")
}
write.csv(
  selected_taxa,
  file.path(correlation_dir, "selected_maaslin_taxa_for_correlations.csv"),
  row.names = FALSE
)

period_abundance <- read.csv(
  required_microbiome_files[["abundance"]], row.names = 1,
  check.names = FALSE, stringsAsFactors = FALSE
)
period_metadata <- read.csv(
  required_microbiome_files[["metadata"]], check.names = FALSE,
  stringsAsFactors = FALSE
)
if (!all(c("ProfileID", "NID", "Diet") %in% names(period_metadata))) {
  stop("Participant-period metadata lacks ProfileID, NID, or Diet.")
}
period_metadata <- period_metadata[match(rownames(period_abundance), period_metadata$ProfileID), ]
if (anyNA(period_metadata$ProfileID)) stop("Could not align taxon profiles with metadata.")
correlation_taxa <- intersect(selected_taxa$feature, colnames(period_abundance))
if (length(correlation_taxa) == 0) stop("Selected MaAsLin taxa are absent from period profiles.")

taxon_period_long <- as.data.frame(
  period_abundance[, correlation_taxa, drop = FALSE], check.names = FALSE
) %>%
  rownames_to_column("ProfileID") %>%
  left_join(period_metadata %>% select(ProfileID, NID, Diet), by = "ProfileID") %>%
  pivot_longer(all_of(correlation_taxa), names_to = "taxon", values_to = "abundance") %>%
  # Profiles are proportions; convert to percent so the fixed +1 pseudocount
  # (TAXON_PSEUDOCOUNT) is on the percent scale.
  mutate(abundance = 100 * abundance)

taxon_lfc <- taxon_period_long %>%
  select(NID, Diet, taxon, abundance) %>%
  pivot_wider(names_from = Diet, values_from = abundance, names_expand = TRUE) %>%
  filter(!is.na(HF), !is.na(LF)) %>%
  mutate(pseudocount = TAXON_PSEUDOCOUNT, taxon_log2FC_LF_over_HF = log2((LF + TAXON_PSEUDOCOUNT) / (HF + TAXON_PSEUDOCOUNT))) %>%
  select(NID, taxon, taxon_log2FC_LF_over_HF, pseudocount)
write.csv(taxon_lfc, file.path(correlation_dir, "donor_taxon_log2FC_LF_over_HF.csv"), row.names = FALSE)

make_marker_features <- function(data, prelogged = character()) {
  visit_means <- data %>%
    filter(Visit %in% c("RE", "HF", "HW", "LF", "LW"),
           is.finite(marker_value)) %>%
    group_by(NID, marker, marker_domain, Visit) %>%
    summarise(marker_value = mean(marker_value), .groups = "drop")

  visit_means %>%
    group_by(NID, marker, marker_domain) %>%
    summarise(
      HF = if (any(Visit == "HF")) first(marker_value[Visit == "HF"]) else NA_real_,
      LF = if (any(Visit == "LF")) first(marker_value[Visit == "LF"]) else NA_real_,
      RW = if (any(Visit %in% c("RE", "HW", "LW")))
        mean(marker_value[Visit %in% c("RE", "HW", "LW")], na.rm = TRUE) else NA_real_,
      n_RW_visits = sum(Visit %in% c("RE", "HW", "LW")),
      .groups = "drop"
    ) %>%
    mutate(
      marker_log2FC_LF_over_HF = case_when(
        marker %in% prelogged & is.finite(HF) & is.finite(LF) ~
          (LF - HF) * log2(GH101_LOG_BASE),
        HF > 0 & LF > 0 ~ log2(LF / HF),
        TRUE ~ NA_real_
      )
    ) %>%
    pivot_longer(
      cols = c(marker_log2FC_LF_over_HF, RW),
      names_to = "marker_metric", values_to = "marker_value"
    ) %>%
    mutate(
      marker_metric = recode(
        marker_metric,
        marker_log2FC_LF_over_HF = "log2FC_LF_over_HF",
        RW = "RW_average"
      ),
      marker_variable = paste(marker_domain, marker, marker_metric, sep = " | ")
    ) %>%
    filter(is.finite(marker_value))
}

# Table S6: use the same deterministic BDL/ULOD values used in systemic plots.
systemic_marker_features <- systemic_plot_data %>%
  transmute(NID = as.character(NID), marker = outcome,
            marker_domain = "Table S6 systemic", Visit = as.character(Visit),
            marker_value = plot_value) %>%
  make_marker_features()

# Tables S7/S12: known limits use DL/sqrt(2); GH101 uses the empirical threshold
# on its existing log-intensity scale; technical NA values remain missing.
fecal_correlation_values <- fecal_long %>%
  mutate(
    Visit = normalize_visit(VISITCODE),
    marker_value = case_when(
      detected ~ numeric_value,
      censored & outcome == "GH101_LOG-INT" ~
        row_dl + log(1 / sqrt(2)) / log(GH101_LOG_BASE),
      censored & !is.na(row_dl) ~ row_dl / sqrt(2),
      TRUE ~ NA_real_
    ),
    marker_domain = case_when(
      outcome %in% s7_outcomes ~ "Table S7 stool/inflammation/GH101",
      outcome %in% s12_outcomes ~ "Table S12 enzyme activity",
      TRUE ~ "Other fecal readout"
    )
  ) %>%
  transmute(NID = as.character(NID), marker = outcome, marker_domain,
            Visit, marker_value)
fecal_marker_features <- make_marker_features(
  fecal_correlation_values, prelogged = "GH101_LOG-INT"
)

# Table S8: N.D. uses empirical minimum/sqrt(2) only for descriptive
# correlations and ordination. This is not an assay LOD. The primary abundance
# model is quantified-only; detection is analysed separately. Technical NA
# remains missing.
metabolite_marker_features <- metabolite_long %>%
  transmute(NID = as.character(NID), marker = outcome,
            marker_domain = "Table S8 stool metabolite", Visit,
            marker_value = ordination_value) %>%
  make_marker_features()

# Table S7 predicted microbial load. True missing entries remain missing.
predicted_load_outcomes <- c("PREDICTED_LOAD_1", "PREDICTED_LOAD_2")
missing_load_columns <- setdiff(predicted_load_outcomes, names(table_s7))
if (length(missing_load_columns) > 0L) {
  stop("Table S7 lacks predicted-load columns: ",
       paste(missing_load_columns, collapse = ", "))
}
predicted_load_values <- table_s7 %>%
  transmute(
    SampleID = trimws(as.character(NID_VISIT_DAY)),
    across(all_of(predicted_load_outcomes), as.character)
  ) %>%
  pivot_longer(all_of(predicted_load_outcomes),
               names_to = "marker", values_to = "raw_marker_value") %>%
  extract(
    SampleID, into = c("NID", "Visit_raw", "Day"),
    regex = "^([0-9]+)_(REF|RE|HFD|HF|HFW|HW|LFD|LF|LFW|LW)_([0-9]+)$",
    remove = FALSE
  ) %>%
  mutate(
    Visit = normalize_visit(Visit_raw),
    marker_value = suppressWarnings(as.numeric(
      str_replace_all(trimws(raw_marker_value), ",", ".")
    )),
    marker_domain = "Table S7 predicted microbial load"
  ) %>%
  filter(!is.na(NID), is.finite(marker_value)) %>%
  select(NID, marker, marker_domain, Visit, marker_value)
predicted_load_marker_features <- make_marker_features(predicted_load_values)

# Table S7 BSS and READS (predicted load is handled above): sample-level values,
# days within a visit averaged downstream; no censoring, technical NA stays missing.
s7_extra_values <- s7_extra_long %>%
  transmute(
    NID = as.character(NID), marker = outcome,
    marker_domain = "Table S7 stool measures",
    Visit = normalize_visit(VISITCODE),
    marker_value = if_else(detected, numeric_value, NA_real_)
  )
s7_extra_marker_features <- s7_extra_values %>%
  filter(marker %in% c("BSS", "READS")) %>%
  make_marker_features()

# Shannon diversity from the existing participant-period microbiome analysis.
shannon_values <- read.csv(
  required_microbiome_files[["shannon"]],
  check.names = FALSE, stringsAsFactors = FALSE
)
required_shannon_columns <- c("NID", "StudyPeriod", "Shannon")
if (!all(required_shannon_columns %in% names(shannon_values))) {
  stop("Shannon file lacks: ",
       paste(setdiff(required_shannon_columns, names(shannon_values)),
             collapse = ", "))
}
shannon_marker_features <- shannon_values %>%
  transmute(
    NID = as.character(NID),
    marker = "Shannon",
    marker_domain = "Metagenomic alpha diversity",
    Visit = normalize_visit(StudyPeriod),
    marker_value = suppressWarnings(as.numeric(Shannon))
  ) %>%
  filter(is.finite(marker_value)) %>%
  make_marker_features()

# Table S11 CAZy/SulfAtlas family profiles. Days within visits are averaged.
# log2FC uses a fixed +1 pseudocount (same as taxon log2FC)
# as a single assay-scale pseudocount. R/W is the untransformed equal-weight
# mean of the participant's RE, HW and LW visit means.
table_s11 <- read_sheet_table("Table S11", skip = 3)
names(table_s11)[1] <- "feature_family"
# Column B ("Tool") names the annotation tool for each family. It is appended
# to the family label so the same family called by different tools stays
# distinct, e.g. "GH101 [dbCAN]".
names(table_s11)[2] <- "Tool"
table_s11 <- table_s11 %>%
  filter(!is.na(feature_family), trimws(as.character(feature_family)) != "") %>%
  mutate(
    Tool = trimws(as.character(Tool)),
    Tool = if_else(is.na(Tool) | Tool == "", "unspecified", Tool)
  )
# Use HUMAnN-derived families only; dbCAN/CAZy and SulfAtlas rows are removed.
write.csv(
  table_s11 %>% count(Tool, name = "n_families"),
  file.path(correlation_dir, "table_S11_tool_counts_before_humann_filter.csv"),
  row.names = FALSE
)
table_s11 <- table_s11 %>% filter(str_detect(str_to_lower(Tool), "humann"))
if (nrow(table_s11) == 0L) {
  stop("No Table S11 rows with Tool = HUMAnN; see table_S11_tool_counts_before_humann_filter.csv")
}
if (anyDuplicated(paste(trimws(as.character(table_s11$feature_family)), table_s11$Tool))) {
  stop("Table S11 contains duplicated CAZy/SulfAtlas family + Tool combinations.")
}
s11_sample_columns <- names(table_s11)[str_detect(
  names(table_s11),
  "^[0-9]+_(REF|RE|HFD|HF|HFW|HW|LFD|LF|LFW|LW)_[0-9]+$"
)]
if (length(s11_sample_columns) == 0L) {
  stop("No NID_VISIT_DAY sample columns were recognized in Table S11.")
}
s11_long <- table_s11 %>%
  select(feature_family, Tool, all_of(s11_sample_columns)) %>%
  pivot_longer(all_of(s11_sample_columns),
               names_to = "SampleID", values_to = "raw_abundance") %>%
  extract(
    SampleID, into = c("NID", "Visit_raw", "Day"),
    regex = "^([0-9]+)_(REF|RE|HFD|HF|HFW|HW|LFD|LF|LFW|LW)_([0-9]+)$",
    remove = FALSE
  ) %>%
  mutate(
    marker = paste0(trimws(as.character(feature_family)), " [", Tool, "]"),
    Visit = normalize_visit(Visit_raw),
    abundance = suppressWarnings(as.numeric(
      str_replace_all(trimws(as.character(raw_abundance)), ",", ".")
    ))
  )
s11_unparsed <- s11_long %>%
  filter(
    !is.na(raw_abundance),
    trimws(as.character(raw_abundance)) != "",
    !is.finite(abundance)
  ) %>%
  distinct(marker, raw_abundance)
if (nrow(s11_unparsed) > 0L) {
  write.csv(
    s11_unparsed,
    file.path(correlation_dir, "table_S11_unparsed_values.csv"),
    row.names = FALSE
  )
  stop("Unparsed Table S11 values found; see table_S11_unparsed_values.csv")
}
s11_long <- s11_long %>%
  filter(!is.na(NID), is.finite(abundance))
s11_positive_values <- s11_long$abundance[
  is.finite(s11_long$abundance) & s11_long$abundance > 0
]
if (length(s11_positive_values) == 0L) {
  stop("Table S11 has no positive CAZy/SulfAtlas family values.")
}
s11_pseudocount <- S11_PSEUDOCOUNT
s11_visit_means <- s11_long %>%
  group_by(NID, marker, Visit) %>%
  summarise(abundance = mean(abundance), .groups = "drop")
s11_marker_features <- s11_visit_means %>%
  group_by(NID, marker) %>%
  summarise(
    HF = if (any(Visit == "HF")) first(abundance[Visit == "HF"]) else NA_real_,
    LF = if (any(Visit == "LF")) first(abundance[Visit == "LF"]) else NA_real_,
    RW = if (any(Visit %in% c("RE", "HW", "LW")))
      mean(abundance[Visit %in% c("RE", "HW", "LW")], na.rm = TRUE) else NA_real_,
    .groups = "drop"
  ) %>%
  mutate(
    marker_domain = "Table S11 CAZy/SulfAtlas family",
    marker_log2FC_LF_over_HF =
      log2((LF + s11_pseudocount) / (HF + s11_pseudocount))
  ) %>%
  pivot_longer(c(marker_log2FC_LF_over_HF, RW),
               names_to = "marker_metric", values_to = "marker_value") %>%
  mutate(
    marker_metric = recode(
      marker_metric,
      marker_log2FC_LF_over_HF = "log2FC_LF_over_HF",
      RW = "RW_average"
    ),
    marker_variable = paste(marker_domain, marker, marker_metric, sep = " | ")
  ) %>%
  filter(is.finite(marker_value))
write.csv(
  tibble(
    pseudocount = s11_pseudocount,
    definition = "fixed +1 pseudocount"
  ),
  file.path(correlation_dir, "table_S11_correlation_pseudocount.csv"),
  row.names = FALSE
)

# ---- GH101 across DNA (HUMAnN CoPM), RNA and protein --------------------------
# (b) DNA: Table S11 GH101 (HUMAnN), counts per million reads, bars = mean +/- SE
#     per visit and day, dots = participants; brackets = BH-adjusted p < 0.05 for the
#     pre-selected comparisons (HF, HW, LF, LW vs RE; LF vs HF).
# (c) RNA: Table S7 GH101_RNA_dCt_visit_avg across all visits. NA = sample not
#     run / failed QC (dropped); BDL (formerly ND) = below detection / not detected
#     (plotted and tested at the
#     lowest detected value / sqrt(2), a display/testing substitute only).
# (d) Protein: GH101_LOG-INT (HF vs LF); bracket p = left-censored mixed model.
# DNA and RNA tests: repeated-measures mixed model across RE/HF/HW/LF/LW on
# participant-visit values (log scale; DNA uses CoPM + the S11 pseudocount),
# post hoc contrasts; the five pre-selected comparisons are BH-corrected (see below).
gh101_visit_fill <- c(RE = "#777777", HF = "#1E5B2E", HW = "#9ab7a1",
                      LF = "#9f1c20", LW = "#d8a1a3")
gh101_sequence <- fecal_participant_sequence %>% mutate(NID = as.character(NID))

gh101_brackets <- function(posthoc, positions, ymax, step, p_cutoff = 0.05,
                           exclude_contrasts = character()) {
  posthoc %>%
    filter(!contrast %in% exclude_contrasts, is.finite(p_value), p_value < p_cutoff) %>%
    mutate(parts = strsplit(contrast, " - ", fixed = TRUE),
           v2 = vapply(parts, `[`, character(1), 1),
           v1 = vapply(parts, `[`, character(1), 2),
           x1 = positions[v1], x2 = positions[v2],
           xmin = pmin(x1, x2), xmax = pmax(x1, x2), span = xmax - xmin,
           label = formatC(p_value, digits = 2, format = "g")) %>%
    arrange(span, xmin) %>%
    mutate(k = row_number(), y = ymax + k * step)
}

# Pre-selected comparisons shown as brackets on the DNA and RNA all-visit figures (all
# from the all-visit mixed model): HF, HW, LF and LW vs RE, and LF vs HF. BH is applied
# across these five comparisons (one family per readout); the p_value column of the
# returned table holds the BH-adjusted p, and the raw p is kept in p_raw.
GH101_PRESELECTED <- c("HF - RE", "HW - RE", "LF - RE", "LW - RE", "LF - HF")
gh101_preselected_q <- function(posthoc) {
  posthoc %>%
    filter(contrast %in% GH101_PRESELECTED) %>%
    mutate(p_raw = p_value, p_value = p.adjust(p_value, method = "BH"))
}

# ---- (b) DNA ---------------------------------------------------------------------
gh101_dna <- s11_long %>%
  filter(toupper(trimws(as.character(feature_family))) == "GH101") %>%
  mutate(NID = as.character(NID), Day = suppressWarnings(as.numeric(Day)),
         Visit = factor(Visit, levels = five_visit_levels)) %>%
  filter(!is.na(Visit), is.finite(Day), is.finite(abundance)) %>%
  left_join(gh101_sequence, by = "NID") %>%
  mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")))
gh101_dna_tests <- NULL
if (nrow(gh101_dna) > 0L) {
  gh101_dna_visit <- gh101_dna %>%
    group_by(NID, Sequence, Visit) %>%
    summarise(plot_value = mean(abundance) + s11_pseudocount, .groups = "drop") %>%
    mutate(outcome = "GH101 DNA (HUMAnN CoPM)")
  gh101_dna_tests <- five_visit_tests(gh101_dna_visit, "GH101 DNA (HUMAnN CoPM)")
  n_days <- n_distinct(gh101_dna$Day)
  day_levels <- sort(unique(gh101_dna$Day))
  gh101_dna <- gh101_dna %>%
    mutate(xpos = (as.integer(Visit) - 1) * (n_days + 1) + match(Day, day_levels),
           log_copm = log10(abundance + s11_pseudocount))
  gh101_dna_bars <- gh101_dna %>%
    group_by(Visit, Day, xpos) %>%
    summarise(mean_value = mean(log_copm), se = sd(log_copm) / sqrt(n()),
              .groups = "drop") %>%
    mutate(se = coalesce(se, 0))
  gh101_dna_centers <- tibble(
    Visit = five_visit_levels, vi = seq_along(five_visit_levels)
  ) %>% mutate(center = (vi - 1) * (n_days + 1) + (n_days + 1) / 2)
  dna_ymax <- max(gh101_dna$log_copm, na.rm = TRUE)
  dna_step <- 0.09 * dna_ymax
  dna_positions <- setNames(gh101_dna_centers$center, gh101_dna_centers$Visit)
  dna_brackets <- gh101_brackets(gh101_preselected_q(gh101_dna_tests$posthoc), dna_positions,
                                 dna_ymax * 1.03, dna_step)
  dna_top <- dna_ymax * 1.03 + (nrow(dna_brackets) + 2) * dna_step
  dna_omnibus <- gh101_dna_tests$omnibus$omnibus_p[1]
  p_gh101_dna <- ggplot() +
    geom_col(data = gh101_dna_bars, aes(xpos, mean_value, fill = Visit), width = 0.8) +
    geom_errorbar(data = gh101_dna_bars,
                  aes(xpos, ymin = mean_value - se, ymax = mean_value + se), width = 0.25) +
    geom_jitter(data = gh101_dna, aes(xpos, log_copm), width = 0.15, height = 0, size = 1) +
    geom_segment(data = dna_brackets, aes(x = xmin, xend = xmax, y = y, yend = y)) +
    geom_text(data = dna_brackets, aes(x = (xmin + xmax) / 2, y = y, label = label),
              vjust = -0.4, size = 3) +
    geom_text(data = gh101_dna_centers, aes(x = center, y = -0.1 * dna_top, label = Visit),
              vjust = 1, size = 4) +
    scale_x_continuous(breaks = gh101_dna_bars$xpos, labels = gh101_dna_bars$Day) +
    scale_fill_manual(values = gh101_visit_fill) +
    coord_cartesian(ylim = c(0, dna_top), clip = "off") +
    labs(x = NULL, y = sprintf("log10(CoPM + %g)", s11_pseudocount),
         title = sprintf("GH101 DNA (HUMAnN)\nVisit effect p=%.2g", dna_omnibus)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 11),
          plot.margin = margin(6, 6, 22, 6, unit = "mm"))
  } else {
  warning("No GH101 rows found in Table S11 (HUMAnN); DNA plot skipped.")
}

# ---- shared spaghetti function (RNA, protein) ------------------------------------
gh101_spaghetti_plot <- function(d, visits, ylab, title, posthoc, p_cutoff = 0.05,
                                 show_legend = FALSE, exclude_contrasts = character()) {
  d <- d %>% mutate(Visit = factor(as.character(Visit), levels = visits))
  ymax <- max(d$value, na.rm = TRUE); ymin <- min(d$value, na.rm = TRUE)
  step <- 0.09 * (ymax - ymin)
  positions <- setNames(seq_along(visits), visits)
  br <- gh101_brackets(posthoc, positions, ymax + 0.02 * (ymax - ymin), step, p_cutoff,
                      exclude_contrasts)
  top <- ymax + (nrow(br) + 1.5) * step
  g <- ggplot(d, aes(Visit, value, group = NID)) +
    geom_line(aes(color = NID), linewidth = 0.3, alpha = 0.8) +
    geom_point(aes(color = NID, shape = Sequence), size = 2.6) +
    stat_summary(aes(group = 1), fun = mean, geom = "line", color = "black", linewidth = 1.1) +
    stat_summary(aes(group = 1), fun = mean, geom = "point", color = "black", size = 3) +
    geom_segment(data = br, aes(x = xmin, xend = xmax, y = y, yend = y),
                 inherit.aes = FALSE) +
    geom_text(data = br, aes(x = (xmin + xmax) / 2, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.4, size = 3) +
    geom_blank(data = tibble(Visit = factor(visits[1], levels = visits), value = top),
               inherit.aes = FALSE, aes(Visit, value)) +
    scale_color_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
    labs(x = NULL, y = ylab, title = title) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 11),
          legend.position = if (show_legend) "right" else "none")
  if (show_legend) {
    g <- g + guides(color = guide_legend(title = "Participant", ncol = 2),
                    shape = guide_legend(title = "Study arm"))
  }
  g
}

# ---- (c) RNA --------------------------------------------------------------------
gh101_rna_column <- "GH101_RNA_dCt_visit_avg"
if (!gh101_rna_column %in% names(table_s7)) {
  stop("Table S7 lacks column ", gh101_rna_column)
}
gh101_rna_samples <- table_s7 %>%
  transmute(SampleID = trimws(as.character(NID_VISIT_DAY)),
            raw = trimws(as.character(.data[[gh101_rna_column]]))) %>%
  extract(SampleID, into = c("NID", "VISITCODE", "DAY"),
          regex = "^([0-9]+)_(REF|HFD|HFW|LFD|LFW)_([0-9]+)$", remove = FALSE) %>%
  filter(!is.na(NID), !is.na(VISITCODE)) %>%
  mutate(
    raw_up = toupper(raw),
    is_missing = is.na(raw) | raw_up %in% c("", "NA", "N/A", "NAN", "."),
    is_nd = !is_missing & raw_up %in% c("BDL", "ND", "N.D.", "N.D", "NOT DETECTED"),
    value_num = suppressWarnings(as.numeric(str_replace_all(raw, ",", ".")))
  )
rna_min_detected <- suppressWarnings(min(
  gh101_rna_samples$value_num[!gh101_rna_samples$is_nd &
                                !gh101_rna_samples$is_missing &
                                is.finite(gh101_rna_samples$value_num) &
                                gh101_rna_samples$value_num > 0], na.rm = TRUE))
gh101_rna_tests <- NULL
if (is.finite(rna_min_detected)) {
  gh101_rna_visit <- gh101_rna_samples %>%
    mutate(
      sample_value = case_when(
        is_nd ~ rna_min_detected / sqrt(2),
        !is_missing & is.finite(value_num) & value_num > 0 ~ value_num,
        TRUE ~ NA_real_
      ),
      Visit = normalize_visit(VISITCODE), NID = as.character(NID)
    ) %>%
    filter(is.finite(sample_value), Visit %in% five_visit_levels) %>%
    group_by(NID, Visit) %>%
    summarise(plot_value = mean(sample_value), .groups = "drop") %>%
    left_join(gh101_sequence, by = "NID") %>%
    mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
           outcome = "GH101 RNA (dCt)")
  gh101_rna_tests <- five_visit_tests(gh101_rna_visit, "GH101 RNA (dCt)")
  p_gh101_rna <- gh101_spaghetti_plot(
    gh101_rna_visit %>% transmute(NID, Sequence, Visit, value = plot_value),
    five_visit_levels, "GH101 RNA (dCt)",
    sprintf("GH101 RNA\nVisit effect p=%.2g", gh101_rna_tests$omnibus$omnibus_p[1]),
    gh101_preselected_q(gh101_rna_tests$posthoc), show_legend = TRUE
  )
  } else {
  warning("No detected GH101 RNA values; RNA plot skipped.")
}

# ---- (d) Protein (log intensity), HF vs LF ---------------------------------------
gh101_protein_visit <- fecal_correlation_values %>%
  filter(marker == "GH101_LOG-INT", Visit %in% c("HF", "LF"),
         is.finite(marker_value)) %>%
  group_by(NID, Visit) %>%
  summarise(value = mean(marker_value), .groups = "drop") %>%
  mutate(NID = as.character(NID)) %>%
  left_join(gh101_sequence, by = "NID") %>%
  mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")))
gh101_protein_p <- results %>%
  filter(outcome == "GH101_LOG-INT", method == "left_censored_mixed_model") %>%
  pull(p_value)
if (nrow(gh101_protein_visit) > 0L && length(gh101_protein_p) > 0L) {
  p_gh101_protein <- gh101_spaghetti_plot(
    gh101_protein_visit, c("HF", "LF"),
    if (GH101_LOG_BASE == 10) "Log10(intensity)" else "Log intensity",
    "GH101 protein\n(left-censored mixed model)",
    tibble(contrast = "LF - HF", p_value = gh101_protein_p[1]), p_cutoff = Inf
  )
  }

# Combined DNA + RNA test results (omnibus columns repeated per contrast). The column
# q_BH_preselected5 is the BH-adjusted p across the five pre-selected comparisons
# (HF, HW, LF, LW vs RE; LF vs HF), i.e. the values shown on the figure brackets.
gh101_tests_all <- Filter(Negate(is.null), list(gh101_dna_tests, gh101_rna_tests))
if (length(gh101_tests_all) > 0L) {
  write.csv(
    bind_rows(lapply(gh101_tests_all, function(tt) {
      tt$posthoc %>%
        mutate(q_BH_preselected5 = {
          qv <- rep(NA_real_, n()); keep <- contrast %in% GH101_PRESELECTED
          qv[keep] <- p.adjust(p_value[keep], method = "BH"); qv
        }) %>%
        left_join(
        tt$omnibus %>% select(group, outcome, omnibus_F, omnibus_df1, omnibus_df2,
                              omnibus_p, omnibus_q_BH, n_participants, n_visits,
                              status),
        by = c("group", "outcome")
      )
    })),
    file.path(output_dir, "GH101_DNA_RNA_all_visit_tests.csv"), row.names = FALSE
  )
  gh101_preselected_results <- bind_rows(lapply(gh101_tests_all, function(tt) {
    tt$posthoc %>% filter(contrast %in% GH101_PRESELECTED)
  }))
}


# ---- GH101 readouts: LF vs HF (primary model) with LOO, then save the figures ---
# As on the other actual-value plots, each GH101 figure reports LF vs HF raw p and
# the leave-one-participant-out (LOO) max p (no q: see below). DNA and RNA: crossover mixed model
# on HF and LF participant-visit values (log scale; Diet/Period/Sequence, participant
# random intercept). Protein: left-censored mixed model (the main GH101 analysis),
# with LOO from the same model. DNA, RNA and protein are three readouts of one
# hypothesis (assessing consistency across molecular levels, and a conclusion needs
# all to agree), so no multiplicity correction is applied across them: raw p only.
# Post hoc brackets on the DNA/RNA all-visit figures exclude LF vs HF.
crossover_with_loo <- function(d) {
  full <- fit_systemic_hf_lf(d)
  ids <- unique(as.character(d$NID))
  loo_p <- vapply(ids, function(id) {
    fit_systemic_hf_lf(filter(d, as.character(NID) != id))$p_value[1]
  }, numeric(1))
  ok <- is.finite(loo_p)
  tibble(
    estimate_log_LF_over_HF = full$estimate_log_LF_over_HF, p_value = full$p_value,
    loo_min_p = if (any(ok)) min(loo_p[ok]) else NA_real_,
    loo_max_p = if (any(ok)) max(loo_p[ok]) else NA_real_,
    loo_influential_NID = if (any(ok)) ids[which.max(replace(loo_p, !ok, -Inf))] else NA_character_,
    n_participants = n_distinct(d$NID)
  )
}
gh101_lfhf_parts <- list()
if (exists("gh101_dna_visit") && nrow(gh101_dna_visit) > 0L) {
  gh101_lfhf_parts$dna <- crossover_with_loo(gh101_dna_visit) %>%
    mutate(readout = "DNA (HUMAnN CoPM)", model = "crossover mixed model (HF and LF visits)")
}
if (exists("gh101_rna_visit") && nrow(gh101_rna_visit) > 0L) {
  gh101_lfhf_parts$rna <- crossover_with_loo(gh101_rna_visit) %>%
    mutate(readout = "RNA (dCt)", model = "crossover mixed model (HF and LF visits)")
}
gh101_protein_data <- crossover_data %>% filter(outcome == "GH101_LOG-INT")
if (nrow(gh101_protein_data) > 0L && exists("gh101_protein_p") && length(gh101_protein_p) > 0L) {
  protein_ids <- unique(as.character(gh101_protein_data$NID))
  protein_loo <- vapply(protein_ids, function(id) {
    tryCatch(fit_censored(filter(gh101_protein_data, as.character(NID) != id))$p_value[1],
             error = function(e) NA_real_)
  }, numeric(1))
  protein_ok <- is.finite(protein_loo)
  gh101_lfhf_parts$protein <- tibble(
    estimate_log_LF_over_HF = NA_real_, p_value = gh101_protein_p[1],
    loo_min_p = if (any(protein_ok)) min(protein_loo[protein_ok]) else NA_real_,
    loo_max_p = if (any(protein_ok)) max(protein_loo[protein_ok]) else NA_real_,
    loo_influential_NID = if (any(protein_ok)) {
      protein_ids[which.max(replace(protein_loo, !protein_ok, -Inf))]
    } else NA_character_,
    n_participants = n_distinct(gh101_protein_data$NID),
    readout = "Protein (log intensity)", model = "left-censored mixed model"
  )
}
gh101_lfhf <- bind_rows(gh101_lfhf_parts)
if (nrow(gh101_lfhf) > 0L) {
  write.csv(gh101_lfhf, file.path(output_dir, "GH101_LF_vs_HF_crossover_and_LOO.csv"),
            row.names = FALSE)
}
gh101_lfhf_text <- function(readout_name) {
  r <- gh101_lfhf[gh101_lfhf$readout == readout_name, , drop = FALSE]
  if (nrow(r) != 1 || !is.finite(r$p_value)) return(NULL)
  sprintf("LF vs HF (%s): p=%.3g\nLOO max p=%.3g",
          if (grepl("^Protein", readout_name)) "left-censored model" else "crossover model",
          r$p_value, r$loo_max_p)
}
if (exists("p_gh101_dna")) {
  safe_ggsave(
    file.path(output_dir, "GH101_DNA_HUMAnN_CoPM.pdf"),
    p_gh101_dna + labs(title = paste(c(
      sprintf("GH101 DNA (HUMAnN)\nVisit effect p=%.2g", dna_omnibus),
      gh101_lfhf_text("DNA (HUMAnN CoPM)")), collapse = "\n")),
    width = 6, height = 5
  )
}
if (exists("p_gh101_rna")) {
  safe_ggsave(
    file.path(output_dir, "GH101_RNA_dCt_all_visits.pdf"),
    p_gh101_rna + labs(title = paste(c(
      sprintf("GH101 RNA\nVisit effect p=%.2g", gh101_rna_tests$omnibus$omnibus_p[1]),
      gh101_lfhf_text("RNA (dCt)")), collapse = "\n")),
    width = 8, height = 5.5
  )
}
if (exists("p_gh101_protein")) {
  safe_ggsave(
    file.path(output_dir, "GH101_protein_log_intensity_HF_LF.pdf"),
    p_gh101_protein + labs(title = paste(c(
      "GH101 protein\n(left-censored mixed model)",
      gh101_lfhf_text("Protein (log intensity)")), collapse = "\n")),
    width = 4, height = 5.5
  )
}

# ---- GH101 RNA: R/W vs HF vs LF ------------------------------------------------------
# Spaghetti plot with three conditions: R/W (each donor's mean of the RE, HW and LW
# visits), HF and LF; black line = cohort mean. Statistics: HF vs R/W and LF vs R/W from
# the R/W mixed model (log values; condition + period + sequence + donor random
# intercept); LF vs HF from the HF/LF crossover model (its raw p and LOO max p are in
# the title). The three comparisons are one family: brackets show the BH-adjusted p
# across all three (all shown); the raw p-values are in the stats CSV.
if (exists("gh101_rna_visit") && nrow(gh101_rna_visit) > 0L && exists("gh101_lfhf")) {
  gh101_rna_rw_tests <- rw_visit_tests(
    gh101_rna_visit %>% mutate(outcome = "GH101 RNA (dCt)")
  )
  gh101_rna_rwhflf <- bind_rows(
    gh101_rna_visit %>%
      filter(Visit %in% c("RE", "HW", "LW")) %>%
      group_by(NID, Sequence) %>%
      summarise(value = mean(plot_value), .groups = "drop") %>%
      mutate(Visit = "R/W"),
    gh101_rna_visit %>%
      filter(Visit %in% c("HF", "LF")) %>%
      transmute(NID, Sequence, Visit = as.character(Visit), value = plot_value)
  ) %>%
    mutate(Visit = factor(Visit, levels = c("R/W", "HF", "LF")))
  rna_lfhf_p <- gh101_lfhf$p_value[gh101_lfhf$readout == "RNA (dCt)"][1]
  gh101_rna_rw_posthoc <- bind_rows(
    gh101_rna_rw_tests %>%
      filter(contrast %in% c("HF vs R/W average", "LF vs R/W average")) %>%
      transmute(contrast = recode(contrast, "HF vs R/W average" = "HF - R/W",
                                  "LF vs R/W average" = "LF - R/W"),
                p_raw = p_value),
    tibble(contrast = "LF - HF", p_raw = rna_lfhf_p)
  ) %>%
    mutate(p_value = p.adjust(p_raw, method = "BH"))   # BH across the three comparisons
  p_gh101_rna_rw <- gh101_spaghetti_plot(
    gh101_rna_rwhflf, c("R/W", "HF", "LF"), "GH101 RNA (dCt)",
    paste(c("GH101 RNA", gh101_lfhf_text("RNA (dCt)")), collapse = "\n"),
    gh101_rna_rw_posthoc, p_cutoff = Inf, show_legend = FALSE
  )
  safe_ggsave(file.path(output_dir, "GH101_RNA_dCt_RW_HF_LF.pdf"),
              p_gh101_rna_rw, width = 4.5, height = 5.5)
  write.csv(
    gh101_rna_rw_posthoc %>%
      transmute(contrast, raw_p = p_raw, shown_p = p_value,
                shown_p_type = "BH q across the 3 comparisons",
                model = if_else(contrast == "LF - HF", "HF/LF crossover model", "R/W model")),
    file.path(output_dir, "GH101_RNA_dCt_RW_HF_LF_stats.csv"), row.names = FALSE
  )
}

# ---- Donor-level log2FC (LF/HF): Mediterraneibacter torques and GH101 UniRef90 --
# Bars per donor: (1) the SGB4608 Mediterraneibacter torques taxon from the
# participant-period relative-abundance profiles, (2) the GH101 HUMAnN UniRef90
# A5KMX1 abundance from the Table S7 sample columns (days averaged within a
# visit). log2FC = log2((LF + pc) / (HF + pc)) with the same +1 pseudocounts used
# for the heatmaps (TAXON_PSEUDOCOUNT, S11_PSEUDOCOUNT). Donors in whom the taxon
# is not detected (zero at HF and LF) get an X and no taxon bar. Series are found
# by pattern; adjust the two patterns below if needed.
DONOR_LFC_TAXON_PATTERN <- "SGB4608|torques"
DONOR_LFC_UNIREF_PATTERN <- "A5KMX1"
donor_taxon_cols <- grep(DONOR_LFC_TAXON_PATTERN, colnames(period_abundance),
                         value = TRUE, ignore.case = TRUE)
donor_uniref_cols <- grep(DONOR_LFC_UNIREF_PATTERN, names(table_s7),
                          value = TRUE, ignore.case = TRUE)
if (length(donor_taxon_cols) == 0L || length(donor_uniref_cols) == 0L) {
  warning(
    "Donor-level LFC plot skipped. Taxon columns matching '", DONOR_LFC_TAXON_PATTERN,
    "' in the period profiles: ", length(donor_taxon_cols),
    "; UniRef columns matching '", DONOR_LFC_UNIREF_PATTERN,
    "' in Table S7: ", length(donor_uniref_cols), "."
  )
} else {
  donor_taxon_col <- donor_taxon_cols[1]
  donor_uniref_col <- donor_uniref_cols[1]
  message("Donor-level LFC: taxon = ", donor_taxon_col,
          "; UniRef = ", donor_uniref_col)
  taxon_donor <- tibble(
    ProfileID = rownames(period_abundance),
    # Profiles are proportions; percent scale so the fixed +1 pseudocount matches
    # the heatmap taxon log2FC.
    abundance = 100 * suppressWarnings(as.numeric(period_abundance[[donor_taxon_col]]))
  ) %>%
    left_join(period_metadata %>% select(ProfileID, NID, Diet), by = "ProfileID") %>%
    filter(Diet %in% c("HF", "LF")) %>%
    mutate(Diet = factor(Diet, levels = c("HF", "LF")), NID = as.character(NID)) %>%
    group_by(NID, Diet) %>%
    summarise(abundance = mean(abundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Diet, values_from = abundance, names_expand = TRUE) %>%
    mutate(
      detected_any = (HF > 0 | LF > 0) %in% TRUE,
      log2FC = if_else(detected_any & is.finite(HF) & is.finite(LF),
                       log2((LF + TAXON_PSEUDOCOUNT) / (HF + TAXON_PSEUDOCOUNT)),
                       NA_real_),
      series = "taxon"
    )
  uniref_donor <- table_s7 %>%
    transmute(
      SampleID = trimws(as.character(NID_VISIT_DAY)),
      value = suppressWarnings(as.numeric(str_replace_all(
        trimws(as.character(.data[[donor_uniref_col]])), ",", ".")))
    ) %>%
    extract(SampleID, into = c("NID", "VISITCODE", "DAY"),
            regex = "^([0-9]+)_(REF|HFD|HFW|LFD|LFW)_([0-9]+)$", remove = FALSE) %>%
    filter(!is.na(NID)) %>%
    mutate(Visit = normalize_visit(VISITCODE)) %>%
    filter(Visit %in% c("HF", "LF"), is.finite(value)) %>%
    mutate(Visit = factor(Visit, levels = c("HF", "LF"))) %>%
    group_by(NID, Visit) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    pivot_wider(names_from = Visit, values_from = value, names_expand = TRUE) %>%
    mutate(
      log2FC = if_else(is.finite(HF) & is.finite(LF),
                       log2((LF + S11_PSEUDOCOUNT) / (HF + S11_PSEUDOCOUNT)),
                       NA_real_),
      series = "uniref"
    )
  taxon_label <- gsub("_s__", " ", donor_taxon_col, fixed = TRUE)
  taxon_label <- gsub("_", " ", taxon_label)
  uniref_label <- paste0("GH101 ", donor_uniref_col)
  donor_levels <- sort(unique(as.numeric(c(taxon_donor$NID, uniref_donor$NID))))
  donor_levels <- as.character(donor_levels)
  donor_bars <- bind_rows(
    taxon_donor %>% transmute(NID, log2FC, series = taxon_label),
    uniref_donor %>% transmute(NID, log2FC, series = uniref_label)
  ) %>%
    filter(is.finite(log2FC)) %>%
    mutate(NID = factor(NID, levels = donor_levels),
           series = factor(series, levels = c(taxon_label, uniref_label)))
  donor_not_detected <- taxon_donor %>%
    filter(!detected_any) %>%
    mutate(NID = factor(NID, levels = donor_levels))
  donor_symbols <- tibble(NID = donor_levels) %>%
    left_join(gh101_sequence, by = "NID") %>%
    mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
           NID = factor(NID, levels = donor_levels))
  write.csv(
    bind_rows(
      taxon_donor %>% transmute(NID, series = taxon_label, HF, LF, log2FC_LF_over_HF = log2FC,
                                taxon_not_detected = !detected_any),
      uniref_donor %>% transmute(NID, series = uniref_label, HF, LF,
                                 log2FC_LF_over_HF = log2FC,
                                 taxon_not_detected = NA)
    ) %>% arrange(series, as.numeric(NID)),
    file.path(output_dir, "donor_level_log2FC_taxon_and_GH101_UniRef90.csv"),
    row.names = FALSE
  )
  lfc_lo <- min(-1.5, floor(2 * min(donor_bars$log2FC, na.rm = TRUE)) / 2)
  lfc_hi <- max(2, ceiling(2 * max(donor_bars$log2FC, na.rm = TRUE)) / 2)
  p_donor_lfc <- ggplot(donor_bars, aes(NID, log2FC, fill = series)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = Inf, fill = "#E8C5C5") +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#C8D8CC") +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "#3B1A5A",
             linewidth = 0.3) +
    geom_text(data = donor_not_detected, aes(NID, y = lfc_lo + 0.2, label = "X"),
              inherit.aes = FALSE, fontface = "bold", size = 4) +
    geom_point(data = donor_symbols,
               aes(NID, y = lfc_lo - 0.55 * (lfc_hi - lfc_lo) / 3.5, color = NID, shape = Sequence),
               inherit.aes = FALSE, size = 2.4) +
    scale_fill_manual(values = setNames(c("#5B2A86", "#B89BD9"), c(taxon_label, uniref_label))) +
    scale_color_manual(values = id_colors, guide = "none") +
    scale_shape_manual(values = shape_map, guide = "none") +
    scale_x_discrete(drop = FALSE) +
    coord_cartesian(ylim = c(lfc_lo, lfc_hi), clip = "off") +
    labs(x = "Donor ID", y = "Log2(LF/HF)", fill = NULL,
         title = paste0(taxon_label, " and GH101 shift between interventions in stool metagenomes"),
         caption = "X: taxon not detected (HF and LF). Red band: higher on LF; green band: higher on HF.") +
    theme_classic(base_size = 11) +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5, size = 11),
          axis.title.x = element_text(margin = margin(t = 18)),
          plot.margin = margin(6, 6, 6, 6, unit = "mm"))
  safe_ggsave(file.path(output_dir, "donor_level_log2FC_taxon_and_GH101_UniRef90.pdf"),
              p_donor_lfc, width = 11, height = 4.8)
}

# ---- Restrict CAZy/SulfAtlas families and metabolites to significant LF/HF
# shifts ---------------------------------------------------------------------
# A family/metabolite is retained for the correlation heatmap only if its
# LF vs HF shift is significant. Adjust the two settings below if needed.
SHIFT_ALPHA <- 0.05
SHIFT_USE_BH <- FALSE   # FALSE: raw p < SHIFT_ALPHA; TRUE: BH q < SHIFT_ALPHA
LOO_ALPHA <- 0.05        # leave-one-participant-out: max p across all omissions must be < LOO_ALPHA

# Table S11 families: HF/LF crossover mixed model (same model as the
# serum/plasma and stool-inflammation crossover tests) on log(abundance +
# pseudocount) at the participant-visit level. Metabolites: existing primary
# quantified-only crossover results (LF/HF).
s11_shift_input <- s11_visit_means %>%
  filter(Visit %in% c("HF", "LF")) %>%
  left_join(
    fecal_participant_sequence %>% mutate(NID = as.character(NID)),
    by = "NID"
  ) %>%
  mutate(
    Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
    Visit = factor(Visit, levels = c("HF", "LF")),
    plot_value = abundance + s11_pseudocount
  ) %>%
  filter(!is.na(Sequence))
s11_shift_results <- s11_shift_input %>%
  group_by(marker) %>% group_split() %>%
  map_dfr(~ fit_systemic_hf_lf(.x) %>% mutate(marker = first(.x$marker), .before = 1)) %>%
  mutate(
    BH_adjusted_p = p.adjust(p_value, method = "BH"),
    shift_p_used = if (SHIFT_USE_BH) BH_adjusted_p else p_value,
    significant_shift = is.finite(shift_p_used) & shift_p_used < SHIFT_ALPHA
  )

# Leave-one-participant-out for the S11 families (each pass drops ALL data from
# one participant). Run only for families whose full-data shift is significant,
# since the others cannot pass anyway.
s11_loo_summary <- s11_shift_input %>%
  filter(marker %in% s11_shift_results$marker[s11_shift_results$significant_shift]) %>%
  group_by(marker) %>% group_split() %>%
  map_dfr(function(d) {
    loo <- map_dfr(unique(as.character(d$NID)), function(id_drop) {
      fit_systemic_hf_lf(filter(d, as.character(NID) != id_drop)) %>%
        mutate(omitted_NID = id_drop)
    })
    tibble(
      marker = first(d$marker),
      loo_n_omissions = nrow(loo),
      loo_n_successful = sum(is.finite(loo$p_value)),
      loo_min_p = if (any(is.finite(loo$p_value))) min(loo$p_value, na.rm = TRUE) else NA_real_,
      loo_max_p = if (any(is.finite(loo$p_value))) max(loo$p_value, na.rm = TRUE) else NA_real_,
      loo_influential_NID = if (any(is.finite(loo$p_value))) {
        loo$omitted_NID[which.max(replace(loo$p_value, !is.finite(loo$p_value), -Inf))]
      } else NA_character_
    )
  })
s11_shift_results <- s11_shift_results %>%
  left_join(s11_loo_summary, by = "marker") %>%
  mutate(passes_loo = significant_shift & is.finite(loo_max_p) & loo_max_p < LOO_ALPHA)

metabolite_shift_results <- metabolite_crossover_results %>%
  transmute(
    marker = metabolite,
    log_fold_change_LF_over_HF, raw_p, BH_adjusted_p, status,
    shift_p_used = if (SHIFT_USE_BH) BH_adjusted_p else raw_p,
    significant_shift = is.finite(shift_p_used) & shift_p_used < SHIFT_ALPHA,
    loo_min_p, loo_max_p, loo_influential_NID,
    passes_loo = significant_shift & is.finite(loo_max_p) & loo_max_p < LOO_ALPHA
  )
# ---- Unified LF/HF-shift + leave-one-participant-out (LOO) screen -------------
# EVERY heatmap marker must show a significant LF vs HF shift (raw p <
# SHIFT_ALPHA, or BH q if SHIFT_USE_BH) AND a LOO maximum p < LOO_ALPHA (each
# LOO pass drops all data from one participant). Metabolites, S11 families and
# the serum/plasma markers use the screens computed above; all remaining
# markers (stool inflammation, GH101, enzymes, predicted load, Shannon) use the
# same crossover mixed model below. LOO is run only when the full-data p already
# passes. GH101 is analysed on its log-intensity scale (exponentiated to the
# assumed base before the model's log, which leaves p unchanged).
loo_crossover_screen <- function(values, prelogged_markers = character()) {
  d_all <- values %>%
    filter(Visit %in% c("HF", "LF"), is.finite(marker_value)) %>%
    group_by(NID, marker, Visit) %>%
    summarise(marker_value = mean(marker_value), .groups = "drop") %>%
    left_join(
      fecal_participant_sequence %>% mutate(NID = as.character(NID)),
      by = "NID"
    ) %>%
    mutate(
      Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
      plot_value = if_else(marker %in% prelogged_markers,
                           GH101_LOG_BASE^marker_value, marker_value),
      Visit = factor(Visit, levels = c("HF", "LF"))
    ) %>%
    filter(!is.na(Sequence), is.finite(plot_value), plot_value > 0)
  d_all %>%
    group_by(marker) %>% group_split() %>%
    map_dfr(function(d) {
      full <- fit_systemic_hf_lf(d)
      run_loo <- is.finite(full$p_value) && full$p_value < SHIFT_ALPHA
      loo_p <- numeric(0); loo_ids <- character(0)
      if (run_loo) {
        loo_ids <- unique(as.character(d$NID))
        loo_p <- vapply(loo_ids, function(id_drop) {
          fit_systemic_hf_lf(filter(d, as.character(NID) != id_drop))$p_value
        }, numeric(1))
      }
      ok <- is.finite(loo_p)
      tibble(
        marker = first(d$marker),
        estimate_log_LF_over_HF = full$estimate_log_LF_over_HF,
        p_value = full$p_value,
        loo_min_p = if (any(ok)) min(loo_p[ok]) else NA_real_,
        loo_max_p = if (any(ok)) max(loo_p[ok]) else NA_real_,
        loo_influential_NID = if (any(ok)) loo_ids[which.max(replace(loo_p, !ok, -Inf))] else NA_character_
      )
    })
}

shannon_screen_values <- shannon_values %>%
  transmute(
    NID = as.character(NID), marker = "Shannon",
    marker_domain = "Metagenomic alpha diversity",
    Visit = normalize_visit(StudyPeriod),
    marker_value = suppressWarnings(as.numeric(Shannon))
  )
other_screen_values <- bind_rows(
  fecal_correlation_values %>% select(NID, marker, marker_domain, Visit, marker_value),
  predicted_load_values %>% select(NID, marker, marker_domain, Visit, marker_value),
  s7_extra_values %>% filter(marker %in% c("BSS", "READS")),
  shannon_screen_values
)
other_screen <- loo_crossover_screen(other_screen_values, "GH101_LOG-INT") %>%
  left_join(distinct(other_screen_values, marker, marker_domain), by = "marker")

systemic_screen <- systemic_hf_lf_loo_summary %>%
  transmute(
    marker_domain = "Table S6 systemic", marker = outcome,
    estimate_log_LF_over_HF, p_value,
    loo_min_p = min_leave_one_out_p, loo_max_p = max_leave_one_out_p,
    loo_influential_NID = influential_NID
  )

marker_screen <- bind_rows(
  s11_shift_results %>%
    transmute(marker_domain = "Table S11 CAZy/SulfAtlas family", marker,
              estimate_log_LF_over_HF, p_value,
              loo_min_p, loo_max_p, loo_influential_NID),
  metabolite_shift_results %>%
    transmute(marker_domain = "Table S8 stool metabolite", marker,
              estimate_log_LF_over_HF = log_fold_change_LF_over_HF,
              p_value = raw_p, loo_min_p, loo_max_p, loo_influential_NID),
  systemic_screen,
  other_screen
) %>%
  group_by(marker_domain) %>%
  mutate(BH_adjusted_p = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    shift_p_used = if (SHIFT_USE_BH) BH_adjusted_p else p_value,
    significant_shift = is.finite(shift_p_used) & shift_p_used < SHIFT_ALPHA,
    passes_loo = significant_shift & is.finite(loo_max_p) & loo_max_p < LOO_ALPHA
  ) %>%
  arrange(marker_domain, p_value)
write.csv(marker_screen,
          file.path(correlation_dir, "heatmap_marker_LF_HF_shift_and_LOO_screen.csv"),
          row.names = FALSE)
message(
  "Markers passing LF/HF shift (", if (SHIFT_USE_BH) "BH q" else "raw p", " < ",
  SHIFT_ALPHA, ") and LOO max p < ", LOO_ALPHA, ": ",
  sum(marker_screen$passes_loo), " of ", nrow(marker_screen), " (",
  paste(names(table(marker_screen$marker_domain[marker_screen$passes_loo])),
        table(marker_screen$marker_domain[marker_screen$passes_loo]),
        sep = ": ", collapse = "; "), ")."
)
passing_markers <- marker_screen %>%
  filter(passes_loo) %>% select(marker_domain, marker)

# R/W dietary fiber intake (Table S4) with the energy-plausibility and Goldberg screens.
# The preparation code (reading Tables S3/S4, daily filter, Goldberg screen) is here so
# fiber can enter the R/W-level correlation heatmap; the fiber scatter plots follow later.
table_s4_raw <- readxl::read_excel(
  workbook_file, sheet = "Table S4", col_names = FALSE, col_types = "text",
  .name_repair = "minimal"
)
s4_header_row <- which(apply(table_s4_raw, 1, function(r) {
  any(trimws(as.character(r)) == "Fibres_g_daily", na.rm = TRUE)
}))[1]
if (is.na(s4_header_row)) stop("Column 'Fibres_g_daily' was not found in Table S4.")
table_s4 <- table_s4_raw[-seq_len(s4_header_row), , drop = FALSE]
names(table_s4) <- make.unique(trimws(as.character(unlist(table_s4_raw[s4_header_row, ]))), sep = "__dup")
s4_nid_col <- names(table_s4)[toupper(names(table_s4)) == "NID"][1]
s4_visit_col <- names(table_s4)[toupper(names(table_s4)) == "VISIT"][1]
if (is.na(s4_nid_col) || is.na(s4_visit_col)) {
  stop("Table S4 needs NID and VISIT columns. Found: ", paste(names(table_s4), collapse = ", "))
}
# Goldberg cut-off parameters (Black 2000): variation terms are percentages.
GOLDBERG_CV_WITHIN_EI <- 23    # within-subject CV of energy intake
GOLDBERG_CV_BMR <- 8.5         # CV of (estimated) BMR
GOLDBERG_CV_PAL <- 15          # total variation in PAL
GOLDBERG_SD <- 1.96            # 95% limit
GOLDBERG_PAL <- 1.55           # single group-level PAL for all donors (Goldberg cut-off 1)
# d (days of intake averaged) is counted per donor from Table S4 (distinct VISIT x DAY).
S3_IPAQ_LABEL_PATTERN <- "ipaq"
norm_id <- function(x) {
  y <- trimws(as.character(x)); n <- suppressWarnings(as.numeric(y))
  ifelse(is.finite(n), as.character(n), y)
}
as_num <- function(x) suppressWarnings(as.numeric(str_replace_all(trimws(as.character(x)), ",", ".")))
s4_energy_col <- names(table_s4)[tolower(names(table_s4)) ==
                                   tolower("Energy_self_calculation_Jones_Factor_kcal_daily")][1]
if (is.na(s4_energy_col)) {
  stop("Column 'Energy_self_calculation_Jones_Factor_kcal_daily' was not found in Table S4.")
}
s4_day_col <- names(table_s4)[toupper(names(table_s4)) == "DAY"][1]
if (is.na(s4_day_col)) {
  stop("Table S4 needs a DAY column to count days per donor. Found: ",
       paste(names(table_s4), collapse = ", "))
}
fiber_records <- tibble(
  NID = norm_id(table_s4[[s4_nid_col]]),
  VISIT = toupper(trimws(as.character(table_s4[[s4_visit_col]]))),
  DAY = trimws(as.character(table_s4[[s4_day_col]])),
  fiber = as_num(table_s4[["Fibres_g_daily"]]),
  energy_kcal = as_num(table_s4[[s4_energy_col]])
) %>%
  filter(!is.na(NID), NID != "", VISIT %in% c("REF", "HFW", "LFW"),
         is.finite(fiber), is.finite(energy_kcal))

# Table S3 is transposed: variable labels down column B (rows 4-30), donors across.
s3_block <- readxl::read_excel(
  workbook_file, sheet = "Table S3", range = readxl::cell_limits(c(4L, 2L), c(300L, 100L)),
  col_names = FALSE, col_types = "text", .name_repair = "minimal"
) %>% as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)
s3_block <- s3_block[, vapply(s3_block, function(x) any(!is.na(x) & nzchar(trimws(as.character(x)))), logical(1)), drop = FALSE]
s3_labels <- trimws(as.character(s3_block[[1]]))
s3_nid_row <- which(toupper(s3_labels) == "NID")[1]
s3_bmr_row <- which(grepl("^bmr|basal metabolic rate", s3_labels, ignore.case = TRUE))[1]
s3_ipaq_row <- which(grepl(S3_IPAQ_LABEL_PATTERN, s3_labels, ignore.case = TRUE))[1]
if (anyNA(c(s3_nid_row, s3_bmr_row))) {
  stop("Table S3 rows not found (NID, BMR): NID row ", s3_nid_row, ", BMR row ",
       s3_bmr_row, ". Labels containing 'basal', 'bmr' or ",
       "'metabolic': ",
       paste(s3_labels[grepl("basal|bmr|metabolic", s3_labels, ignore.case = TRUE)], collapse = " | "),
       ". Total labels read: ", length(s3_labels), ".")
}
message("Energy screen uses Table S3 row: BMR = '", s3_labels[s3_bmr_row],
        "'; single group-level PAL = ", GOLDBERG_PAL, " (IPAQ not used).")
s3_sex_row <- which(toupper(s3_labels) == "SEX")[1]
if (is.na(s3_sex_row)) {
  warning("No 'Sex' row in Table S3: the daily plausibility filter cannot be applied.")
}
s3_energy <- tibble(
  NID = norm_id(unlist(s3_block[s3_nid_row, -1], use.names = FALSE)),
  BMR_kcal = as_num(unlist(s3_block[s3_bmr_row, -1], use.names = FALSE)),
  IPAQ = if (is.na(s3_ipaq_row)) NA_character_ else
    tolower(trimws(as.character(unlist(s3_block[s3_ipaq_row, -1], use.names = FALSE)))),
  SEX = if (is.na(s3_sex_row)) NA_character_ else
    tolower(trimws(as.character(unlist(s3_block[s3_sex_row, -1], use.names = FALSE))))
) %>%
  filter(!is.na(NID), NID != "") %>%
  mutate(PAL = GOLDBERG_PAL,   # IPAQ category is kept for reference only
         sex_group = case_when(grepl("^m", SEX) ~ "male", grepl("^f|^w", SEX) ~ "female",
                               TRUE ~ NA_character_))

# Daily plausibility filter (Willett criteria, lower limits): a day's record is
# dropped if reported energy is < 800 kcal (men) or < 500 kcal (women), BEFORE the
# multi-day averages, so removed days also reduce d. Applied to all visits (reference
# records may be recalled less reliably). Donors of unknown sex are not filtered.
WILLETT_MIN_KCAL_MEN <- 800
WILLETT_MIN_KCAL_WOMEN <- 500
count_days <- function(visit, day) {
  ok <- !is.na(day) & day != ""
  n_distinct(paste(visit, day)[ok]) + sum(!ok)   # blank DAY counts as one day each
}
fiber_records <- fiber_records %>%
  left_join(s3_energy %>% select(NID, sex_group), by = "NID") %>%
  mutate(
    daily_min_kcal = case_when(sex_group == "male" ~ WILLETT_MIN_KCAL_MEN,
                               sex_group == "female" ~ WILLETT_MIN_KCAL_WOMEN,
                               TRUE ~ NA_real_),
    implausible_day = is.finite(daily_min_kcal) & energy_kcal < daily_min_kcal
  )
fiber_records_summary <- fiber_records %>%
  group_by(NID) %>%
  summarise(days_recorded = count_days(VISIT, DAY),
            days_removed_implausible = count_days(VISIT[implausible_day], DAY[implausible_day]),
            .groups = "drop")
fiber_by_donor_all <- fiber_records %>%
  filter(!implausible_day) %>%
  group_by(NID) %>%
  summarise(fiber_RW = mean(fiber), energy_kcal_RW = mean(energy_kcal),
            n_fiber_records = n(),
            # distinct VISIT x DAY (negative reference days count like any other)
            days_averaged = count_days(VISIT, DAY),
            .groups = "drop")

fiber_energy_screen <- fiber_records_summary %>%
  left_join(fiber_by_donor_all, by = "NID") %>%
  left_join(s3_energy, by = "NID") %>%
  mutate(
    EI_to_BMR = energy_kcal_RW / BMR_kcal,
    goldberg_S_percent = sqrt(GOLDBERG_CV_WITHIN_EI^2 / days_averaged +
                                GOLDBERG_CV_BMR^2 + GOLDBERG_CV_PAL^2),
    goldberg_lower_limit = PAL * exp(-GOLDBERG_SD * goldberg_S_percent / 100),
    status = case_when(
      is.na(days_averaged) ~ "excluded: no day above the daily plausibility minimum",
      !is.finite(EI_to_BMR) | !is.finite(goldberg_lower_limit) ~
        "not assessable (BMR or PAL missing); kept",
      EI_to_BMR < goldberg_lower_limit ~ "excluded: under-reporting (EI:BMR below Goldberg lower limit)",
      TRUE ~ "kept"
    )
  )
write.csv(fiber_energy_screen, file.path(output_dir, "RW_fiber_energy_adequacy_screen.csv"),
          row.names = FALSE)
fiber_by_donor <- fiber_energy_screen %>%
  filter(!startsWith(status, "excluded")) %>%
  select(NID, fiber_RW, n_fiber_records)
fiber_caption <- sprintf(
  paste0("Daily records below 800 kcal (men) / 500 kcal (women) removed (%d days, %d donors); ",
         "then %d of %d donors excluded as likely under-reporters (EI:BMR below the Goldberg ",
         "95%% lower limit for a group-level PAL of 1.55); %d not assessable, kept."),
  sum(fiber_energy_screen$days_removed_implausible),
  sum(fiber_energy_screen$days_removed_implausible > 0),
  sum(startsWith(fiber_energy_screen$status, "excluded")), nrow(fiber_energy_screen),
  sum(startsWith(fiber_energy_screen$status, "not assessable")))
message("R/W dietary fiber available for ", nrow(fiber_by_donor), " donors; ", fiber_caption,
        " Sex unknown (no daily filter) for ", sum(is.na(s3_energy$sex_group[s3_energy$NID %in% fiber_records$NID])), " donors.")

all_marker_features <- bind_rows(
  systemic_marker_features,
  fecal_marker_features,
  metabolite_marker_features,
  predicted_load_marker_features,
  s7_extra_marker_features,
  shannon_marker_features,
  s11_marker_features
) %>%
  semi_join(passing_markers, by = c("marker_domain", "marker"))
if (nrow(all_marker_features) == 0L) stop("No markers remain for correlations.")

# R/W dietary fiber intake joins the R/W-level heatmap as an extra marker. It bypasses
# the LF/HF-shift screen (it is an exposure measured at R/W, not a diet-responsive
# outcome) and uses the donors retained after the energy-plausibility and Goldberg
# screens. Like every column, it is drawn only if some taxon has raw p < 0.01.
fiber_marker_features <- fiber_by_donor %>%
  transmute(
    NID = as.character(NID),
    marker = "Dietary fiber intake (g/day)",
    marker_domain = "Table S4 dietary intake",
    marker_metric = "RW_average",
    marker_value = fiber_RW,
    marker_variable = paste(marker_domain, marker, marker_metric, sep = " | ")
  )
# Age and BMI bins (Table S3) and Shannon diversity at R/W join the R/W-level heatmap
# as extra variables, bypassing the LF/HF-shift screen (baseline characteristics and an
# R/W community measure, not diet-responsive outcomes). Bins are ordered categories:
# each bin gets an ordinal score (1, 2, 3, ...) ranked by the first number in its label,
# so the Pearson correlation is a linear trend across the ordered bins.
bin_to_score <- function(x) {
  x <- trimws(as.character(x))
  lv <- unique(x[!is.na(x) & x != ""])
  num <- suppressWarnings(as.numeric(sub("^[^0-9.]*([0-9]+\\.?[0-9]*).*$", "\\1", lv)))
  # "<30" / "under 30" sorts just below a bin that starts at 30 (e.g. "30-39")
  num <- num - 1e-6 * grepl("^\\s*(<|≤|less|under|below)", lv, ignore.case = TRUE)
  ord <- if (length(lv) > 0 && all(is.finite(num))) order(num, lv) else order(lv)
  map <- setNames(seq_along(lv[ord]), lv[ord])
  list(score = unname(map[x]), levels = names(map))
}
s3_nid_values <- norm_id(unlist(s3_block[s3_nid_row, -1], use.names = FALSE))
bin_marker_parts <- lapply(c("Age_bin", "BMI_bin"), function(lab) {
  r <- which(tolower(s3_labels) == tolower(lab))[1]
  if (is.na(r)) { warning("Table S3 has no '", lab, "' row; skipped."); return(NULL) }
  vals <- trimws(as.character(unlist(s3_block[r, -1], use.names = FALSE)))
  sc <- bin_to_score(vals)
  message(lab, " ordinal scores: ", paste(paste0(seq_along(sc$levels), " = ", sc$levels), collapse = "; "))
  tibble(NID = s3_nid_values, marker = paste0(lab, " (ordinal score)"),
         marker_value = sc$score) %>%
    filter(!is.na(NID), NID != "", is.finite(marker_value))
})
bin_marker_features <- bind_rows(bin_marker_parts) %>%
  mutate(marker_domain = "Table S3 participant characteristics",
         marker_metric = "RW_average",
         marker_variable = paste(marker_domain, marker, marker_metric, sep = " | "))
# Shannon at R/W (mean of RE, HW, LW); only the R/W rows, and only if not already kept by the screen
shannon_rw_features <- shannon_marker_features %>%
  filter(marker_metric == "RW_average") %>%
  mutate(NID = as.character(NID))
all_marker_features <- bind_rows(
  all_marker_features, fiber_marker_features, bin_marker_features,
  shannon_rw_features %>% filter(!marker_variable %in% all_marker_features$marker_variable)
)

write.csv(
  all_marker_features,
  file.path(correlation_dir, "donor_marker_log2FC_and_RW_values.csv"),
  row.names = FALSE
)

correlation_input <- taxon_lfc %>%
  mutate(NID = as.character(NID)) %>%
  inner_join(all_marker_features, by = "NID")

correlation_results <- correlation_input %>%
  group_by(taxon, marker_domain, marker, marker_metric, marker_variable) %>%
  group_modify(~ {
    d <- .x %>% filter(is.finite(taxon_log2FC_LF_over_HF), is.finite(marker_value))
    if (nrow(d) < 6 || sd(d$taxon_log2FC_LF_over_HF) == 0 || sd(d$marker_value) == 0) {
      return(tibble(n = nrow(d), pearson_r = NA_real_, raw_p = NA_real_,
                    conf_low = NA_real_, conf_high = NA_real_))
    }
    test <- cor.test(
      d$taxon_log2FC_LF_over_HF, d$marker_value,
      method = "pearson", conf.level = 0.95
    )
    tibble(n = nrow(d), pearson_r = unname(test$estimate), raw_p = test$p.value,
           conf_low = test$conf.int[1], conf_high = test$conf.int[2])
  }) %>%
  ungroup() %>%
  # BH across all taxon-marker pairs (both metrics together).
  mutate(BH_adjusted_p = p.adjust(raw_p, method = "BH")) %>%
  mutate(
    raw_p_below_0.01 = raw_p < 0.01,
    BH_below_0.05 = BH_adjusted_p < 0.05
  ) %>%
  arrange(raw_p)

write.csv(
  correlation_results,
  file.path(correlation_dir, "taxon_marker_Pearson_correlations_full_long.csv"),
  row.names = FALSE
)
for (value_column in c("pearson_r", "raw_p", "BH_adjusted_p", "n")) {
  matrix_output <- correlation_results %>%
    select(taxon, marker_variable, all_of(value_column)) %>%
    pivot_wider(names_from = marker_variable, values_from = all_of(value_column))
  write.csv(
    matrix_output,
    file.path(correlation_dir, paste0("taxon_marker_", value_column, "_matrix.csv")),
    row.names = FALSE
  )
}

heatmap_data <- correlation_results %>%
  filter(is.finite(pearson_r)) %>%
  mutate(
    taxon = factor(taxon, levels = rev(unique(selected_taxa$feature))),
    marker_variable = factor(
      marker_variable,
      levels = all_marker_features %>%
        distinct(marker_domain, marker, marker_metric, marker_variable) %>%
        arrange(marker_domain, marker, marker_metric) %>%
        pull(marker_variable)
    )
  )
write.csv(
  heatmap_data,
  file.path(correlation_dir, "taxon_marker_heatmap_all_correlations.csv"),
  row.names = FALSE
)

# Two separate heatmaps: (1) marker log2FC (LF/HF) vs taxon log2FC (LF/HF);
# (2) marker R/W average vs taxon log2FC (LF/HF). BH q-values are computed once
# across ALL pairs (both metrics together) and are not recomputed per plot.
# For each plot: keep every tile, but drop any marker column or taxon row
# without a circle (no pair with raw p < 0.01) along it, and order rows/columns
# by significance so the strongest comparisons sit in the lower-left corner (x
# runs left to right, y bottom to top; rank = smallest raw p, then number of
# pairs with raw p < 0.01, then largest |r|).
make_correlation_heatmap <- function(metric_value, metric_label, file_stub) {
  hd <- heatmap_data %>% filter(marker_metric == metric_value)
  if (nrow(hd) == 0L) {
    warning("No correlations for metric ", metric_value, "; heatmap skipped.")
    return(invisible(NULL))
  }
  keep_markers <- hd %>%
    group_by(marker_variable) %>%
    summarise(any_circle = any(raw_p < 0.01, na.rm = TRUE), .groups = "drop") %>%
    filter(any_circle) %>% pull(marker_variable) %>% as.character()
  keep_taxa <- hd %>%
    group_by(taxon) %>%
    summarise(any_circle = any(raw_p < 0.01, na.rm = TRUE), .groups = "drop") %>%
    filter(any_circle) %>% pull(taxon) %>% as.character()
  hd <- hd %>%
    filter(as.character(marker_variable) %in% keep_markers,
           as.character(taxon) %in% keep_taxa)
  if (nrow(hd) == 0L) {
    warning("No pairs with raw p < 0.01 for metric ", metric_value,
            "; heatmap skipped.")
    return(invisible(NULL))
  }
  rank_order <- function(data, column) {
    data %>%
      group_by(.data[[column]]) %>%
      summarise(min_p = min(raw_p, na.rm = TRUE),
                n_sig = sum(raw_p < 0.01, na.rm = TRUE),
                max_abs_r = max(abs(pearson_r), na.rm = TRUE), .groups = "drop") %>%
      arrange(min_p, desc(n_sig), desc(max_abs_r)) %>%
      pull(1) %>% as.character()
  }
  hd <- hd %>%
    mutate(
      taxon = factor(as.character(taxon), levels = rank_order(hd, "taxon")),
      marker_variable = factor(as.character(marker_variable),
                               levels = rank_order(hd, "marker_variable"))
    )
  write.csv(
    hd,
    file.path(correlation_dir,
              paste0("taxon_marker_heatmap_plotted_", file_stub, ".csv")),
    row.names = FALSE
  )
  heatmap_width <- min(60, max(8, 3 + 0.24 * n_distinct(hd$marker_variable)))
  heatmap_height <- min(30, max(6, 2 + 0.28 * n_distinct(hd$taxon)))
  p <- ggplot(hd, aes(marker_variable, taxon, fill = pearson_r)) +
    geom_tile(color = "grey85", linewidth = 0.25) +
    geom_point(
      data = hd %>% filter(raw_p_below_0.01, !BH_below_0.05),
      shape = 1, color = "white", stroke = 0.8, size = 2.2
    ) +
    geom_point(
      data = hd %>% filter(BH_below_0.05),
      shape = 21, color = "white", fill = "white", stroke = 0.8, size = 2.2
    ) +
    # Saturated diverging palette; colors reach full intensity at |r| = 0.8.
    scale_fill_gradient2(
      low = "#0033A0", mid = "white", high = "#C8102E",
      midpoint = 0, limits = c(-0.8, 0.8), oob = scales::squish,
      breaks = c(-0.8, -0.4, 0, 0.4, 0.8),
      labels = c("\u2264 -0.8", "-0.4", "0", "0.4", "\u2265 0.8"),
      name = "Pearson r"
    ) +
    coord_fixed() + theme_minimal(base_size = 8) +
    labs(
      x = metric_label, y = "MaAsLin-selected taxon (log2FC LF/HF)",
      title = paste0("Taxon log2FC (LF/HF) vs ", metric_label),
      subtitle = "Open white circle: raw p < 0.01; filled white circle: BH q < 0.05 (across all pairs, both metrics). Rows/columns without any circle omitted"
    ) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1)
    )
  safe_ggsave(
    file.path(correlation_dir, paste0("taxon_marker_correlation_heatmap_", file_stub, ".pdf")),
    p, width = heatmap_width, height = heatmap_height, limitsize = FALSE
  )
  invisible(p)
}

make_correlation_heatmap(
  "log2FC_LF_over_HF", "Marker log2FC (LF/HF)", "log2FC_LF_over_HF"
)
make_correlation_heatmap(
  "RW_average", "Marker R/W average", "RW_average"
)

# ---- Individual scatter plots for the log2FC (LF/HF) heatmap, raw p < 0.01 ---------
# One panel per taxon-marker pair in the log2FC heatmap with raw p < 0.01 (the open
# and filled circles): x = taxon log2FC (LF/HF), y = marker log2FC (LF/HF), one point
# per donor (colour = donor, shape = study arm), with the linear fit and its 95%
# confidence band. Pearson r, raw p and the BH q (across all taxon-marker pairs, as in
# the heatmap) are printed in each panel; panels are ordered by raw p.
scatter_pairs <- correlation_results %>%
  filter(marker_metric == "log2FC_LF_over_HF", is.finite(raw_p), raw_p < 0.01) %>%
  arrange(raw_p) %>%
  mutate(pair_label = paste0(taxon, "\n", marker))
message(nrow(scatter_pairs), " taxon-marker pairs with raw p < 0.01 (log2FC) for scatter plots.")
if (nrow(scatter_pairs) > 0) {
  scatter_points <- correlation_input %>%
    inner_join(scatter_pairs %>% select(taxon, marker_domain, marker, marker_metric, pair_label),
               by = c("taxon", "marker_domain", "marker", "marker_metric")) %>%
    filter(is.finite(taxon_log2FC_LF_over_HF), is.finite(marker_value)) %>%
    left_join(fecal_participant_sequence %>% mutate(NID = as.character(NID)), by = "NID") %>%
    mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
           pair_label = factor(pair_label, levels = scatter_pairs$pair_label))
  scatter_fits <- scatter_points %>%
    group_by(pair_label) %>% group_split() %>%
    lapply(function(d) {
      fit <- lm(marker_value ~ taxon_log2FC_LF_over_HF, data = d)
      grid <- tibble(taxon_log2FC_LF_over_HF = seq(min(d$taxon_log2FC_LF_over_HF),
                                                   max(d$taxon_log2FC_LF_over_HF), length.out = 60))
      bind_cols(pair_label = d$pair_label[1], grid,
                as.data.frame(predict(fit, grid, interval = "confidence")))
    }) %>% bind_rows()
  scatter_annotations <- scatter_points %>%
    group_by(pair_label) %>%
    summarise(x0 = min(taxon_log2FC_LF_over_HF),
              y0 = max(marker_value) + 0.2 * (max(marker_value) - min(marker_value)),
              .groups = "drop") %>%
    left_join(
      scatter_pairs %>%
        transmute(pair_label = factor(pair_label, levels = scatter_pairs$pair_label),
                  label = sprintf("r = %.2f; n = %d\np = %.2g; q = %.2g",
                                  pearson_r, n, raw_p, BH_adjusted_p)),
      by = "pair_label"
    )
  build_taxon_scatter <- function(page) {
    ggplot(scatter_points, aes(taxon_log2FC_LF_over_HF, marker_value)) +
      geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
      geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
      geom_line(data = scatter_fits, aes(y = fit), colour = "black", linewidth = 0.8) +
      geom_line(data = scatter_fits, aes(y = lwr), colour = "black", linetype = "dotted", linewidth = 0.4) +
      geom_line(data = scatter_fits, aes(y = upr), colour = "black", linetype = "dotted", linewidth = 0.4) +
      geom_point(aes(colour = NID, shape = Sequence), size = 2.4) +
      geom_text(data = scatter_annotations, aes(x = x0, y = y0, label = label),
                inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3, lineheight = 0.95) +
      ggforce::facet_wrap_paginate(~ pair_label, ncol = 3, nrow = 4, page = page,
                                   scales = "free", drop = FALSE) +
      scale_colour_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
      labs(x = "Taxon log2FC (LF/HF)", y = "Marker log2FC (LF/HF)") +
      theme_classic(base_size = 11) +
      theme(legend.position = "none", strip.text = element_text(size = 8))
  }
  save_paged_plot(
    file.path(correlation_dir, "taxon_marker_scatter_log2FC_p_below_0.01.pdf"),
    build_taxon_scatter, n_panels = nlevels(scatter_points$pair_label), per_page = 12,
    width = 10, height = 11
  )
}

# ---- Same pairs, measured levels: taxon relative abundance vs marker level -----------
# For the taxon-marker pairs plotted above (log2FC raw p < 0.01), each panel shows the
# donors' HF and LF values: x = taxon relative abundance (%), y = marker level, both
# log10-transformed (a half-minimum-positive offset is added where zeros occur; the
# GH101 protein intensity is already on a log10 scale and is not transformed again).
# Each donor contributes two points (HF hollow, LF filled; colour = donor, shape = study
# arm) joined by a thin line. Statistic: repeated-measures correlation (within-donor
# association, donors as fixed intercepts: y ~ donor + x), reporting r_rm, p and the
# number of donors. These are descriptive companions to the selected pairs (not part
# of the BH family).
if (exists("scatter_pairs") && nrow(scatter_pairs) > 0) {
  taxon_levels <- taxon_period_long %>%
    mutate(NID = as.character(NID)) %>%
    filter(Diet %in% c("HF", "LF")) %>%
    select(NID, Diet, taxon, abundance) %>%
    pivot_wider(names_from = Diet, values_from = abundance, names_prefix = "taxon_")
  log10_offset <- function(x, prelogged = FALSE) {
    if (prelogged) return(x)
    ok <- is.finite(x)
    add <- if (all(x[ok] > 0)) 0 else min(x[ok & x > 0]) / 2
    log10(x + add)
  }
  levels_long <- correlation_input %>%
    inner_join(scatter_pairs %>% select(taxon, marker_domain, marker, marker_metric, pair_label),
               by = c("taxon", "marker_domain", "marker", "marker_metric")) %>%
    left_join(taxon_levels, by = c("NID", "taxon")) %>%
    filter(is.finite(HF), is.finite(LF), is.finite(taxon_HF), is.finite(taxon_LF)) %>%
    transmute(pair_label, taxon, marker, NID,
              x_HF = taxon_HF, x_LF = taxon_LF, y_HF = HF, y_LF = LF) %>%
    pivot_longer(c(x_HF, x_LF, y_HF, y_LF),
                 names_to = c(".value", "Diet"), names_sep = "_") %>%
    group_by(pair_label) %>%
    mutate(x_log = log10_offset(x), y_log = log10_offset(y, prelogged = marker[1] == "GH101_LOG-INT")) %>%
    ungroup() %>%
    left_join(fecal_participant_sequence %>% mutate(NID = as.character(NID)), by = "NID") %>%
    mutate(Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
           Diet = factor(Diet, levels = c("HF", "LF")),
           arm_diet = paste(Sequence, Diet, sep = "."),
           pair_label = factor(pair_label, levels = scatter_pairs$pair_label))
  rmcorr_one <- function(d) {
    d <- d %>% filter(is.finite(x_log), is.finite(y_log)) %>%
      group_by(NID) %>% filter(n() == 2) %>% ungroup() %>% droplevels()
    d$NID <- factor(d$NID)
    if (nlevels(d$NID) < 4 || sd(d$x_log) == 0) return(NULL)
    fit <- lm(y_log ~ NID + x_log, data = d)
    an <- anova(fit)
    ss_x <- an["x_log", "Sum Sq"]; ss_res <- an["Residuals", "Sum Sq"]
    stats <- tibble(
      pair_label = d$pair_label[1], n_donors = nlevels(d$NID),
      r_rm = sign(unname(coef(fit)["x_log"])) * sqrt(ss_x / (ss_x + ss_res)),
      p_value = an["x_log", "Pr(>F)"], df = an["Residuals", "Df"]
    )
    lines <- bind_rows(lapply(levels(d$NID), function(id) {
      xr <- range(d$x_log[d$NID == id])
      nd <- tibble(NID = factor(id, levels = levels(d$NID)), x_log = xr)
      bind_cols(pair_label = d$pair_label[1], NID = id, x_log = xr,
                y_fit = predict(fit, nd))
    }))
    list(stats = stats, lines = lines, data = d)
  }
  rm_list <- levels_long %>% group_by(pair_label) %>% group_split() %>%
    lapply(rmcorr_one)
  rm_list <- Filter(Negate(is.null), rm_list)
  if (length(rm_list) > 0) {
    rm_stats <- bind_rows(lapply(rm_list, `[[`, "stats")) %>%
      left_join(scatter_pairs %>% select(pair_label, taxon, marker, pearson_r_lfc = pearson_r,
                                         raw_p_lfc = raw_p) %>%
                  mutate(pair_label = factor(pair_label, levels = scatter_pairs$pair_label)),
                by = "pair_label")
    write.csv(rm_stats, file.path(correlation_dir, "taxon_marker_levels_rmcorr_pairs.csv"),
              row.names = FALSE)
    rm_lines <- bind_rows(lapply(rm_list, `[[`, "lines")) %>%
      mutate(pair_label = factor(pair_label, levels = scatter_pairs$pair_label))
    rm_points <- bind_rows(lapply(rm_list, `[[`, "data")) %>%
      mutate(pair_label = factor(pair_label, levels = scatter_pairs$pair_label))
    rm_ann <- rm_points %>%
      group_by(pair_label) %>%
      summarise(x0 = min(x_log), y0 = max(y_log) + 0.2 * (max(y_log) - min(y_log)),
                .groups = "drop") %>%
      left_join(rm_stats %>% transmute(pair_label,
                  label = sprintf("r_rm = %.2f; %d donors\np = %.2g", r_rm, n_donors, p_value)),
                by = "pair_label")
    arm_diet_shapes <- c("H2L.HF" = 1, "H2L.LF" = 16, "L2H.HF" = 0, "L2H.LF" = 15)
    build_levels_scatter <- function(page) {
      ggplot(rm_points, aes(x_log, y_log)) +
        geom_line(aes(group = NID, colour = NID), linewidth = 0.2, alpha = 0.6) +
        geom_line(data = rm_lines, aes(y = y_fit, group = NID, colour = NID), linewidth = 0.6) +
        geom_point(aes(colour = NID, shape = arm_diet), size = 2.2, stroke = 0.7) +
        geom_text(data = rm_ann, aes(x = x0, y = y0, label = label), inherit.aes = FALSE,
                  hjust = 0, vjust = 1, size = 3, lineheight = 0.95) +
        ggforce::facet_wrap_paginate(~ pair_label, ncol = 3, nrow = 4, page = page,
                                     scales = "free", drop = FALSE) +
        scale_colour_manual(values = id_colors) +
        scale_shape_manual(values = arm_diet_shapes) +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
        labs(x = "Taxon relative abundance (log10 %)",
             y = "Marker level (log10)",
             caption = "Each donor: HF (hollow) and LF (filled); circles = H2L, squares = L2H. Line per donor = repeated-measures fit (common slope).") +
        theme_classic(base_size = 11) +
        theme(legend.position = "none", strip.text = element_text(size = 8),
              plot.caption = element_text(size = 7, hjust = 0))
    }
    save_paged_plot(
      file.path(correlation_dir, "taxon_marker_levels_scatter_log2FC_pairs_p_below_0.01.pdf"),
      build_levels_scatter, n_panels = nlevels(rm_points$pair_label), per_page = 12,
      width = 10, height = 11
    )
  }
}

# =============================================================================
# Dietary fiber intake vs serum/plasma markers (Table S4)
# =============================================================================
# R/W dietary fiber intake (Fibres_g_daily, g/day; Table S4). Step 1, daily plausibility
# filter (Willett lower limits): day records with energy < 800 kcal (men) or < 500 kcal
# (women) are dropped, for all visits, before any averaging. Step 2: each donor's
# mean over the REF, HFW and LFW days left (records with both fiber
# and energy), after an energy-adequacy screen done on the multi-day averages: donors
# whose mean reported energy intake (Energy_self_calculation_Jones_Factor_kcal_daily)
# is implausibly low for the donor's BMR (Table S3, Mifflin-St Jeor) and PAL are
# excluded as under-reporters using the Goldberg cut-off (Goldberg 1991; Black 2000,
# individual level): EI:BMR < PAL x exp(-1.96 x S / 100), with
# S = sqrt(CVwEI^2 / d + CVwB^2 + CVtP^2) (CVwEI 23%, CVwB 8.5%, CVtP 15%; d = days
# of intake averaged). PAL comes from the IPAQ category (low 1.4, moderate 1.6, high
# 1.8), replaced by a single group-level PAL of 1.55 for all donors; donors without
# BMR cannot be assessed and are kept. Plotted against each
# serum/plasma marker's and stool calprotectin/LCN2 log2FC (LF/HF) (BDL at LLOD/sqrt(2)
# as elsewhere; R/W marker level vs R/W fiber is not plotted). Simple linear
# regression per marker (fiber ~ marker); R^2 and p are for the slope, BH q is
# across the markers within each x-axis choice. The header row of Table S4 is
# found by locating "Fibres_g_daily".

fiber_metric_labels <- c(log2FC_LF_over_HF = "LFC (LF/HF), log2")   # R/W level vs R/W fiber is not plotted

fiber_fit_one <- function(d) {
  if (nrow(d) < 6 || sd(d$marker_value) == 0) return(NULL)
  fit <- lm(fiber_RW ~ marker_value, data = d)
  sm <- summary(fit)
  grid <- tibble(marker_value = seq(min(d$marker_value), max(d$marker_value), length.out = 60))
  pr <- as.data.frame(predict(fit, grid, interval = "confidence"))
  list(
    stats = tibble(n = nrow(d), slope = unname(coef(fit)[2]), R2 = sm$r.squared,
                   p_value = sm$coefficients[2, 4]),
    pred = bind_cols(grid, pr)
  )
}

# Fits and plots R/W fiber vs each serum/plasma marker for a given donor table
# (fiber_RW per NID). Run on (1) the screened donors (daily plausibility + Goldberg)
# and (2) all donors with fiber records, as a sensitivity analysis without filtering.
run_fiber_correlations <- function(fiber_table, caption, suffix = "") {
  fiber_stool_outcomes <- c("STL_CALPROTECTIN_UG.G", "STL_LCN2_UG.G")
  fiber_display_lookup <- bind_rows(
    systemic_plot_map %>% select(outcome, display),
    fecal_marker_map %>% filter(outcome %in% fiber_stool_outcomes) %>% select(outcome, display)
  )
  marker_data <- bind_rows(
    systemic_marker_features %>% filter(marker %in% systemic_plot_map$outcome),
    fecal_marker_features %>% filter(marker %in% fiber_stool_outcomes)
  ) %>%
    filter(marker_metric %in% names(fiber_metric_labels)) %>%
    mutate(NID = as.character(NID)) %>%
    inner_join(fiber_table, by = "NID") %>%
    left_join(fecal_participant_sequence %>% mutate(NID = as.character(NID)), by = "NID") %>%
    mutate(
      Sequence = factor(Sequence_nid, levels = c("L2H", "H2L")),
      display = factor(fiber_display_lookup$display[match(marker, fiber_display_lookup$outcome)],
                       levels = unique(c(panel_levels, fiber_display_lookup$display)))
    ) %>%
    filter(is.finite(marker_value))
  fits <- marker_data %>%
    group_by(marker_metric, marker, display) %>% group_split() %>%
    lapply(function(d) {
      r <- fiber_fit_one(d)
      if (is.null(r)) return(NULL)
      key <- d[1, c("marker_metric", "marker", "display")]
      list(stats = bind_cols(key, r$stats), pred = bind_cols(key[rep(1, nrow(r$pred)), ], r$pred))
    })
  fits <- Filter(Negate(is.null), fits)
  results <- bind_rows(lapply(fits, `[[`, "stats")) %>%
    group_by(marker_metric) %>%
    mutate(BH_adjusted_p = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>%
    arrange(marker_metric, p_value)
  write.csv(results %>% select(-display),
            file.path(output_dir, paste0("systemic_markers_vs_RW_fiber_correlations", suffix, ".csv")),
            row.names = FALSE)
  predictions <- bind_rows(lapply(fits, `[[`, "pred"))
  make_plot <- function(metric_name, page = 1) {
    pts <- marker_data %>% filter(marker_metric == metric_name)
    prd <- predictions %>% filter(marker_metric == metric_name)
    ann <- results %>%
      filter(marker_metric == metric_name) %>%
      left_join(pts %>% group_by(display) %>%
                  summarise(x0 = min(marker_value),
                            y0 = max(fiber_RW) + 0.2 * (max(fiber_RW) - min(fiber_RW)),
                            .groups = "drop"),
                by = "display") %>%
      mutate(label = sprintf("R\u00b2 = %.2f\np = %.2g; q = %.2g", R2, p_value, BH_adjusted_p))
    g <- ggplot(pts, aes(marker_value, fiber_RW)) +
      geom_line(data = prd, aes(y = fit), colour = "black", linewidth = 0.8) +
      geom_line(data = prd, aes(y = lwr), colour = "black", linetype = "dotted", linewidth = 0.4) +
      geom_line(data = prd, aes(y = upr), colour = "black", linetype = "dotted", linewidth = 0.4) +
      geom_point(aes(colour = NID, shape = Sequence), size = 2.6) +
      geom_text(data = ann, aes(x = x0, y = y0, label = label), inherit.aes = FALSE,
                hjust = 0, vjust = 1, size = 3.2, lineheight = 0.95) +
      ggforce::facet_wrap_paginate(~ display, ncol = 3, nrow = 4, page = page,
                                   scales = "free_x", drop = FALSE) +
      scale_colour_manual(values = id_colors) + scale_shape_manual(values = shape_map) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
      labs(x = fiber_metric_labels[[metric_name]], y = "R/W dietary fiber intake (g/day)",
           caption = caption) +
      theme_classic(base_size = 12) +
      theme(legend.position = "none", strip.text = element_text(size = 10),
            plot.caption = element_text(size = 7, hjust = 0))
    if (metric_name == "log2FC_LF_over_HF") {
      g <- g + geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40")
    }
    g
  }
  for (metric_name in names(fiber_metric_labels)) {
    if (!any(marker_data$marker_metric == metric_name)) next
    local({
      mn <- metric_name
      save_paged_plot(
        file.path(output_dir, paste0("systemic_markers_vs_RW_fiber_",
                                     if (mn == "log2FC_LF_over_HF") "LFC" else "RW_level",
                                     suffix, ".pdf")),
        function(page) make_plot(mn, page),
        n_panels = n_distinct(marker_data$display[marker_data$marker_metric == mn]),
        per_page = 12, width = 9, height = 11
      )
    })
  }
  results
}

# (1) screened donors
fiber_correlation_results <- run_fiber_correlations(fiber_by_donor, fiber_caption, "")

# (2) sensitivity: no plausibility filtering (no daily or Goldberg exclusions); every
# donor with fiber records at REF/HFW/LFW, mean of all their fiber records.
fiber_by_donor_unfiltered <- tibble(
  NID = norm_id(table_s4[[s4_nid_col]]),
  VISIT = toupper(trimws(as.character(table_s4[[s4_visit_col]]))),
  fiber = as_num(table_s4[["Fibres_g_daily"]])
) %>%
  filter(!is.na(NID), NID != "", VISIT %in% c("REF", "HFW", "LFW"), is.finite(fiber)) %>%
  group_by(NID) %>%
  summarise(fiber_RW = mean(fiber), n_fiber_records = n(), .groups = "drop")
fiber_caption_unfiltered <- sprintf(
  "No plausibility filtering: all %d donors with fiber records at REF/HFW/LFW; no daily or Goldberg exclusions.",
  nrow(fiber_by_donor_unfiltered))
fiber_correlation_results_unfiltered <- run_fiber_correlations(
  fiber_by_donor_unfiltered, fiber_caption_unfiltered, "_unfiltered")

# =============================================================================
# Multiple-comparison families: one table for every correction in this script
# =============================================================================
# Counts are taken from the result objects in memory, so they always match what
# was actually corrected. All corrections are Benjamini-Hochberg (BH) unless the
# row says otherwise. "tests_per_family" is the number of p-values corrected
# together; "n_families" is how many separate corrections there are.
bh_family_row <- function(analysis, reported_in, family, data, p_col,
                          by = character(), correction = "BH", note = "") {
  if (is.null(data) || !p_col %in% names(data)) return(NULL)
  d <- data[is.finite(data[[p_col]]), , drop = FALSE]
  counts <- if (length(by) > 0) {
    dplyr::count(d, dplyr::across(dplyr::all_of(by)))$n
  } else nrow(d)
  if (length(counts) == 0 || all(counts == 0)) return(NULL)
  tibble(
    analysis = analysis, reported_in = reported_in, family_definition = family,
    correction = correction, n_families = length(counts),
    tests_per_family = if (length(unique(counts)) == 1) as.character(counts[1]) else
      paste0(min(counts), "-", max(counts)),
    total_tests = sum(counts), note = note
  )
}
uncorrected_row <- function(analysis, reported_in, why) {
  tibble(analysis = analysis, reported_in = reported_in,
         family_definition = "none", correction = "none (not corrected)",
         n_families = NA_integer_, tests_per_family = NA_character_,
         total_tests = NA_integer_, note = why)
}
five_visit_omnibus_all <- dplyr::bind_rows(lapply(five_visit_results, `[[`, "omnibus"))
five_visit_posthoc_all <- dplyr::bind_rows(lapply(five_visit_results, `[[`, "posthoc"))
three_visit_cols <- c(
  "Omnibus visit effect" = "threevisit_omnibus_p", "HF vs RE" = "threevisit_HF_vs_RE_p",
  "LF vs RE" = "threevisit_LF_vs_RE_p", "LF vs HF" = "threevisit_LF_vs_HF_p"
)

multiple_comparison_families <- dplyr::bind_rows(
  # --- Primary crossover (LF vs HF) ---------------------------------------------
  bh_family_row("Crossover LF vs HF, serum/plasma markers", "systemic_marker_LF_HF_crossover_results.csv; actual-value panels",
                "all serum and plasma markers (one contrast: LF vs HF)", systemic_hf_lf_results, "p_value"),
  bh_family_row("Crossover LF vs HF, stool markers", "stool_markers_LF_HF_crossover_results.csv",
                "all stool markers (calprotectin, LCN2, BSS, READS, predicted load 1-2)", fecal_hf_lf_results, "p_value"),
  bh_family_row("GH101 RNA: HF vs R/W, LF vs R/W and LF vs HF", "GH101_RNA_dCt_RW_HF_LF.pdf; GH101_RNA_dCt_RW_HF_LF_stats.csv",
                "the 3 comparisons shown on the R/W-HF-LF figure (R/W model x2, crossover model x1)",
                if (exists("gh101_rna_rw_posthoc")) gh101_rna_rw_posthoc %>% mutate(p_value = p_raw) else NULL,
                "p_value"),
  bh_family_row("Crossover LF vs HF, enzyme activities", "enzyme_activity_LF_HF_summary.csv",
                "all enzyme activities", enzyme_hf_lf_results, "p_value"),
  uncorrected_row("LF vs HF, GH101 DNA, RNA and protein", "GH101_LF_vs_HF_crossover_and_LOO.csv; GH101 figures",
                  "Three readouts of one hypothesis, assessed for consistency across molecular levels (a conclusion requires agreement), so no correction across them. DNA/RNA: crossover mixed model; protein: left-censored mixed model"),
  bh_family_row("Crossover LF vs HF, stool metabolites (primary + 3 N.D.-substitution models)",
                "stool_metabolite_crossover_all_results_LF_over_HF.csv; top-50 list",
                "eligible metabolites, separately for each model", metabolite_method_comparison, "raw_p", by = "method",
                note = "Top-50 list: BH q < 0.20 in the primary model"),
  bh_family_row("Two-part model, detection component, stool metabolites", "stool_metabolite_crossover_all_results_LF_over_HF.csv",
                "eligible metabolites", metabolite_two_part, "detection_p"),
  bh_family_row("Two-part model, joint 2-df test, stool metabolites", "stool_metabolite_crossover_all_results_LF_over_HF.csv",
                "eligible metabolites", metabolite_two_part, "two_part_joint_p"),
  bh_family_row("Detection-limit sensitivity models (calprotectin, LCN2, GH101, enzymes)",
                "fecal_detection_limit_method_comparison.csv (q_value_BH_within_family)",
                "outcomes within an outcome family, separately for each method and component", results, "p_value",
                by = c("outcome_family", "method", "component")),
  bh_family_row("Paired LF-HF sensitivity, serum/plasma markers", "systemic_marker_sensitivity_estimates.csv",
                "markers, separately for each method", systemic_results, "p_value", by = "method"),
  # --- R/W comparisons (relative panels) and visit-level tests -------------------
  bh_family_row("HF vs R/W and LF vs R/W, serum/plasma markers", "systemic_marker_relative_tests.csv; relative panels",
                "all serum/plasma markers x 2 contrasts (one family)", systemic_relative_tests, "p_value",
                note = "LF vs HF is taken from the crossover model, not this one"),
  bh_family_row("HF vs R/W and LF vs R/W, stool markers", "stool_markers_relative_tests.csv; relative panels",
                "all stool markers x 2 contrasts (one family)", fecal_relative_tests, "p_value"),
  bh_family_row("HF vs R/W and LF vs R/W, enzyme activities", "enzyme_activity_relative_tests.csv; relative panels",
                "all enzymes x 2 contrasts (one family)", enzyme_relative_tests, "p_value"),
  bh_family_row("All-visit omnibus (RE, HF, HW, LF, LW), by marker group", "all_visits_omnibus_tests.csv",
                "markers within the group (serum/plasma, stool markers, enzymes)", five_visit_omnibus_all, "omnibus_p", by = "group"),
  bh_family_row("All-visit post hoc contrasts, by marker group", "all_visits_posthoc_contrasts.csv; all-visit figure brackets",
                "markers x all pairwise contrasts within the group (one family per group)", five_visit_posthoc_all, "p_value", by = "group",
                note = "Brackets mark BH q < 0.05"),
  bh_family_row("Visit tests RE/HF/LF, serum/plasma markers", "systemic_marker_visit_tests.csv",
                "markers, separately for each contrast", systemic_visit_tests, "p_value", by = "contrast"),
  # --- Stool metabolites -------------------------------------------------------
  dplyr::bind_rows(lapply(names(three_visit_cols), function(nm) {
    bh_family_row(paste0("Three-visit (RE, HF, LF) model, ", nm, ", stool metabolites"),
                  "stool_metabolite_crossover_all_results_LF_over_HF.csv; top-25 LOO figure",
                  "eligible metabolites", metabolite_three_visit, three_visit_cols[[nm]])
  })),
  bh_family_row("Selected-metabolite visit tests (fallback only)", "selected_metabolite_visit_tests.csv",
                "selected metabolites, separately for each contrast", selected_visit_tests, "p_value", by = "contrast",
                note = "Panel labels use the three-visit family above when available"),
  bh_family_row("Stool metabolite profile, pairwise PERMANOVA", "stool_metabolite_pairwise_PERMANOVA_PERMDISP.csv",
                "the 3 visit pairs", pairwise_profile_tests, "permanova_p"),
  bh_family_row("Stool metabolite profile, pairwise PERMDISP", "stool_metabolite_pairwise_PERMANOVA_PERMDISP.csv",
                "the 3 visit pairs", pairwise_profile_tests, "permdisp_p"),
  # --- Heatmap screen and correlations -----------------------------------------
  bh_family_row("LF/HF shift screen for heatmap markers", "heatmap_marker_LF_HF_shift_and_LOO_screen.csv",
                "markers within each marker domain", marker_screen, "p_value", by = "marker_domain",
                note = "Selection uses raw p < SHIFT_ALPHA unless SHIFT_USE_BH is TRUE, plus LOO max p < LOO_ALPHA"),
  bh_family_row("R/W dietary fiber vs serum/plasma marker, no plausibility filtering (sensitivity)", "systemic_markers_vs_RW_fiber_*_unfiltered.pdf / _correlations_unfiltered.csv",
                "markers (serum/plasma plus stool calprotectin and LCN2), LFC only", if (exists("fiber_correlation_results_unfiltered")) fiber_correlation_results_unfiltered else NULL,
                "p_value", by = "marker_metric"),
  bh_family_row("R/W dietary fiber vs serum/plasma marker (regression slope)", "systemic_markers_vs_RW_fiber_*.pdf / _correlations.csv",
                "markers (serum/plasma plus stool calprotectin and LCN2), LFC only", if (exists("fiber_correlation_results")) fiber_correlation_results else NULL,
                "p_value", by = "marker_metric"),
  bh_family_row("Taxon-marker Pearson correlations", "taxon_marker_correlation_heatmap_*.pdf",
                "all taxon-marker pairs, both metrics (log2FC and R/W average) together, incl. R/W dietary fiber, Age/BMI bins and R/W Shannon", correlation_results, "raw_p",
                note = "Open circle = raw p < 0.01; filled circle = BH q < 0.05"),
  # --- Not corrected ----------------------------------------------------------
  uncorrected_row("Leave-one-participant-out max p", "loo_* columns; LOO max p on the figures",
                  "Descriptive robustness measure (largest p across omissions); not a hypothesis test"),
  uncorrected_row("BSS ordinal sensitivity model", "stool_markers_LF_HF_crossover_results.csv",
                  "Single pre-specified sensitivity test"),
  uncorrected_row("Taxon vs marker levels, repeated-measures correlation (selected pairs)", "taxon_marker_levels_rmcorr_pairs.csv; taxon_marker_levels_scatter_*.pdf",
                  "Descriptive companion to pairs already selected by the log2FC heatmap (raw p < 0.01, BH across all pairs there); not a separate family"),
  bh_family_row("GH101 DNA and RNA: pre-selected visit comparisons (HF, HW, LF, LW vs RE; LF vs HF)",
                "GH101_DNA_HUMAnN_CoPM.pdf; GH101_RNA_dCt_all_visits.pdf; GH101_DNA_RNA_all_visit_tests.csv",
                "the 5 pre-selected comparisons within each readout (DNA; RNA)",
                if (exists("gh101_preselected_results")) gh101_preselected_results else NULL,
                "p_value", by = "group", note = "Brackets mark BH q < 0.05; all five from the all-visit model")
)
write.csv(multiple_comparison_families,
          file.path(output_dir, "multiple_comparison_families.csv"), row.names = FALSE)
message("Multiple-comparison families recorded: ", nrow(multiple_comparison_families),
        " rows (multiple_comparison_families.csv).")

message("Systemic-marker, stool-metabolite and taxon-marker correlation analyses complete.")

