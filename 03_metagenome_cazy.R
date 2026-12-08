# LUXFICO mucin-targeting enzyme crossover analysis: Cayman CAZymes and
# SulfAtlas sulfatases analysed and plotted together. HUMAnN rows are used only
# in a separate sensitivity analysis (section 6c).
#
# Input:
#   the supplementary tables workbook (path set in config.R)
#   - Table S11: col A = family, col B = Tool (Cayman / SulfAtlas / HUMAnN),
#                col C = Units, columns D onward = samples named NID_VISIT_DAY
#                (headers are on Excel row 4). Cayman + SulfAtlas are pooled;
#                outputs go to <output_dir>/Cayman_SulfAtlas/.
#   - Table S7: sample metadata, used only to recover intervention sequence/ARM
#
# Main outputs:
#   1) participant-level LF - HF log2 fold-change matrix
#   2) per-family descriptive and crossover-model statistics
#   3) Ward.D2 dendrogram and participant cluster assignments (k selected from
#      the data: silhouette / gap / consensus PAC)
#   4) optional heatmap PDF

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(ggplot2)
})

# Use Satterthwaite degrees of freedom for emmeans contrasts of lmerTest models
# (the emmeans default is Kenward-Roger), matching the lmerTest coefficient tests.
emmeans::emm_options(lmer.df = "satterthwaite")

# -----------------------------------------------------------------------------
# 1. User settings
# -----------------------------------------------------------------------------

# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")
input_file <- workbook_file
output_dir <- file.path(output_root, "cayman_cazy_mucin")

assay_sheet <- "Table S11"
metadata_sheet <- "Table S7"
header_row <- 4L
# Number of clusters is selected from the data (silhouette / gap / consensus
# PAC; see section 7). Set n_clusters_override to an integer to force a value.
n_clusters_override <- NA_integer_
n_clusters <- 3L  # placeholder; replaced by the selected k in section 7
make_heatmap <- TRUE

# A single pseudocount is added to the period-averaged abundance before log2
# transformation: log2(abundance + 1). Set to NA_real_ to instead use half the
# smallest positive value in the data.
pseudocount_override <- 1

# S11 tools to analyse together. HUMAnN-mapped CAZy is excluded (duplicated
# with Cayman and incomplete). Cayman (CAZymes) and SulfAtlas (sulfatases) are
# pooled into one analysis and one heatmap.
tools_to_run <- c("Cayman", "SulfAtlas")
base_output_dir <- output_dir

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(input_file), dir.exists(output_dir))

# -----------------------------------------------------------------------------
# 2. Mucin-targeting family definitions
# -----------------------------------------------------------------------------

# Original panel (GH163 removed: it is an N-glycan endo-GlcNAcase). Cayman and
# SulfAtlas ids are analysed together; family names are disjoint between tools.
# Families absent from S11 are skipped automatically.
strict_mucin <- c(
  "S1_20", "S1_15", "S1_16", "S1_46", "S1_11",
  "GH33", "GH29", "GH95", "GH20", "GH84",
  "GH109", "GH101", "GH129", "GH123"
)

supportive_mucin <- c(
  "CBM40", "CBM47",
  "GH2", "GH35", "GH42", "GH59",
  "GH27", "GH36",
  "GH16", "GH16_3", "GH16_8", "GH16_24", "GH98", "GH136",
  "GH110", "CBM51"   # literature-based additions (GH16_3; blood group epitopes)
)

tier1_label <- "Strict colonic mucin"
tier2_label <- "Supportive mucin-associated"

mucin_order <- c(strict_mucin, supportive_mucin)

target_lookup <- c(
  S1_20 = "Sulfate", S1_15 = "Sulfate", S1_16 = "Sulfate",
  S1_46 = "Sulfate", S1_11 = "Sulfate",
  GH33 = "Sialic acid", CBM40 = "Sialic acid",
  GH29 = "Fucose", GH95 = "Fucose", CBM47 = "Fucose",
  GH2 = "Galactose", GH35 = "Galactose", GH42 = "Galactose",
  GH59 = "Galactose",
  GH20 = "GlcNAc", GH84 = "GlcNAc",
  GH27 = "GalNAc", GH36 = "GalNAc", GH109 = "GalNAc",
  GH101 = "Core O-glycan", GH129 = "Core O-glycan",
  GH123 = "Core O-glycan",
  GH16 = "Internal O-glycan", GH16_8 = "Internal O-glycan",
  GH16_24 = "Internal O-glycan", GH98 = "Internal O-glycan",
  GH136 = "Internal O-glycan", GH16_3 = "Internal O-glycan",
  GH110 = "Blood group epitope", CBM51 = "Blood group epitope"
)

# "Targets dietary fiber (DF)?" column of the heatmap. Labels for the original
# panel are taken from the user's Cayman Table S1-based figure; GH110 follows
# Cayman S1 (DF); CBM51 has no Cayman S1 annotation (NA = unknown).
df_lookup <- tibble::tribble(
  ~family,   ~targets_df, ~df_label,
  "S1_20",   FALSE, "GAG,Mucin",
  "S1_15",   TRUE,  "DF,Mucin",
  "S1_16",   TRUE,  "DF,Mucin",
  "S1_46",   FALSE, "GAG,Mucin",
  "S1_11",   TRUE,  "DF,Mucin",
  "GH33",    FALSE, "Mucin,HMO, sialic acid",
  "CBM40",   FALSE, "Unk: sialic acid",
  "GH29",    FALSE, "Mucin,HMO",
  "GH95",    FALSE, "Mucin,HMO",
  "CBM47",   TRUE,  "Unk: fucosylated glycans",
  "GH2",     TRUE,  "DF,Mucin,HMO",
  "GH35",    TRUE,  "DF,Mucin",
  "GH42",    TRUE,  "DF,Mucin,HMO",
  "GH59",    FALSE, "Mucin",
  "GH20",    FALSE, "Mucin,HMO, GlcNAc",
  "GH84",    FALSE, "GAG,Mucin",
  "GH109",   FALSE, "Mucin",
  "GH27",    TRUE,  "DF,Mucin",
  "GH36",    TRUE,  "DF,Mucin",
  "GH101",   FALSE, "Mucin",
  "GH129",   FALSE, "Mucin",
  "GH123",   FALSE, "Mucin",
  "GH16",    TRUE,  "DF,GAG,Mucin",
  "GH16_8",  TRUE,  "DF,Mucin",
  "GH16_3",  TRUE,  "DF (Cayman); mucin (lit.)",
  "GH16_24", FALSE, "Unk: GlcNAc, GalNAc",
  "GH98",    TRUE,  "DF,Mucin",
  "GH136",   FALSE, "Mucin,HMO",
  "GH110",   TRUE,  "DF (Cayman); blood group B (lit.)",
  "CBM51",   NA,    "Unk: not in Cayman S1 (lit.)"
)

# Literature support for panel additions / families not tagged mucin by Cayman.
panel_lit_notes <- tibble::tribble(
  ~family,   ~doi,
  "GH16_24", "10.1074/jbc.M103589200",
  "GH16_3",  NA_character_,   # literature DOI to be added
  "GH110",   "10.1042/EBC20220121",
  "CBM51",   "10.1111/febs.70793"
)

family_class <- tibble(
  family = mucin_order,
  evidence_group = if_else(family %in% strict_mucin, tier1_label, tier2_label),
  target = unname(target_lookup[family]),
  database = NA_character_  # set inside the analysis loop
)

clean_family <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_replace("^(CAZy|CAYMAN)[_: ]+", "") %>%
    str_replace_all("\\.", "_")
}

# -----------------------------------------------------------------------------
# 3. Read and reshape Table S11
# -----------------------------------------------------------------------------

raw_s11 <- read_excel(
  input_file,
  sheet = assay_sheet,
  skip = header_row - 1L,
  col_names = TRUE,
  .name_repair = "minimal"
)

if (ncol(raw_s11) < 2L) stop("Table S11 contains fewer than two columns.")
names(raw_s11)[1] <- "family_raw"
tool_idx <- which(tolower(trimws(names(raw_s11))) == "tool")
if (length(tool_idx) != 1L) stop("Table S11 needs exactly one 'Tool' column.")
names(raw_s11)[tool_idx] <- "Tool"
units_idx <- which(tolower(trimws(names(raw_s11))) == "units")
raw_s11$Tool <- str_trim(as.character(raw_s11$Tool))
message("S11 rows by Tool: ",
        paste(names(table(raw_s11$Tool)), table(raw_s11$Tool), sep = "=",
              collapse = ", "))

# =============================================================================
# Cayman and SulfAtlas rows are analysed TOGETHER in one run (family names are
# disjoint between them and both are RPKM). HUMAnN rows are never used: they
# duplicate Cayman family names and would be pooled with them. The single-pass
# loop is kept only so the body stays indented-free and unchanged.
# =============================================================================
for (tool_name in "Cayman_SulfAtlas") {
message("==== Run: ", tool_name, " (tools: ",
        paste(tools_to_run, collapse = " + "), ") ====")
output_dir <- file.path(base_output_dir, tool_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
family_class$database <- if_else(str_detect(family_class$family, "^S1_"),
                                 "SulfAtlas", "Cayman")
tool_units <- if (length(units_idx) == 1L) {
  paste(unique(na.omit(as.character(
    raw_s11[[units_idx]][raw_s11$Tool %in% tools_to_run]))), collapse = "/")
} else NA_character_

assay_long <- raw_s11 %>%
  filter(Tool %in% tools_to_run) %>%
  mutate(family = clean_family(family_raw)) %>%
  filter(family %in% mucin_order) %>%
  select(family, everything(), -family_raw) %>%
  # Keep only sample columns (NID_VISIT_DAY); drops annotation columns such as
  # "Tool", which would otherwise be character and break pivot_longer().
  select(family, matches("_(REF|HFD|HFW|LFD|LFW)_[^_]+$")) %>%
  mutate(across(-family, as.character)) %>%
  pivot_longer(-family, names_to = "SampleID", values_to = "abundance") %>%
  mutate(
    SampleID = str_trim(SampleID),
    abundance = suppressWarnings(as.numeric(abundance))
  ) %>%
  filter(!is.na(abundance), !is.na(SampleID), SampleID != "")

if (nrow(assay_long) == 0L) {
  stop("No requested mucin-targeting families were found in Table S11.")
}

# Parse from the right so NID itself may contain underscores.
sample_parsed <- assay_long %>%
  extract(
    SampleID,
    into = c("NID", "VISITCODE", "DAY"),
    regex = "^(.*)_(REF|HFD|HFW|LFD|LFW)_([^_]+)$",
    remove = FALSE,
    convert = FALSE
  ) %>%
  filter(VISITCODE %in% c("HFD", "LFD")) %>%
  mutate(
    Diet = recode(VISITCODE, HFD = "HF", LFD = "LF"),
    Diet = factor(Diet, levels = c("LF", "HF"))
  )

if (anyNA(sample_parsed$NID)) {
  bad <- unique(sample_parsed$SampleID[is.na(sample_parsed$NID)])
  stop("Could not parse sample name(s): ", paste(head(bad, 10), collapse = ", "))
}

# Average days 5-7 with equal weight within participant-period, matching the
# primary microbiome crossover analysis unit.
period_abundance <- sample_parsed %>%
  group_by(NID, Diet, family) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    n_day_samples = n(),
    .groups = "drop"
  )

positive_values <- period_abundance$abundance[
  is.finite(period_abundance$abundance) & period_abundance$abundance > 0
]
if (length(positive_values) == 0L) stop("S11 has no positive mucin-family values.")

pseudocount <- if (is.finite(pseudocount_override)) {
  pseudocount_override
} else {
  min(positive_values) / 2
}
if (!is.finite(pseudocount) || pseudocount <= 0) {
  stop("The selected pseudocount must be finite and > 0.")
}

period_abundance <- period_abundance %>%
  mutate(log2_abundance = log2(abundance + pseudocount))

# -----------------------------------------------------------------------------
# 4. Add Sequence and Period (same parameterization as the primary analysis)
# -----------------------------------------------------------------------------

# S7's header row may differ from S11's, so try several skip values until an
# ARM/Sequence column appears.
read_s7 <- function(skip) {
  read_excel(input_file, sheet = metadata_sheet, skip = skip,
             col_names = TRUE, .name_repair = "unique")
}
arm_names <- c("ARM", "Sequence", "DietSequence")
raw_s7 <- NULL
for (sk in unique(c(header_row - 1L, 0:8))) {
  cand <- read_s7(sk)
  if (any(toupper(trimws(names(cand))) %in% toupper(arm_names))) {
    raw_s7 <- cand
    break
  }
}
if (is.null(raw_s7)) {
  stop("No ARM/Sequence column found in Table S7 (first rows scanned). ",
       "Columns with default skip: ",
       paste(names(read_s7(header_row - 1L)), collapse = ", "))
}
names(raw_s7) <- trimws(names(raw_s7))

standardize_sequence <- function(x) {
  z <- toupper(str_replace_all(str_trim(as.character(x)), "[^A-Z0-9]", ""))
  case_when(
    z %in% c("H2L", "HFLF", "HFTHENLF", "1") ~ "H2L",
    z %in% c("L2H", "LFHF", "LFTHENHF", "2") ~ "L2H",
    TRUE ~ NA_character_
  )
}

find_col <- function(dat, candidates) {
  hit <- which(toupper(names(dat)) %in% toupper(candidates))
  if (length(hit) == 0L) return(NA_integer_)
  hit[1]
}

seq_col <- find_col(raw_s7, arm_names)
if (is.na(seq_col)) {
  stop("Could not identify ARM/Sequence column in Table S7. Columns: ",
       paste(names(raw_s7), collapse = ", "))
}

# NID = first number before the first underscore of an NID_VISIT_DAY sample-ID
# column. Prefer a named NID column; otherwise find the column whose values
# look like NID_VISIT_DAY.
nid_col <- find_col(raw_s7, c("NID", "Participant", "ParticipantID", "DonorID"))
sample_id_pat <- "^\\d+_[A-Za-z]+_[^_]+$"
if (is.na(nid_col)) {
  id_hits <- vapply(raw_s7, function(v) {
    v <- as.character(v); v <- v[!is.na(v)]
    length(v) > 0 && mean(str_detect(str_trim(v), sample_id_pat)) > 0.5
  }, logical(1))
  if (!any(id_hits)) {
    stop("No NID or NID_VISIT_DAY-style column found in Table S7. Columns: ",
         paste(names(raw_s7), collapse = ", "))
  }
  nid_col <- which(id_hits)[1]
}
nid_values <- as.character(raw_s7[[nid_col]]) %>%
  str_trim() %>%
  str_extract("^\\d+")

sequence_key <- tibble(
  NID = nid_values,
  Sequence = standardize_sequence(raw_s7[[seq_col]])
) %>%
  filter(!is.na(NID), NID != "", !is.na(Sequence)) %>%
  distinct(NID, Sequence)

if (anyDuplicated(sequence_key$NID)) {
  stop("At least one NID maps to more than one sequence in Table S7.")
}

analysis_long <- period_abundance %>%
  left_join(sequence_key, by = "NID") %>%
  mutate(
    Period = case_when(
      Sequence == "H2L" & Diet == "HF" ~ "1",
      Sequence == "H2L" & Diet == "LF" ~ "2",
      Sequence == "L2H" & Diet == "LF" ~ "1",
      Sequence == "L2H" & Diet == "HF" ~ "2",
      TRUE ~ NA_character_
    ),
    NID = factor(NID),
    Diet = factor(Diet, levels = c("LF", "HF")),
    Period = factor(Period, levels = c("1", "2")),
    Sequence = factor(Sequence, levels = c("L2H", "H2L"))
  )

if (anyNA(analysis_long[c("NID", "Diet", "Period", "Sequence")])) {
  missing_nid <- unique(as.character(analysis_long$NID[is.na(analysis_long$Sequence)]))
  stop("Missing crossover mapping for NID(s): ",
       paste(missing_nid, collapse = ", "))
}

# -----------------------------------------------------------------------------
# 5. Participant-specific LF - HF log2 fold changes
# -----------------------------------------------------------------------------

participant_lfc_long <- analysis_long %>%
  select(NID, family, Diet, log2_abundance) %>%
  distinct() %>%
  pivot_wider(names_from = Diet, values_from = log2_abundance) %>%
  mutate(
    log2FC_LF_vs_HF = LF - HF,
    paired = is.finite(LF) & is.finite(HF)
  ) %>%
  left_join(family_class, by = "family") %>%
  arrange(match(family, mucin_order), NID)

participant_lfc_matrix <- participant_lfc_long %>%
  filter(paired) %>%
  select(family, NID, log2FC_LF_vs_HF) %>%
  pivot_wider(names_from = NID, values_from = log2FC_LF_vs_HF) %>%
  arrange(match(family, mucin_order))

write.csv(
  participant_lfc_long,
  file.path(output_dir, "participant_LF_vs_HF_log2FC_long.csv"),
  row.names = FALSE
)
write.csv(
  participant_lfc_matrix,
  file.path(output_dir, "participant_LF_vs_HF_log2FC_matrix.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 6. Updated primary crossover model per family
#    log2 abundance ~ Diet + Period + Sequence + (1 | NID)
# -----------------------------------------------------------------------------

fit_family <- function(fam) {
  dat <- analysis_long %>% filter(family == fam) %>% droplevels()

  descriptive <- participant_lfc_long %>%
    filter(family == fam, paired) %>%
    summarise(
      n_participants_paired = n(),
      n_LF_increase = sum(log2FC_LF_vs_HF > 0, na.rm = TRUE),
      proportion_LF_increase = mean(log2FC_LF_vs_HF > 0, na.rm = TRUE),
      percent_LF_increase = 100 * proportion_LF_increase,
      mean_participant_log2FC = mean(log2FC_LF_vs_HF, na.rm = TRUE),
      median_participant_log2FC = median(log2FC_LF_vs_HF, na.rm = TRUE)
    )

  tryCatch({
    fit <- lmer(
      log2_abundance ~ Diet + Period + Sequence + (1 | NID),
      data = dat,
      REML = TRUE
    )
    emm <- emmeans(fit, ~ Diet)
    # With Diet levels LF, HF, this explicitly estimates LF - HF.
    ctr <- summary(
      contrast(emm, method = list("LF - HF" = c(1, -1))),
      infer = c(TRUE, TRUE),
      adjust = "none"
    ) %>%
      as.data.frame()

    bind_cols(
      tibble(
        family = fam,
        model_log2FC_LF_vs_HF = ctr$estimate[1],
        SE = ctr$SE[1],
        df = ctr$df[1],
        CI_low = ctr$lower.CL[1],
        CI_high = ctr$upper.CL[1],
        p_value = ctr$p.value[1],
        singular_fit = isSingular(fit, tol = 1e-5),
        model_status = "ok"
      ),
      descriptive
    )
  }, error = function(e) {
    bind_cols(
      tibble(
        family = fam,
        model_log2FC_LF_vs_HF = NA_real_, SE = NA_real_, df = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, p_value = NA_real_,
        singular_fit = NA, model_status = conditionMessage(e)
      ),
      descriptive
    )
  })
}

family_results <- map_dfr(intersect(mucin_order, unique(analysis_long$family)),
                          fit_family) %>%
  left_join(family_class, by = "family") %>%
  mutate(q_value_BH = p.adjust(p_value, method = "BH")) %>%
  arrange(match(family, mucin_order))

write.csv(
  family_results,
  file.path(output_dir, "mucin_family_LF_vs_HF_summary_and_models.csv"),
  row.names = FALSE
)

# Tidy results table for the predefined mucin-targeting families (one row per\r\n# family, in mucin_order).
mucin_outcome_results <- family_results %>%
  transmute(
    Outcome = if_else(
      database == "SulfAtlas",
      "Change in gut microbiota sulfatase abundance across study periods",
      "Change in gut microbiota CAZyme abundance across study periods"),
    Type = "Secondary",
    Family = family,
    Tool = database,
    Units = tool_units,
    Evidence_group = evidence_group,
    Target = target,
    N_paired = n_participants_paired,
    N_LF_increase = n_LF_increase,
    Percent_LF_increase = round(percent_LF_increase, 1),
    Mean_participant_log2FC_LF_minus_HF = round(mean_participant_log2FC, 3),
    Median_participant_log2FC_LF_minus_HF = round(median_participant_log2FC, 3),
    Model_log2FC_LF_minus_HF = round(model_log2FC_LF_vs_HF, 3),
    SE = round(SE, 3),
    CI95_low = round(CI_low, 3),
    CI95_high = round(CI_high, 3),
    P_value = signif(p_value, 3),
    Q_value_BH = signif(q_value_BH, 3),
    Model_status = model_status,
    Singular_fit = singular_fit,
    Model = "log2(abundance + pseudocount) ~ Diet + Period + Sequence + (1 | NID); REML",
    Pseudocount = pseudocount
  )

write.csv(
  mucin_outcome_results,
  file.path(output_dir, "mucin_outcome_results.csv"),
  row.names = FALSE
)

# Panel annotation: tier, target, dietary-fiber flag/label and DOIs.
panel_annotation <- family_class %>%
  filter(family %in% family_results$family) %>%
  left_join(df_lookup, by = "family") %>%
  left_join(panel_lit_notes, by = "family")
write.csv(panel_annotation,
          file.path(output_dir, "panel_annotation_target_DF_and_literature.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 6b. Sensitivity analyses (Cayman families on the panel)
#     Primary: REML crossover model on log2(abundance + 1) (table above).
#     (1) alternative pseudocount: half the smallest positive value
#     (2) Period 1 only, unpaired HF-first vs LF-first (Welch t-test; removes
#         any carryover; ~half the participants)
#     (3) non-parametric: Wilcoxon signed-rank on participant LF - HF log2FC
#     "Significant" = BH q < 0.05 computed within the Cayman panel families,
#     separately for the primary model and each sensitivity analysis.
# -----------------------------------------------------------------------------

cay_fams <- family_class %>%
  filter(database == "Cayman", family %in% family_results$family) %>%
  pull(family)
alt_pseudocount <- min(positive_values) / 2

sens_one <- function(fam) {
  dat <- analysis_long %>% filter(family == fam) %>% droplevels()
  prim <- family_results %>% filter(family == fam)
  na_res <- c(est = NA_real_, p = NA_real_)

  s_pc <- tryCatch({
    d <- dat %>% mutate(y = log2(abundance + alt_pseudocount))
    fit <- lmer(y ~ Diet + Period + Sequence + (1 | NID), data = d, REML = TRUE)
    ctr <- summary(
      contrast(emmeans(fit, ~ Diet), method = list("LF - HF" = c(1, -1))),
      infer = c(TRUE, TRUE), adjust = "none"
    )
    c(est = ctr$estimate[1], p = ctr$p.value[1])
  }, error = function(e) na_res)

  d1 <- dat %>% filter(Period == "1")
  s_p1 <- tryCatch({
    tt <- t.test(log2_abundance ~ Diet, data = d1)  # levels: LF, HF
    c(est = unname(tt$estimate[1] - tt$estimate[2]), p = tt$p.value)
  }, error = function(e) na_res)

  lfc <- participant_lfc_long %>%
    filter(family == fam, paired) %>% pull(log2FC_LF_vs_HF)
  s_w <- tryCatch({
    wt <- suppressWarnings(wilcox.test(lfc, mu = 0, exact = FALSE))
    c(est = median(lfc), p = wt$p.value)
  }, error = function(e) na_res)

  tibble(
    family = fam,
    primary_est = prim$model_log2FC_LF_vs_HF, primary_p = prim$p_value,
    pseudo_est = unname(s_pc["est"]), pseudo_p = unname(s_pc["p"]),
    period1_n = nrow(d1),
    period1_est = unname(s_p1["est"]), period1_p = unname(s_p1["p"]),
    wilcox_est = unname(s_w["est"]), wilcox_p = unname(s_w["p"])
  )
}

if (length(cay_fams) > 0L) {
  sens_tbl <- map_dfr(cay_fams, sens_one) %>%
    mutate(
      primary_q = p.adjust(primary_p, method = "BH"),
      pseudo_q = p.adjust(pseudo_p, method = "BH"),
      period1_q = p.adjust(period1_p, method = "BH"),
      wilcox_q = p.adjust(wilcox_p, method = "BH")
    )
  write.csv(
    sens_tbl,
    file.path(output_dir, "sensitivity_cayman_families.csv"),
    row.names = FALSE
  )

}

# -----------------------------------------------------------------------------
# 6c. Sensitivity analysis with HUMAnN-mapped CAZy (CoPM)
#     HUMAnN is NOT used in the main analysis (duplicated with Cayman and
#     incomplete). Here it is a sensitivity check on the same predefined
#     families that HUMAnN covers, mirroring the all-visit design of the taxa
#     script: log2(CoPM + 1) ~ StudyPeriod + Sequence + (1 | NID), REML, on
#     participant-period means (RE, HF, HW, LF, LW). Reports (1) the omnibus
#     StudyPeriod effect and (2) the post-hoc LF vs HF contrast.
#     BH is applied across families, separately for (1) and (2).
# -----------------------------------------------------------------------------

hum_levels <- c("RE", "HF", "HW", "LF", "LW")
hum_long <- raw_s11 %>%
  filter(Tool == "HUMAnN") %>%
  mutate(family = clean_family(family_raw)) %>%
  filter(family %in% mucin_order) %>%
  select(family, matches("_(REF|HFD|HFW|LFD|LFW)_[^_]+$")) %>%
  mutate(across(-family, as.character)) %>%
  pivot_longer(-family, names_to = "SampleID", values_to = "abundance") %>%
  mutate(abundance = suppressWarnings(as.numeric(abundance))) %>%
  filter(is.finite(abundance)) %>%
  extract(SampleID, into = c("NID", "VISITCODE", "DAY"),
          regex = "^(.*)_(REF|HFD|HFW|LFD|LFW)_([^_]+)$",
          remove = FALSE, convert = FALSE) %>%
  mutate(StudyPeriod = recode(VISITCODE, REF = "RE", HFD = "HF", HFW = "HW",
                              LFD = "LF", LFW = "LW"))

hum_results <- NULL
if (nrow(hum_long) > 0L) {
  hum_period <- hum_long %>%
    group_by(NID, StudyPeriod, family) %>%
    summarise(abundance = mean(abundance), .groups = "drop")
  hum_pos <- hum_period$abundance[hum_period$abundance > 0]
  hum_pc <- if (is.finite(pseudocount_override)) pseudocount_override else min(hum_pos) / 2
  hum_period <- hum_period %>%
    mutate(log2_abundance = log2(abundance + hum_pc)) %>%
    left_join(sequence_key, by = "NID") %>%
    filter(!is.na(Sequence)) %>%
    mutate(
      NID = factor(NID),
      StudyPeriod = factor(StudyPeriod, levels = hum_levels),
      Sequence = factor(Sequence, levels = c("L2H", "H2L"))
    )

  fit_hum <- function(fam) {
    dat <- hum_period %>% filter(family == fam) %>% droplevels()
    empty <- tibble(
      family = fam, n_periods = n_distinct(dat$StudyPeriod),
      omnibus_F = NA_real_, omnibus_df1 = NA_real_, omnibus_df2 = NA_real_,
      omnibus_p = NA_real_, LF_minus_HF = NA_real_, SE = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, posthoc_p = NA_real_,
      singular_fit = NA, status = NA_character_
    )
    if (!all(c("HF", "LF") %in% levels(dat$StudyPeriod))) {
      empty$status <- "HF/LF not both present"
      return(empty)
    }
    tryCatch({
      fit <- lmer(log2_abundance ~ StudyPeriod + Sequence + (1 | NID),
                  data = dat, REML = TRUE)
      an <- as.data.frame(anova(fit))
      sp <- an["StudyPeriod", ]
      emm <- emmeans(fit, ~ StudyPeriod)
      w <- setNames(rep(0, nlevels(dat$StudyPeriod)), levels(dat$StudyPeriod))
      w[c("LF", "HF")] <- c(1, -1)
      ctr <- summary(contrast(emm, method = list("LF - HF" = w)),
                     infer = c(TRUE, TRUE), adjust = "none") %>%
        as.data.frame()
      empty %>% mutate(
        omnibus_F = sp[["F value"]], omnibus_df1 = sp[["NumDF"]],
        omnibus_df2 = sp[["DenDF"]], omnibus_p = sp[["Pr(>F)"]],
        LF_minus_HF = ctr$estimate[1], SE = ctr$SE[1],
        CI_low = ctr$lower.CL[1], CI_high = ctr$upper.CL[1],
        posthoc_p = ctr$p.value[1],
        singular_fit = isSingular(fit, tol = 1e-5), status = "ok"
      )
    }, error = function(e) {
      empty$status <- conditionMessage(e)
      empty
    })
  }

  hum_results <- map_dfr(intersect(mucin_order, unique(hum_period$family)),
                         fit_hum) %>%
    mutate(omnibus_q = p.adjust(omnibus_p, method = "BH"),
           posthoc_q = p.adjust(posthoc_p, method = "BH")) %>%
    left_join(
      family_results %>%
        select(family, cayman_or_sulf_LF_minus_HF = model_log2FC_LF_vs_HF,
               cayman_or_sulf_q = q_value_BH),
      by = "family"
    )
  write.csv(hum_results,
            file.path(output_dir, "sensitivity_humann_period_effect.csv"),
            row.names = FALSE)
}


# -----------------------------------------------------------------------------
# 6e. Whole-repertoire PERMANOVA 
#     Primary: ALL Cayman CAZy families (RPKM; direct annotation, more robust
#     than HUMAnN's mapping-table/reference-genome approach), following the
#     taxonomy (02_metagenome_taxa.R) design: Bray-Curtis on participant-period
#     mean profiles (days 5-7 averaged; RE/HF/HW/LF/LW), Dist ~ StudyPeriod +
#     Sequence (marginal), permutations restricted within participant; paired
#     post hoc contrasts (BH across 10); crossover Dist ~ Diet + Period +
#     Sequence; betadisper dispersion check.
#     Sensitivity: (a) the same tests on ALL HUMAnN-mapped CAZy families (CoPM),
#     (b) the same tests restricted to the mucin-targeting Cayman panel,
#     (c) Period 1-only unpaired HF-first vs LF-first PERMANOVA for each set.
#     SulfAtlas is excluded here (sulfatases are not CAZymes).
# -----------------------------------------------------------------------------

suppressPackageStartupMessages(library(vegan))
nperm_cazy <- 9999L
set.seed(20261203)

make_cazy_profiles <- function(tools, fam_keep = NULL) {
  long <- raw_s11 %>%
    filter(Tool %in% tools) %>%
    mutate(family = clean_family(family_raw))
  if (!is.null(fam_keep)) long <- long %>% filter(family %in% fam_keep)
  long <- long %>%
    select(family, matches("_(REF|HFD|HFW|LFD|LFW)_[^_]+$")) %>%
    mutate(across(-family, as.character)) %>%
    pivot_longer(-family, names_to = "SampleID", values_to = "abundance") %>%
    mutate(abundance = suppressWarnings(as.numeric(abundance))) %>%
    filter(is.finite(abundance)) %>%
    extract(SampleID, into = c("NID", "VISITCODE", "DAY"),
            regex = "^(.*)_(REF|HFD|HFW|LFD|LFW)_([^_]+)$",
            remove = TRUE, convert = FALSE) %>%
    mutate(StudyPeriod = recode(VISITCODE, REF = "RE", HFD = "HF", HFW = "HW",
                                LFD = "LF", LFW = "LW"))
  if (nrow(long) == 0L) stop("No S11 rows for tools: ", paste(tools, collapse = ", "))
  prof <- long %>%
    group_by(NID, StudyPeriod, family) %>%
    summarise(abundance = mean(abundance), .groups = "drop") %>%
    inner_join(sequence_key, by = "NID") %>%
    mutate(ProfileID = paste(NID, StudyPeriod, sep = "__"))
  wide <- prof %>%
    select(ProfileID, family, abundance) %>%
    pivot_wider(names_from = family, values_from = abundance, values_fill = 0)
  mat <- as.matrix(wide[, -1, drop = FALSE])
  rownames(mat) <- wide$ProfileID
  mat <- mat[rowSums(mat) > 0, colSums(mat) > 0, drop = FALSE]  # Bray needs non-empty profiles
  meta <- prof %>%
    distinct(ProfileID, NID, StudyPeriod, Sequence) %>%
    slice(match(rownames(mat), ProfileID)) %>%
    mutate(
      NID = factor(NID),
      Sequence = factor(Sequence, levels = c("L2H", "H2L")),
      StudyPeriod = factor(StudyPeriod, levels = hum_levels)
    )
  stopifnot(identical(rownames(mat), meta$ProfileID))
  list(mat = mat, meta = meta, n_families = ncol(mat))
}

run_cazy_permanova <- function(pp, label) {
  mat <- pp$mat; meta <- pp$meta
  perm_design <- function(m) {
    h <- how(nperm = nperm_cazy); setBlocks(h) <- m$NID; h
  }
  tidy_row <- function(fit, term) {
    r <- as.data.frame(fit)[term, , drop = FALSE]
    tibble(df = r$Df, R2 = r$R2, F = r$F, p = r$`Pr(>F)`)
  }

  omni <- adonis2(vegdist(mat, "bray") ~ StudyPeriod + Sequence, data = meta,
                  permutations = perm_design(meta), by = "margin")
  omnibus <- tidy_row(omni, "StudyPeriod") %>%
    mutate(dataset = label, analysis = "omnibus_StudyPeriod",
           n_profiles = nrow(meta), n_participants = n_distinct(meta$NID),
           n_families = pp$n_families)

  # Crossover (HF/LF only): Dist ~ Diet + Period + Sequence
  xo_meta <- meta %>%
    filter(StudyPeriod %in% c("HF", "LF")) %>%
    mutate(
      Diet = factor(as.character(StudyPeriod), levels = c("LF", "HF")),
      Period = factor(if_else((Sequence == "H2L" & Diet == "HF") |
                                (Sequence == "L2H" & Diet == "LF"), "1", "2"),
                      levels = c("1", "2"))
    ) %>%
    group_by(NID) %>% filter(n_distinct(Diet) == 2) %>% ungroup()
  xo_mat <- mat[xo_meta$ProfileID, , drop = FALSE]
  xo_mat <- xo_mat[, colSums(xo_mat) > 0, drop = FALSE]
  xo_d <- vegdist(xo_mat, "bray")
  xo <- adonis2(xo_d ~ Diet + Period + Sequence, data = xo_meta,
                permutations = perm_design(xo_meta), by = "margin")
  crossover <- tidy_row(xo, "Diet") %>%
    mutate(dataset = label, analysis = "crossover_Diet",
           n_profiles = nrow(xo_meta), n_participants = n_distinct(xo_meta$NID),
           n_families = ncol(xo_mat))

  # Paired post hoc contrasts among the five study periods
  pairs <- map_dfr(combn(hum_levels, 2, simplify = FALSE), function(pair) {
    pm <- meta %>%
      filter(StudyPeriod %in% pair) %>%
      group_by(NID) %>% filter(n_distinct(StudyPeriod) == 2) %>% ungroup() %>%
      mutate(StudyPeriod = factor(as.character(StudyPeriod), levels = pair)) %>%
      arrange(NID, StudyPeriod)
    pmat <- mat[pm$ProfileID, , drop = FALSE]
    pmat <- pmat[, colSums(pmat) > 0, drop = FALSE]
    pd <- vegdist(pmat, "bray")
    fit <- adonis2(pd ~ StudyPeriod, data = pm, permutations = perm_design(pm),
                   by = "margin")
    bd <- permutest(betadisper(pd, pm$StudyPeriod), permutations = perm_design(pm))
    tidy_row(fit, "StudyPeriod") %>%
      mutate(dataset = label, analysis = "pairwise_StudyPeriod",
             contrast = paste(pair[2], "vs", pair[1]),
             n_profiles = nrow(pm), n_participants = n_distinct(pm$NID),
             n_families = ncol(pmat),
             dispersion_p = unname(bd$tab[1, "Pr(>F)"]))
  }) %>%
    mutate(p_BH = p.adjust(p, "BH"), dispersion_p_BH = p.adjust(dispersion_p, "BH"))

  # Period 1 only (unpaired HF-first vs LF-first)
  p1_meta <- meta %>%
    filter((Sequence == "H2L" & StudyPeriod == "HF") |
             (Sequence == "L2H" & StudyPeriod == "LF")) %>%
    mutate(Diet = factor(as.character(StudyPeriod), levels = c("LF", "HF")))
  p1_mat <- mat[p1_meta$ProfileID, , drop = FALSE]
  p1_mat <- p1_mat[, colSums(p1_mat) > 0, drop = FALSE]
  p1 <- adonis2(vegdist(p1_mat, "bray") ~ Diet, data = p1_meta,
                permutations = nperm_cazy, by = "margin")
  period1 <- tidy_row(p1, "Diet") %>%
    mutate(dataset = label, analysis = "period1_only_Diet",
           n_profiles = nrow(p1_meta), n_participants = n_distinct(p1_meta$NID),
           n_families = ncol(p1_mat))

  list(omnibus = omnibus, crossover = crossover, pairs = pairs, period1 = period1)
}

cazy_sets <- list(
  HUMAnN_all_CAZy        = make_cazy_profiles("HUMAnN"),
  Cayman_all_CAZy        = make_cazy_profiles("Cayman"),
  Cayman_mucin_panel     = make_cazy_profiles("Cayman", fam_keep = mucin_order)
)
message("PERMANOVA feature sets (families with signal): ",
        paste(names(cazy_sets), vapply(cazy_sets, `[[`, numeric(1), "n_families"),
              sep = "=", collapse = ", "))
cazy_perm <- imap(cazy_sets, run_cazy_permanova)

cazy_perm_all <- bind_rows(lapply(cazy_perm, function(x) {
  bind_rows(x$omnibus, x$crossover, x$pairs, x$period1)
}))
write.csv(cazy_perm_all, file.path(output_dir, "cazy_permanova_results.csv"),
          row.names = FALSE)


# -----------------------------------------------------------------------------
# 6f. MaAsLin2 feature-level analysis, Cayman and HUMAnN run SEPARATELY
#     (all CAZy families of each annotation; SulfAtlas excluded). Same unit and
#     model as the family-level crossover analysis: participant-period means
#     (HF and LF), fixed effects Diet + Period + Sequence, random intercept for
#     participant, linear model on log2 abundance (MaAsLin2 LOG transform;
#     zeros replaced by half the smallest non-zero value per feature), no
#     normalisation (RPKM / CoPM already normalised), HF = reference so the Diet
#     coefficient is LF - HF (log2), BH q across features, features present in
#     < 10% of profiles filtered. Results complement the PERMANOVA; the
#     mucin-targeting subset is flagged in the output.
# -----------------------------------------------------------------------------

maaslin_results <- NULL
if (requireNamespace("Maaslin2", quietly = TRUE)) {
  run_maaslin_set <- function(label, tools) {
    pp <- make_cazy_profiles(tools)
    md <- pp$meta %>%
      filter(StudyPeriod %in% c("HF", "LF")) %>%
      group_by(NID) %>% filter(n_distinct(StudyPeriod) == 2) %>% ungroup() %>%
      mutate(
        Diet = as.character(StudyPeriod),
        Period = if_else((Sequence == "H2L" & Diet == "HF") |
                           (Sequence == "L2H" & Diet == "LF"), "1", "2"),
        Sequence = as.character(Sequence),
        NID = as.character(NID)
      )
    feat <- as.data.frame(pp$mat[md$ProfileID, , drop = FALSE])
    feat <- feat[, colSums(feat) > 0, drop = FALSE]
    meta_df <- as.data.frame(md[, c("NID", "Diet", "Period", "Sequence")])
    rownames(meta_df) <- md$ProfileID
    out_sub <- file.path(output_dir, paste0("maaslin2_", label))
    fit <- Maaslin2::Maaslin2(
      input_data = feat, input_metadata = meta_df, output = out_sub,
      fixed_effects = c("Diet", "Period", "Sequence"),
      random_effects = "NID",
      reference = c("Diet,HF", "Period,1", "Sequence,L2H"),
      normalization = "NONE", transform = "LOG", analysis_method = "LM",
      correction = "BH", min_abundance = 0, min_prevalence = 0.1,
      standardize = FALSE, plot_heatmap = FALSE, plot_scatter = FALSE,
      cores = 1
    )
    fit$results %>%
      filter(metadata == "Diet", value == "LF") %>%
      transmute(dataset = label, feature, log2FC_LF_vs_HF = coef, stderr, N,
                N_not_zero = N.not.zero, p_value = pval, q_value_BH = qval,
                mucin_panel_family = feature %in% make.names(mucin_order))
  }
  maaslin_results <- bind_rows(
    run_maaslin_set("Cayman", "Cayman"),
    run_maaslin_set("HUMAnN", "HUMAnN")
  )
  write.csv(maaslin_results, file.path(output_dir, "maaslin2_diet_LF_vs_HF.csv"),
            row.names = FALSE)

} else {
  warning("Maaslin2 not installed; skipping section 6f.")
}

# -----------------------------------------------------------------------------
# 6d. Participant-level response heterogeneity and a-priori response scores
#     (1) Do participants truly differ in their LF - HF response? Random Diet
#         slope per participant (day-level data, 3 days per period) vs
#         random-intercept-only model, for the scores and for each family.
#     (2) Scores defined from the Cayman-based DF column (df_lookup), not from
#         the data: mucin-specific families (no DF target) vs DF-shared
#         families; plus a global shift (median LFC of all detectable
#         Cayman/SulfAtlas families).
#     (3) Plots: scatter of the scores per participant (no hard clusters) and
#         a heatmap ordered by mucin-specific score (section 8).
#     (4) Per-participant z-score of each score against abundance-matched random
#         family sets, which removes any global (broad) shift.
# -----------------------------------------------------------------------------

add_period <- function(df) {
  df %>%
    left_join(sequence_key, by = "NID") %>%
    filter(!is.na(Sequence)) %>%
    mutate(
      Period = factor(case_when(
        Sequence == "H2L" & Diet == "HF" ~ "1",
        Sequence == "H2L" & Diet == "LF" ~ "2",
        Sequence == "L2H" & Diet == "LF" ~ "1",
        Sequence == "L2H" & Diet == "HF" ~ "2"
      ), levels = c("1", "2")),
      Sequence = factor(Sequence, levels = c("L2H", "H2L")),
      Diet = factor(Diet, levels = c("LF", "HF")),
      NID = factor(NID)
    )
}

# --- Panel groups from the DF column (NA / unknown families are excluded) ----
panel_fams_present <- unique(as.character(participant_lfc_long$family))
mucin_fams <- df_lookup$family[df_lookup$family %in% panel_fams_present &
                                 df_lookup$targets_df %in% FALSE]
df_fams <- df_lookup$family[df_lookup$family %in% panel_fams_present &
                              df_lookup$targets_df %in% TRUE]

# --- Background: all Cayman/SulfAtlas families, HF/LF samples ---------------
bg_long <- raw_s11 %>%
  filter(Tool %in% tools_to_run) %>%
  mutate(family = clean_family(family_raw)) %>%
  select(family, matches("_(HFD|LFD)_[^_]+$")) %>%
  mutate(across(-family, as.character)) %>%
  pivot_longer(-family, names_to = "SampleID", values_to = "abundance") %>%
  mutate(abundance = suppressWarnings(as.numeric(abundance))) %>%
  filter(is.finite(abundance)) %>%
  extract(SampleID, into = c("NID", "VISITCODE", "DAY"),
          regex = "^(.*)_(HFD|LFD)_([^_]+)$", remove = FALSE, convert = FALSE) %>%
  mutate(Diet = recode(VISITCODE, HFD = "HF", LFD = "LF"))

bg_period <- bg_long %>%
  group_by(NID, Diet, family) %>%
  summarise(abundance = mean(abundance), .groups = "drop")

# Keep families detected (> 0) in at least half of participant-periods.
bg_detect <- bg_period %>%
  group_by(family) %>%
  summarise(frac_detected = mean(abundance > 0),
            mean_log2 = mean(log2(abundance + pseudocount)), .groups = "drop")
bg_ok <- bg_detect$family[bg_detect$frac_detected >= 0.5 |
                            bg_detect$family %in% c(mucin_fams, df_fams)]

bg_lfc <- bg_period %>%
  filter(family %in% bg_ok) %>%
  mutate(y = log2(abundance + pseudocount)) %>%
  select(NID, Diet, family, y) %>%
  pivot_wider(names_from = Diet, values_from = y) %>%
  mutate(lfc = LF - HF) %>%
  select(NID, family, lfc) %>%
  pivot_wider(names_from = NID, values_from = lfc)
bg_lfc_mat <- as.matrix(bg_lfc[, -1]); rownames(bg_lfc_mat) <- bg_lfc$family

# --- Observed scores ---------------------------------------------------------
obs_mucin <- colMeans(bg_lfc_mat[mucin_fams, , drop = FALSE], na.rm = TRUE)
obs_df <- colMeans(bg_lfc_mat[df_fams, , drop = FALSE], na.rm = TRUE)
global_shift <- apply(bg_lfc_mat, 2, median, na.rm = TRUE)

# --- (4) Abundance-matched random family sets --------------------------------
set.seed(123)
n_null <- 2000L
fam_mean_log2 <- setNames(bg_detect$mean_log2, bg_detect$family)[rownames(bg_lfc_mat)]
brks <- unique(quantile(fam_mean_log2, probs = seq(0, 1, 0.1), na.rm = TRUE))
fam_bin <- as.character(cut(fam_mean_log2, breaks = brks, include.lowest = TRUE,
                            labels = FALSE))
names(fam_bin) <- rownames(bg_lfc_mat)
excluded_from_pool <- c(mucin_order, mucin_fams, df_fams)
pools <- split(names(fam_bin)[!names(fam_bin) %in% excluded_from_pool],
               fam_bin[!names(fam_bin) %in% excluded_from_pool])

null_scores <- function(fams, B = n_null) {
  tb <- table(fam_bin[fams])
  out <- matrix(NA_real_, B, ncol(bg_lfc_mat),
                dimnames = list(NULL, colnames(bg_lfc_mat)))
  for (b in seq_len(B)) {
    pick <- unlist(lapply(names(tb), function(bn) {
      pool <- pools[[bn]]
      sample(pool, tb[[bn]], replace = length(pool) < tb[[bn]])
    }))
    out[b, ] <- colMeans(bg_lfc_mat[pick, , drop = FALSE], na.rm = TRUE)
  }
  out
}
score_vs_null <- function(obs, null) {
  nm <- colMeans(null)
  excess <- obs - nm
  z <- excess / apply(null, 2, sd)
  p <- vapply(seq_along(obs), function(i)
    (1 + sum(abs(null[, i] - nm[i]) >= abs(excess[i]))) / (nrow(null) + 1),
    numeric(1))
  list(excess = excess, z = z, p = p)
}
sv_m <- score_vs_null(obs_mucin, null_scores(mucin_fams))
sv_d <- score_vs_null(obs_df, null_scores(df_fams))

participant_scores <- tibble(
  NID = names(obs_mucin),
  n_mucin_specific_families = length(mucin_fams),
  n_DF_shared_families = length(df_fams),
  score_mucin_specific = unname(obs_mucin),
  score_DF_shared = unname(obs_df),
  global_shift = unname(global_shift[names(obs_mucin)]),
  mucin_excess_vs_matched_random = unname(sv_m$excess),
  mucin_z = unname(sv_m$z), mucin_p_empirical = unname(sv_m$p),
  DF_excess_vs_matched_random = unname(sv_d$excess),
  DF_z = unname(sv_d$z), DF_p_empirical = unname(sv_d$p)
) %>%
  mutate(
    # Descriptive a-priori label; |z| >= 2 is a convention, not a test.
    response_pattern = case_when(
      mucin_z >= 2 ~ "Mucin-specific increase",
      mucin_z <= -2 ~ "Mucin-specific decrease",
      TRUE ~ "No clear mucin signature"
    )
  ) %>%
  arrange(desc(score_mucin_specific))
write.csv(participant_scores,
          file.path(output_dir, "participant_response_scores.csv"),
          row.names = FALSE)

score_summary <- bind_rows(lapply(
  c("score_mucin_specific", "score_DF_shared", "global_shift",
    "mucin_excess_vs_matched_random", "DF_excess_vs_matched_random"),
  function(v) {
    x <- participant_scores[[v]]; x <- x[is.finite(x)]
    tt <- t.test(x)
    tibble(measure = v, n = length(x), mean = mean(x), CI_low = tt$conf.int[1],
           CI_high = tt$conf.int[2], p_one_sample_t = tt$p.value)
  }
))
write.csv(score_summary, file.path(output_dir, "participant_response_scores_summary.csv"),
          row.names = FALSE)

# --- (1) Heterogeneity of the Diet effect between participants ---------------
het_test <- function(dat) {
  dat <- add_period(dat)
  ctl <- lmerControl(check.conv.singular = "ignore")
  tryCatch({
    m_full <- lmer(y ~ Diet + Period + Sequence + (1 + Diet | NID), data = dat,
                   REML = TRUE, control = ctl)
    m_red <- lmer(y ~ Diet + Period + Sequence + (1 | NID), data = dat,
                  REML = TRUE, control = ctl)
    lr <- max(0, 2 * (as.numeric(logLik(m_full)) - as.numeric(logLik(m_red))))
    # Boundary-corrected null: 0.5 chi2(1) + 0.5 chi2(2) for a random slope.
    p <- 0.5 * pchisq(lr, 1, lower.tail = FALSE) + 0.5 * pchisq(lr, 2, lower.tail = FALSE)
    vc <- as.data.frame(VarCorr(m_full))
    slope_sd <- vc$sdcor[vc$grp == "NID" & vc$var1 == "DietHF" & is.na(vc$var2)]
    tibble(slope_SD_participant_response = ifelse(length(slope_sd), slope_sd, NA_real_),
           LRT = lr, p_value = p, singular_fit = isSingular(m_full, tol = 1e-5),
           status = "ok")
  }, error = function(e) tibble(slope_SD_participant_response = NA_real_, LRT = NA_real_,
                                p_value = NA_real_, singular_fit = NA,
                                status = conditionMessage(e)))
}

day_scores <- function(fams, label) {
  sample_parsed %>%
    filter(family %in% fams) %>%
    group_by(NID, Diet, DAY) %>%
    summarise(y = mean(log2(abundance + pseudocount)), .groups = "drop") %>%
    mutate(outcome = label)
}
day_global <- bg_long %>%
  filter(family %in% bg_ok) %>%
  group_by(NID, Diet, DAY) %>%
  summarise(y = mean(log2(abundance + pseudocount)), .groups = "drop") %>%
  mutate(outcome = "global_all_families")

score_inputs <- list(
  mucin_specific_score = day_scores(mucin_fams, "mucin_specific_score"),
  DF_shared_score = day_scores(df_fams, "DF_shared_score"),
  global_all_families = day_global
)
het_scores <- bind_rows(lapply(names(score_inputs), function(nm) {
  bind_cols(tibble(outcome = nm, level = "score"), het_test(score_inputs[[nm]]))
}))
het_fams <- bind_rows(lapply(c(mucin_fams, df_fams), function(fm) {
  d1 <- sample_parsed %>% filter(family == fm) %>%
    transmute(NID, Diet, y = log2(abundance + pseudocount))
  bind_cols(tibble(outcome = fm, level = "family"), het_test(d1))
})) %>%
  mutate(q_value_BH = p.adjust(p_value, method = "BH"))
het_all <- bind_rows(het_scores, het_fams)
write.csv(het_all, file.path(output_dir, "response_heterogeneity_tests.csv"),
          row.names = FALSE)
message("Response heterogeneity (random Diet slope vs random intercept), scores: ",
        paste(sprintf("%s p = %.3g", het_scores$outcome, het_scores$p_value),
              collapse = "; "))

# --- (3a) Scatter plots (no hard clusters) -----------------------------------
pat_cols <- c("Mucin-specific increase" = "#d7301f",
              "Mucin-specific decrease" = "#2b8cbe",
              "No clear mucin signature" = "#969696")
label_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
  ggrepel::geom_text_repel(size = 3, max.overlaps = Inf, min.segment.length = 0.2)
} else {
  geom_text(size = 3, nudge_y = 0.02, check_overlap = TRUE)
}
p_scores <- ggplot(participant_scores,
                   aes(score_DF_shared, score_mucin_specific, label = NID)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, colour = "grey80") +
  geom_point(aes(fill = global_shift), shape = 21, size = 3.5, colour = "grey30") +
  scale_fill_gradient2(low = "#349a47", mid = "white", high = "#ef3b39",
                       midpoint = 0, name = "Global shift\n(median LFC)") +
  label_layer +
  labs(x = "DF-shared families: mean log2FC (LF - HF)",
       y = "Mucin-specific families: mean log2FC (LF - HF)",
       title = "Participant response: mucin-specific vs DF-shared CAZyme/sulfatase families") +
  theme_classic(base_size = 11)
p_excess <- ggplot(participant_scores,
                   aes(DF_excess_vs_matched_random, mucin_excess_vs_matched_random,
                       label = NID, fill = response_pattern)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(shape = 21, size = 3.5, colour = "grey30") +
  scale_fill_manual(values = pat_cols, name = "Mucin-specific\nz vs matched random") +
  label_layer +
  labs(x = "DF-shared: excess log2FC over abundance-matched random families",
       y = "Mucin-specific: excess log2FC over abundance-matched random families",
       title = "Response relative to random families (global shift removed)") +
  theme_classic(base_size = 11)
pdf(file.path(output_dir, "participant_response_scatter.pdf"), width = 8, height = 6.5)
print(p_scores); print(p_excess)
dev.off()

# -----------------------------------------------------------------------------
# 7. Ward.D2 clustering of participant response profiles (k selected below)
# -----------------------------------------------------------------------------

# Clustering and heatmap use the full predefined panel.
cluster_matrix <- participant_lfc_long %>%
  filter(paired) %>%
  select(NID, family, log2FC_LF_vs_HF) %>%
  pivot_wider(names_from = family, values_from = log2FC_LF_vs_HF) %>%
  as.data.frame()

rownames(cluster_matrix) <- as.character(cluster_matrix$NID)
cluster_matrix$NID <- NULL
cluster_matrix <- as.matrix(cluster_matrix)

# Keep informative families, then median-impute only for calculating Euclidean
# distances. The exported/heatmap matrix retains missing values.
keep <- apply(cluster_matrix, 2, function(z) {
  sum(is.finite(z)) >= 5L && sd(z, na.rm = TRUE) > 0
})
cluster_for_distance <- cluster_matrix[, keep, drop = FALSE]

if (nrow(cluster_for_distance) < n_clusters) {
  stop("Fewer participants than requested Ward clusters.")
}
if (ncol(cluster_for_distance) == 0L) {
  stop("No informative mucin families remain for clustering.")
}

for (j in seq_len(ncol(cluster_for_distance))) {
  missing <- !is.finite(cluster_for_distance[, j])
  cluster_for_distance[missing, j] <-
    median(cluster_for_distance[, j], na.rm = TRUE)
}

# --- Input transformation for clustering ---------------------------------------
# Euclidean distance on raw LFC is dominated by a few extreme values (single
# families / participants with very large |LFC|), so Ward tends to split off a
# small outlier group instead of the visible pattern (broad increase on LF vs
# mixed). Options for `cluster_input`:
#   "raw"  : untransformed LFC (previous behaviour)
#   "tanh" : soft-clip, tanh(LFC / s), s = 2 x median |LFC|; keeps direction and
#            breadth of change, limits the weight of extreme values (default)
#   "clip" : hard winsorising at +/- 1 log2 unit
#   "sign" : direction only (+1 / -1): "how many families go up"
# The heatmap still shows the raw LFC; the transformation only enters the
# distance calculation (state this in the legend/Methods).
cluster_input <- "tanh"
tf_cluster <- function(x, how) {
  s <- 2 * median(abs(x[is.finite(x)]))
  switch(how,
         raw  = x,
         tanh = tanh(x / s),
         clip = pmax(pmin(x, 1), -1),
         sign = sign(x),
         stop("Unknown cluster_input: ", how))
}

# Compare the options so the choice is transparent (written to CSV): cluster
# sizes, silhouette, and how strongly the clusters separate participants by
# global shift (median LFC of all Cayman/SulfAtlas families) and by the share of
# panel families increased on LF (eta^2 from a one-way ANOVA).
eta2 <- function(y, g) {
  ok <- is.finite(y)
  if (sum(ok) < 3L || nlevels(factor(g[ok])) < 2L) return(NA_real_)
  a <- summary(aov(y[ok] ~ factor(g[ok])))[[1]]
  a[1, "Sum Sq"] / sum(a[, "Sum Sq"])
}
cmp_shift <- participant_scores$global_shift[
  match(rownames(cluster_for_distance), participant_scores$NID)]
cmp_pct_up <- rowMeans(cluster_matrix[rownames(cluster_for_distance), , drop = FALSE] > 0,
                       na.rm = TRUE)
cluster_input_comparison <- bind_rows(lapply(
  c("raw", "tanh", "clip", "sign"), function(how) {
    xm <- tf_cluster(cluster_for_distance, how)
    dm <- dist(xm)
    hc <- hclust(dm, "ward.D2")
    bind_rows(lapply(2:4, function(k) {
      cl <- cutree(hc, k)
      tibble(
        transform = how, k = k,
        cluster_sizes = paste(sort(as.integer(table(cl)), decreasing = TRUE),
                              collapse = "/"),
        mean_silhouette = mean(cluster::silhouette(cl, dm)[, "sil_width"]),
        eta2_global_shift = eta2(cmp_shift, cl),
        eta2_pct_families_up = eta2(cmp_pct_up, cl)
      )
    }))
  }
))
write.csv(cluster_input_comparison,
          file.path(output_dir, "cluster_input_transform_comparison.csv"),
          row.names = FALSE)
print(as.data.frame(cluster_input_comparison))

cluster_for_distance <- tf_cluster(cluster_for_distance, cluster_input)
message("Clustering on LFC transformed as: ", cluster_input)

# --- Choose the number of clusters (k) from the data, not a fixed prior value --
# Criteria for k = 2..8 on the same distance matrix used for clustering:
#   * mean silhouette width (higher is better)
#   * gap statistic, Tibshirani 1-SE rule (B = 500)
#   * consensus PAC, proportion of ambiguous pairs (0.1 < consensus < 0.9) over
#     500 subsamples of 80% of participants and families (lower is better)
# The gap-statistic k (at least 2) is used unless n_clusters_override is set in
# the settings. All criteria are written to cluster_number_selection.csv/.pdf.
k_max <- min(8L, nrow(cluster_for_distance) - 1L)
k_range <- 2:k_max
dist_all <- dist(cluster_for_distance, method = "euclidean")
hc_all <- hclust(dist_all, method = "ward.D2")
sil_by_k <- vapply(k_range, function(k) {
  mean(cluster::silhouette(cutree(hc_all, k), dist_all)[, "sil_width"])
}, numeric(1))

set.seed(123)
ward_fun <- function(x, k) list(cluster = cutree(hclust(dist(x), "ward.D2"), k))
gap_fit <- cluster::clusGap(cluster_for_distance, FUNcluster = ward_fun,
                            K.max = k_max, B = 500, verbose = FALSE)
gap_tab <- as.data.frame(gap_fit$Tab)
gap_k <- cluster::maxSE(gap_tab$gap, gap_tab$SE.sim, method = "firstSEmax")

n_item_sel <- nrow(cluster_for_distance)
tog <- lapply(k_range, function(k) matrix(0, n_item_sel, n_item_sel))
smp <- matrix(0, n_item_sel, n_item_sel)
for (r in seq_len(500L)) {
  ii <- sort(sample.int(n_item_sel, max(k_max, round(0.8 * n_item_sel))))
  ff <- sort(sample.int(ncol(cluster_for_distance),
                        max(2L, round(0.8 * ncol(cluster_for_distance)))))
  hc_r <- hclust(dist(cluster_for_distance[ii, ff, drop = FALSE]), "ward.D2")
  for (m in seq_along(k_range)) {
    cl_r <- cutree(hc_r, k_range[m])
    tog[[m]][ii, ii] <- tog[[m]][ii, ii] + outer(cl_r, cl_r, "==")
  }
  smp[ii, ii] <- smp[ii, ii] + 1
}
pac_by_k <- vapply(seq_along(k_range), function(m) {
  cons <- tog[[m]] / pmax(smp, 1)
  v <- cons[upper.tri(cons)]
  mean(v > 0.1 & v < 0.9)
}, numeric(1))

k_selection <- tibble(
  k = k_range, mean_silhouette = sil_by_k,
  gap = gap_tab$gap[k_range], gap_SE = gap_tab$SE.sim[k_range],
  PAC = pac_by_k
)
write.csv(k_selection, file.path(output_dir, "cluster_number_selection.csv"),
          row.names = FALSE)
pdf(file.path(output_dir, "cluster_number_selection.pdf"), width = 11, height = 4)
op <- par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
plot(k_range, sil_by_k, type = "b", xlab = "k", ylab = "Mean silhouette width",
     main = "Silhouette (higher = better)")
plot(k_range, gap_tab$gap[k_range], type = "b", xlab = "k", ylab = "Gap",
     main = "Gap statistic (1-SE rule)")
arrows(k_range, gap_tab$gap[k_range] - gap_tab$SE.sim[k_range], k_range,
       gap_tab$gap[k_range] + gap_tab$SE.sim[k_range], length = 0.03, angle = 90, code = 3)
plot(k_range, pac_by_k, type = "b", xlab = "k", ylab = "PAC",
     main = "Consensus PAC (lower = better)")
par(op)
dev.off()

k_by_sil <- k_range[which.max(sil_by_k)]
k_by_pac <- k_range[which.min(pac_by_k)]
n_clusters <- if (is.finite(n_clusters_override)) {
  as.integer(n_clusters_override)
} else {
  max(2L, as.integer(gap_k))
}
message(sprintf(
  "Cluster number: gap (1-SE) k = %d; max silhouette k = %d; min PAC k = %d; using k = %d%s",
  gap_k, k_by_sil, k_by_pac, n_clusters,
  if (is.finite(n_clusters_override)) " (override)" else ""
))

ward_hc <- hclust(dist(cluster_for_distance, method = "euclidean"),
                  method = "ward.D2")
ward_cluster <- cutree(ward_hc, k = n_clusters)

cluster_assignments <- tibble(
  NID = names(ward_cluster),
  Ward_D2_cluster = unname(ward_cluster)
) %>%
  arrange(Ward_D2_cluster, NID)

write.csv(
  cluster_assignments,
  file.path(output_dir, "participant_WardD2_clusters.csv"),
  row.names = FALSE
)

# What distinguishes the clusters (original LFC scale)
cluster_profile_summary <- tibble(
  NID = names(ward_cluster), cluster = unname(ward_cluster),
  global_shift = participant_scores$global_shift[match(names(ward_cluster), participant_scores$NID)],
  mucin_score = participant_scores$score_mucin_specific[match(names(ward_cluster), participant_scores$NID)],
  pct_panel_families_up = 100 * rowMeans(
    cluster_matrix[names(ward_cluster), , drop = FALSE] > 0, na.rm = TRUE),
  mean_LFC_panel = rowMeans(cluster_matrix[names(ward_cluster), , drop = FALSE], na.rm = TRUE)
) %>%
  group_by(cluster) %>%
  summarise(n = n(), across(c(global_shift, mucin_score, pct_panel_families_up,
                              mean_LFC_panel), mean), .groups = "drop")
write.csv(cluster_profile_summary,
          file.path(output_dir, "cluster_profile_summary.csv"), row.names = FALSE)
print(as.data.frame(cluster_profile_summary))

pdf(file.path(output_dir, "participant_WardD2_dendrogram.pdf"),
    width = 10, height = 6)
plot(
  ward_hc,
  main = "Mucin-targeting enzyme responses: Ward.D2 clustering",
  sub = "Participant profiles based on LF - HF log2 fold changes",
  xlab = "Participant", ylab = "Euclidean distance"
)
rect.hclust(ward_hc, k = n_clusters, border = 2:(n_clusters + 1L))
dev.off()

saveRDS(
  list(
    hclust = ward_hc,
    clusters = cluster_assignments,
    distance_input = cluster_for_distance,
    pseudocount = pseudocount
  ),
  file.path(output_dir, "WardD2_clustering_objects.rds")
)

# -----------------------------------------------------------------------------
# 7b. Cluster stability (consensus / subsampling, same approach as
#     ConsensusClusterPlus: 80% of participants and 80% of families per
#     replicate, Ward.D2 on Euclidean distance, k = n_clusters).
#     For each pair of participants: proportion of replicates, among those that
#     sampled both, in which they clustered together (consensus matrix).
# -----------------------------------------------------------------------------

stability_reps <- 1000L
p_item <- 0.8
p_feature <- 0.8
set.seed(123)

part_ids <- rownames(cluster_for_distance)
n_part <- length(part_ids)
together <- matrix(0, n_part, n_part, dimnames = list(part_ids, part_ids))
sampled <- together

for (r in seq_len(stability_reps)) {
  ii <- sort(sample.int(n_part, max(n_clusters, round(p_item * n_part))))
  ff <- sort(sample.int(ncol(cluster_for_distance),
                        max(2L, round(p_feature * ncol(cluster_for_distance)))))
  sub <- cluster_for_distance[ii, ff, drop = FALSE]
  cl_r <- cutree(hclust(dist(sub), method = "ward.D2"), k = n_clusters)
  same <- outer(cl_r, cl_r, "==")
  together[ii, ii] <- together[ii, ii] + same
  sampled[ii, ii] <- sampled[ii, ii] + 1
}
consensus <- together / pmax(sampled, 1)
diag(consensus) <- 1

orig_cl <- ward_cluster[part_ids]
participant_stability <- map_dfr(part_ids, function(p) {
  own <- setdiff(part_ids[orig_cl == orig_cl[p]], p)
  oth <- part_ids[orig_cl != orig_cl[p]]
  other_by_cluster <- tapply(consensus[p, oth], orig_cl[oth], mean)
  tibble(
    NID = p,
    Ward_D2_cluster = unname(orig_cl[p]),
    consensus_with_own_cluster = if (length(own)) mean(consensus[p, own]) else NA_real_,
    max_consensus_with_other_cluster = if (length(oth)) max(other_by_cluster) else NA_real_
  )
}) %>%
  mutate(stability_margin = consensus_with_own_cluster -
           max_consensus_with_other_cluster) %>%
  arrange(Ward_D2_cluster, desc(consensus_with_own_cluster))

cluster_stability <- participant_stability %>%
  group_by(Ward_D2_cluster) %>%
  summarise(
    n_participants = n(),
    mean_within_cluster_consensus = mean(consensus_with_own_cluster, na.rm = TRUE),
    min_participant_consensus = min(consensus_with_own_cluster, na.rm = TRUE),
    n_participants_margin_below_0.2 = sum(stability_margin < 0.2, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(participant_stability,
          file.path(output_dir, "cluster_stability_by_participant.csv"),
          row.names = FALSE)
write.csv(cluster_stability,
          file.path(output_dir, "cluster_stability_by_cluster.csv"),
          row.names = FALSE)
write.csv(consensus, file.path(output_dir, "cluster_consensus_matrix.csv"))

ord <- ward_hc$order
pdf(file.path(output_dir, "cluster_consensus_matrix.pdf"), width = 8, height = 8)
stats::heatmap(
  consensus[ord, ord], Rowv = NA, Colv = NA, scale = "none", symm = TRUE,
  col = colorRampPalette(c("white", "#252525"))(50),
  main = paste0("Consensus matrix (", stability_reps, " subsamples; ",
                p_item * 100, "% participants, ", p_feature * 100, "% families)")
)
dev.off()

stability_vec <- setNames(participant_stability$consensus_with_own_cluster,
                          participant_stability$NID)
message("Cluster stability (mean within-cluster consensus): ",
        paste(sprintf("cluster %d = %.2f", cluster_stability$Ward_D2_cluster,
                      cluster_stability$mean_within_cluster_consensus),
              collapse = "; "))

# -----------------------------------------------------------------------------
# 8. Optional heatmap (same Ward.D2 column dendrogram)
# -----------------------------------------------------------------------------

if (make_heatmap) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE) ||
      !requireNamespace("circlize", quietly = TRUE)) {
    warning("ComplexHeatmap/circlize not installed; CSV and dendrogram outputs were created.")
  } else {
    plot_families <- intersect(mucin_order, colnames(cluster_matrix))
    # Display order within the GalNAc group: GH27, GH36, then GH109.
    galnac_pref <- c("GH27", "GH36", "GH109")
    plot_families[plot_families %in% galnac_pref] <-
      galnac_pref[galnac_pref %in% plot_families]
    plot_mat <- t(cluster_matrix[, plot_families, drop = FALSE])
    # Columns must be in the same participant order as the hclust input so the
    # dendrogram leaves line up; do NOT pre-reorder by ward_hc$order.
    plot_mat <- plot_mat[, ward_hc$labels, drop = FALSE]
    stopifnot(identical(colnames(plot_mat), ward_hc$labels))
    target_group <- unname(target_lookup[rownames(plot_mat)])

    pct <- family_results$percent_LF_increase[
      match(rownames(plot_mat), family_results$family)
    ]
    names(pct) <- rownames(plot_mat)

    lim <- max(abs(plot_mat), na.rm = TRUE)
    lim <- max(1, min(lim, 6))
    col_fun <- circlize::colorRamp2(
      c(-lim, 0, lim), c("#349a47", "white", "#ef3b39")
    )

    # Mean participant LF - HF log2FC per family (row order of plot_mat)
    mean_lfc <- family_results$mean_participant_log2FC[
      match(rownames(plot_mat), family_results$family)
    ]

    # Per-donor % of the plotted families that increased on LF (LFC > 0),
    # among families with a finite LFC for that donor.
    donor_pct <- apply(plot_mat, 2, function(z) {
      z <- z[is.finite(z)]
      if (length(z) == 0L) NA_real_ else 100 * mean(z > 0)
    })
    write.csv(
      tibble(NID = names(donor_pct),
             n_families = colSums(is.finite(plot_mat)),
             percent_families_increased_on_LF = unname(donor_pct)),
      file.path(output_dir, "participant_percent_families_increased_on_LF.csv"),
      row.names = FALSE
    )

    bar_fill <- "#bdbdbd"
    lab_gp <- grid::gpar(fontsize = 7)

    # Row annotation: % participants increased on LF. Axis is reversed so 0 is
    # at the right (next to the heatmap) and 100 at the left; the value is
    # printed on the bar, right-justified.
    anno_pct_rows <- function(vals, width = grid::unit(3, "cm"), gp = lab_gp) {
      ComplexHeatmap::AnnotationFunction(
        fun = function(index, k, n) {
          v <- vals[index]
          nr <- length(index)
          y <- grid::unit((nr:1 - 0.5) / nr, "npc")
          ok <- is.finite(v)
          grid::grid.rect(
            x = grid::unit(1 - v[ok] / 100, "npc"), y = y[ok],
            width = grid::unit(v[ok] / 100, "npc"),
            height = grid::unit(0.8 / nr, "npc"),
            just = "left", gp = grid::gpar(fill = bar_fill, col = NA)
          )
          grid::grid.text(
            sprintf("%.0f%%", v[ok]), y = y[ok],
            x = grid::unit(1, "npc") - grid::unit(1, "mm"),
            just = "right", gp = gp
          )
          if (k == n) {
            grid::pushViewport(grid::viewport(xscale = c(100, 0)))
            grid::grid.xaxis(at = c(0, 50, 100), gp = gp)
            grid::popViewport()
          }
        },
        fun_name = "anno_pct_rows", which = "row",
        var_import = list(vals = vals, gp = gp), n = length(vals),
        subset_rule = list(vals = ComplexHeatmap::subset_vector),
        width = width
      )
    }

    # Column annotation: per-donor % of families increased on LF. Axis runs
    # 0 (top) to 100 (bottom); bars hang from the top and the value is printed
    # on the bar, rotated 90 degrees (reads upward).
    anno_pct_cols <- function(vals, height = grid::unit(3, "cm"), gp = lab_gp) {
      ComplexHeatmap::AnnotationFunction(
        fun = function(index, k, n) {
          v <- vals[index]
          nc <- length(index)
          x <- grid::unit((seq_len(nc) - 0.5) / nc, "npc")
          ok <- is.finite(v)
          grid::grid.rect(
            x = x[ok], y = grid::unit(1, "npc"),
            width = grid::unit(0.8 / nc, "npc"),
            height = grid::unit(v[ok] / 100, "npc"),
            just = "top", gp = grid::gpar(fill = bar_fill, col = NA)
          )
          grid::grid.text(
            sprintf("%.0f%%", v[ok]), x = x[ok],
            y = grid::unit(1, "npc") - grid::unit(1, "mm"),
            rot = 90, just = "right", gp = gp
          )
          grid::pushViewport(grid::viewport(yscale = c(100, 0)))
          grid::grid.yaxis(at = c(0, 50, 100), gp = gp)
          grid::popViewport()
        },
        fun_name = "anno_pct_cols", which = "column",
        var_import = list(vals = vals, gp = gp), n = length(vals),
        subset_rule = list(vals = ComplexHeatmap::subset_vector),
        height = height
      )
    }

    top_anno <- ComplexHeatmap::HeatmapAnnotation(
      Cluster = factor(ward_cluster[colnames(plot_mat)], levels = 1:n_clusters),
      `Cluster\nstability` = ComplexHeatmap::anno_simple(
        unname(stability_vec[colnames(plot_mat)]),
        col = circlize::colorRamp2(c(0.4, 1), c("white", "#252525")),
        height = grid::unit(3, "mm")
      ),
      annotation_name_gp = grid::gpar(fontsize = 8)
    )
    left_anno <- ComplexHeatmap::rowAnnotation(
      `% participants\nincreased on LF` = anno_pct_rows(unname(pct)),
      annotation_name_gp = grid::gpar(fontsize = 8)
    )
    # Right side: mean LFC bars (red = higher on LF, green = higher on HF),
    # then the family IDs. Row names are drawn as a text annotation so that
    # they sit to the right of the bars instead of between heatmap and bars.
    # "Targets dietary fiber?" column: green tick = also targets DF, red cross =
    # mucin/host-specific, grey ? = unknown; label text from df_lookup.
    df_idx <- match(rownames(plot_mat), df_lookup$family)
    df_flag <- df_lookup$targets_df[df_idx]
    df_text <- df_lookup$df_label[df_idx]
    anno_df_rows <- function(flag, label, width = grid::unit(5.8, "cm"),
                             fs = 8, sq = 4, lbl_x = 7) {
      ComplexHeatmap::AnnotationFunction(
        fun = function(index, k, n) {
          f <- flag[index]; lb <- label[index]
          nr <- length(index)
          yc <- (nr:1 - 0.5) / nr
          for (i in seq_len(nr)) {
            fill <- if (is.na(f[i])) "#969696" else if (f[i]) "#2ca25f" else "#e31a1c"
            grid::pushViewport(grid::viewport(
              x = grid::unit(0.8, "mm"), y = grid::unit(yc[i], "npc"),
              width = grid::unit(sq, "mm"), height = grid::unit(sq, "mm"),
              just = c("left", "center")
            ))
            grid::grid.rect(gp = grid::gpar(fill = fill, col = NA))
            if (is.na(f[i])) {
              grid::grid.text("?", gp = grid::gpar(col = "white", fontsize = fs,
                                                   fontface = "bold"))
            } else if (f[i]) {
              grid::grid.lines(x = c(0.2, 0.42, 0.82), y = c(0.5, 0.25, 0.78),
                               gp = grid::gpar(col = "white", lwd = 1.6))
            } else {
              grid::grid.lines(x = c(0.25, 0.75), y = c(0.25, 0.75),
                               gp = grid::gpar(col = "white", lwd = 1.6))
              grid::grid.lines(x = c(0.25, 0.75), y = c(0.75, 0.25),
                               gp = grid::gpar(col = "white", lwd = 1.6))
            }
            grid::popViewport()
          }
          grid::grid.text(lb, x = grid::unit(lbl_x, "mm"),
                          y = grid::unit(yc, "npc"), just = "left",
                          gp = grid::gpar(fontsize = fs))
        },
        fun_name = "anno_df_rows", which = "row",
        var_import = list(flag = flag, label = label, fs = fs, sq = sq,
                          lbl_x = lbl_x), n = length(flag),
        subset_rule = list(flag = ComplexHeatmap::subset_vector,
                           label = ComplexHeatmap::subset_vector),
        width = width
      )
    }

    lfc_lim <- 1.1 * max(abs(mean_lfc), na.rm = TRUE)
    right_anno <- ComplexHeatmap::rowAnnotation(
      `Mean LFC\n(LF - HF)` = ComplexHeatmap::anno_barplot(
        unname(mean_lfc), baseline = 0, ylim = c(-lfc_lim, lfc_lim),
        gp = grid::gpar(fill = ifelse(mean_lfc >= 0, "#ef3b39", "#349a47"),
                        col = NA),
        width = grid::unit(3, "cm"),
        axis_param = list(gp = lab_gp)
      ),
      Family = ComplexHeatmap::anno_text(
        rownames(plot_mat), gp = grid::gpar(fontsize = 9)
      ),
      `Targets dietary\nfiber (DF)?` = anno_df_rows(df_flag, df_text),
      annotation_name_gp = grid::gpar(fontsize = 8)
    )
    bottom_anno <- ComplexHeatmap::HeatmapAnnotation(
      `% families\nincreased on LF` = anno_pct_cols(unname(donor_pct)),
      annotation_name_gp = grid::gpar(fontsize = 8)
    )

    # MAIN heatmap: Ward.D2 column dendrogram, split into clusters, with
    # cluster and response pattern as top annotations (the only heatmap drawn).
    sign_fill <- function(v) ifelse(is.na(v) | v >= 0, "#ef3b39", "#349a47")
    cl_cols <- setNames(c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                          "#66a61e", "#e6ab02", "#a6761d", "#666666")[seq_len(n_clusters)],
                        as.character(seq_len(n_clusters)))
    split_levels <- c("Sulfate", "Sialic acid", "Fucose", "Galactose", "GlcNAc",
                      "GalNAc", "Core O-glycan", "Internal O-glycan",
                      "Blood group epitope")
    split_labels <- c("Sulfate", "Sialic\nacid", "Fucose", "Galactose", "GlcNAc",
                      "GalNAc", "Core\nO-glycan", "Internal\nO-glycan",
                      "Blood group\nepitope")

    # clustered = TRUE : columns follow the Ward.D2 dendrogram, split into the
    #                    n_clusters clusters (MAIN figure).
    # clustered = FALSE: columns ordered by mucin-specific score (alternative).
    # Both show cluster membership, pattern and score as top annotations.
    draw_compact <- function(file, clustered) {
    ord_ids <- if (clustered) {
      ward_hc$labels[ward_hc$labels %in% colnames(plot_mat)]
    } else {
      o <- participant_scores$NID[participant_scores$NID %in% colnames(plot_mat)]
      c(o, setdiff(colnames(plot_mat), o))
    }
    ps <- participant_scores[match(ord_ids, participant_scores$NID), ]
    # Compact layout for an 18 (w) x 12 (h) cm plotting area.
    gp_s <- grid::gpar(fontsize = 5)
    top_anno2 <- ComplexHeatmap::HeatmapAnnotation(
      Cluster = factor(as.character(ward_cluster[ord_ids]),
                       levels = names(cl_cols)),
      Pattern = ps$response_pattern,
      col = list(Cluster = cl_cols, Pattern = pat_cols),
      simple_anno_size = grid::unit(2.5, "mm"),
      annotation_name_gp = gp_s,
      annotation_legend_param = list(
        Cluster = list(
          title = "Ward.D2 cluster", nrow = 1,
          title_gp = grid::gpar(fontsize = 5.5, fontface = "bold"),
          labels_gp = grid::gpar(fontsize = 5),
          grid_width = grid::unit(2.5, "mm"), grid_height = grid::unit(2.5, "mm")
        ),
        Pattern = list(
        title = "Response pattern", nrow = 1,
        title_gp = grid::gpar(fontsize = 5.5, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 5),
        grid_width = grid::unit(2.5, "mm"), grid_height = grid::unit(2.5, "mm")
      ))
    )
    bottom_anno2 <- ComplexHeatmap::HeatmapAnnotation(
      `% families\nincr. on LF` = anno_pct_cols(
        unname(donor_pct[ord_ids]), height = grid::unit(0.9, "cm"), gp = gp_s),
      annotation_name_gp = gp_s
    )
    left_anno2 <- ComplexHeatmap::rowAnnotation(
      `% incr.\non LF` = anno_pct_rows(
        unname(pct), width = grid::unit(1.5, "cm"), gp = gp_s),
      annotation_name_gp = gp_s, annotation_name_side = "top",
      annotation_name_rot = 0
    )
    right_anno2 <- ComplexHeatmap::rowAnnotation(
      `Mean LFC` = ComplexHeatmap::anno_barplot(
        unname(mean_lfc), baseline = 0, ylim = c(-lfc_lim, lfc_lim),
        gp = grid::gpar(fill = ifelse(mean_lfc >= 0, "#ef3b39", "#349a47"), col = NA),
        width = grid::unit(1.4, "cm"),
        axis_param = list(gp = gp_s, labels_rot = 0)),
      ID =ComplexHeatmap::anno_text(rownames(plot_mat), gp = grid::gpar(fontsize = 5.5)),
      `Targets DF?` = anno_df_rows(df_flag, df_text, width = grid::unit(3.7, "cm"),
                                   fs = 4.6, sq = 2.2, lbl_x = 3.4),
      annotation_name_gp = gp_s, annotation_name_side = "top",
      annotation_name_rot = 0
    )
    # Slice titles follow the dendrogram order; ids match ward_cluster / the
    # Cluster annotation colours.
    clu_titles <- paste("Cluster", unique(ward_cluster[ord_ids]))
    pdf(file.path(output_dir, file), width = 18 / 2.54, height = 12 / 2.54)
    ComplexHeatmap::ht_opt(
      legend_title_gp = grid::gpar(fontsize = 5.5, fontface = "bold"),
      legend_labels_gp = grid::gpar(fontsize = 5),
      legend_grid_width = grid::unit(2.5, "mm"),
      legend_grid_height = grid::unit(2.5, "mm")
    )
    ht2 <- ComplexHeatmap::Heatmap(
      plot_mat[, ord_ids, drop = FALSE],
      name = "LF - HF log2FC",
      col = col_fun,
      na_col = "grey85",
      cluster_rows = FALSE,
      cluster_columns = if (clustered) ward_hc else FALSE,
      column_split = if (clustered) n_clusters else NULL,
      column_title = if (clustered) clu_titles else NULL,
      column_title_gp = grid::gpar(fontsize = 5.5, fontface = "bold"),
      column_gap = grid::unit(0.8, "mm"),
      show_column_dend = clustered,
      column_dend_height = grid::unit(0.7, "cm"),
      top_annotation = top_anno2,
      left_annotation = left_anno2,
      right_annotation = right_anno2,
      show_row_names = FALSE,
      bottom_annotation = bottom_anno2,
      row_split = droplevels(factor(target_group, levels = split_levels,
                                    labels = split_labels)),
      row_title_rot = 0,
      row_title_gp = grid::gpar(fontsize = 5),
      row_gap = grid::unit(0.5, "mm"),
      column_names_rot = 90,
      column_names_side = "top",
      column_names_gp = grid::gpar(fontsize = 5),
      heatmap_legend_param = list(direction = "horizontal",
                                  legend_width = grid::unit(2.2, "cm"))
    )
    ComplexHeatmap::draw(ht2, heatmap_legend_side = "bottom",
                         annotation_legend_side = "bottom", merge_legend = TRUE)
    ComplexHeatmap::ht_opt(RESET = TRUE)
    dev.off()
    }  # end draw_compact

    draw_compact("mucin_LF_vs_HF_log2FC_heatmap_MAIN_WardD2_clusters.pdf", TRUE)
  }
}

writeLines(
  c(
    paste0("Input: ", input_file),
    paste0("Assay sheet: ", assay_sheet),
    paste0("Tools pooled: ", paste(tools_to_run, collapse = " + "),
           " (units: ", tool_units, "); HUMAnN used only in the sensitivity analysis"),
    "Panel: predefined Cayman CAZyme and SulfAtlas mucin-targeting families (GH163 excluded); all clustered/plotted.",
    paste0("Pseudocount: ", format(pseudocount, scientific = TRUE)),
    "log2FC direction: LF - HF (positive = higher on LF)",
    "Primary model (REML): log2_abundance ~ Diet + Period + Sequence + (1 | NID)",
    "Within-visit days are averaged before modelling and participant contrasts.",
    "Percent LF increase denominator: all participants with paired LF and HF values.",
    "Multiple testing: BH correction across the prespecified mucin-family panel.",
    paste0("Ward clustering: Euclidean distance + ward.D2; k = ", n_clusters,
           " (selected: gap statistic 1-SE rule = ", gap_k,
           "; max silhouette = ", k_by_sil, "; min consensus PAC = ", k_by_pac,
           if (is.finite(n_clusters_override)) "; overridden by setting" else "",
           "; see cluster_number_selection.csv)"),
    "Missing values are median-imputed by family for clustering only.",
    "Main figure: heatmap with Ward.D2 column dendrogram and cluster split (..._MAIN_WardD2_clusters.pdf), annotated with response pattern. Clusters are descriptive (weak structure by silhouette/gap/PAC; see stability outputs).",
    "Participant scores: mucin-specific = families with no DF target in Cayman S1 (df_lookup); DF-shared = families that also target DF; global shift = median LFC of all detectable Cayman/SulfAtlas families.",
    paste0("Mucin/DF z-scores: observed mean LFC vs ", n_null,
           " abundance-matched random family sets (10 abundance bins, panel excluded from pool); pattern label uses |z| >= 2 (descriptive)."),
    "Heterogeneity: day-level REML, (1 + Diet | NID) vs (1 | NID), boundary-corrected LRT (0.5 chi2(1) + 0.5 chi2(2)); see response_heterogeneity_tests.csv.",
    paste0("Cluster stability: ", stability_reps, " subsamples (",
           p_item * 100, "% participants, ", p_feature * 100,
           "% families), consensus matrix; see cluster_stability_*.csv. Seed 123.")
  ),
  file.path(output_dir, "analysis_notes.txt")
)

message("Finished ", tool_name, ". Outputs written to: ", output_dir)
}  # end for (tool_name in tools_to_run)

output_dir <- base_output_dir
message("Analysis complete. Per-tool outputs under: ", output_dir)
