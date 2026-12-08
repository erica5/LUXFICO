# LUXFICO microbiome reanalysis: Diet, Period, and Sequence
#
# Manuscript outputs supported:
#   - Primary HF-versus-LF Bray-Curtis PERMANOVA (Supplementary Fig. 3c)
#   - Reference-adjusted Period 1 Bray-Curtis sensitivity analysis
#   - Alpha-diversity crossover and Period 1-only analyses
#   - Clean MaAsLin3 model registry for Fig. 3a/Table S10
#   - Participant-period Shannon and Bray-Curtis PCoA figures
#
# Input files:
#   the supplementary tables workbook (path set in config.R)
#     Table S9: taxon abundance matrix
#     Table S7: ARM and ancillary sample metadata
#     Table S3: transposed participant characteristics, including sex
#
# Primary beta-diversity analysis unit:
#   One mean relative-abundance profile per participant and intervention period.
#   Days 5-7 are averaged with equal weight within participant-period.

suppressPackageStartupMessages({
  library(phyloseq)
  library(ape)
  library(readxl)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(vegan)
  library(permute)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(ggplot2)
})

# Use Satterthwaite degrees of freedom for emmeans contrasts of lmerTest models
# (the emmeans default is Kenward-Roger), matching the lmerTest coefficient tests.
emmeans::emm_options(lmer.df = "satterthwaite")

# Several microbiome packages expose functions with the same names as dplyr.
# Pin the data-manipulation verbs used below so results do not depend on the
# order in which packages were attached in the current R session.
filter <- dplyr::filter
select <- dplyr::select
mutate <- dplyr::mutate
summarise <- dplyr::summarise
arrange <- dplyr::arrange
distinct <- dplyr::distinct
count <- dplyr::count
rename <- dplyr::rename
slice <- dplyr::slice
left_join <- dplyr::left_join
inner_join <- dplyr::inner_join

set.seed(20261112)

# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")
output_dir <- file.path(output_root, "metagenomic_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Import metagenomic abundances from Table S9 and metadata from Table S7
# -----------------------------------------------------------------------------

if (!file.exists(workbook_file)) stop("Workbook not found: ", workbook_file)

# Headers begin in row 4; taxa are rows and NID_VISIT_DAY samples are columns.
#
# Do not read the whole Excel "used range" here. Excel sometimes records
# formatting far below or to the right of the real table, and read_excel() can
# then try to allocate an enormous empty object (std::bad_alloc). Probe one
# header row and the taxon column within generous safety limits, then read only
# the exact rectangular data range.
find_contiguous_end <- function(values, first_excel_index, object_name) {
  populated <- !is.na(values) & nzchar(trimws(as.character(values)))
  if (!populated[1]) stop(object_name, " does not begin where expected.")

  first_blank <- which(!populated)[1]
  if (is.na(first_blank)) {
    stop(
      object_name,
      " reached the probe limit without a blank cell; increase the relevant ",
      "S9 probe limit after verifying the worksheet dimensions."
    )
  }

  first_excel_index + first_blank - 2L
}

S9_MAX_COLUMNS <- 1000L
S9_MAX_ROWS <- 100000L

s9_header_probe <- read_excel(
  workbook_file,
  sheet = "Table S9",
  range = readxl::cell_limits(c(4L, 1L), c(4L, S9_MAX_COLUMNS)),
  col_names = FALSE,
  .name_repair = "minimal"
)
s9_last_column <- find_contiguous_end(
  unlist(s9_header_probe[1, ], use.names = FALSE),
  first_excel_index = 1L,
  object_name = "Table S9 header"
)

s9_taxon_probe <- read_excel(
  workbook_file,
  sheet = "Table S9",
  range = readxl::cell_limits(c(5L, 1L), c(S9_MAX_ROWS, 1L)),
  col_names = FALSE,
  .name_repair = "minimal"
)
s9_last_row <- find_contiguous_end(
  s9_taxon_probe[[1]],
  first_excel_index = 5L,
  object_name = "Table S9 taxon column"
)

message(
  "Reading bounded Table S9 range: rows 4-", s9_last_row,
  ", columns 1-", s9_last_column
)
table_s9 <- read_excel(
  workbook_file,
  sheet = "Table S9",
  range = readxl::cell_limits(
    c(4L, 1L), c(s9_last_row, s9_last_column)
  ),
  col_names = TRUE,
  .name_repair = "minimal"
) %>%
  as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

if (ncol(table_s9) < 2) stop("Table S9 lacks a taxon column plus sample columns.")
names(table_s9)[1] <- "Taxon"
table_s9 <- table_s9 %>%
  filter(!is.na(Taxon), trimws(as.character(Taxon)) != "")
nonempty_s9 <- vapply(
  table_s9,
  function(x) any(!is.na(x) & trimws(as.character(x)) != ""),
  logical(1)
)
table_s9 <- table_s9[, nonempty_s9, drop = FALSE]

taxon_ids <- as.character(table_s9$Taxon)
if (anyDuplicated(taxon_ids)) stop("Duplicated taxon identifiers in Table S9.")

abundance_df <- table_s9[, setdiff(names(table_s9), "Taxon"), drop = FALSE]
sample_ids <- names(abundance_df)
if (any(sample_ids == "") || anyDuplicated(sample_ids)) {
  stop("Table S9 contains blank or duplicated sample identifiers.")
}

otu_matrix <- vapply(
  abundance_df,
  function(x) suppressWarnings(as.numeric(as.character(x))),
  numeric(nrow(abundance_df))
)
otu_matrix <- as.matrix(otu_matrix)
rownames(otu_matrix) <- taxon_ids
colnames(otu_matrix) <- sample_ids
if (any(!is.finite(otu_matrix))) {
  stop("Table S9 contains nonnumeric, missing, or infinite abundance values.")
}
if (any(otu_matrix < 0)) stop("Table S9 contains negative abundance values.")

# Donor, visit, and collection day are encoded in NID_VISIT_DAY.
parsed_ids <- tibble(SampleID = sample_ids) %>%
  extract(
    SampleID,
    into = c("NID", "VISITCODE", "DAY"),
    regex = "^([0-9]+)_(REF|HFD|HFW|LFD|LFW)_([0-9]+)$",
    remove = FALSE,
    convert = TRUE
  )
if (anyNA(parsed_ids[c("NID", "VISITCODE", "DAY")])) {
  bad <- parsed_ids$SampleID[
    !complete.cases(parsed_ids[c("NID", "VISITCODE", "DAY")])
  ]
  stop(
    "These Table S9 sample names do not follow NID_VISIT_DAY: ",
    paste(bad, collapse = ", ")
  )
}

# Table S7 supplies ARM and ancillary metadata.
table_s7 <- read_excel(
  workbook_file,
  sheet = "Table S7",
  skip = 3,
  col_names = TRUE,
  .name_repair = "minimal"
) %>%
  as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(table_s7) < 2) stop("Table S7 lacks the expected metadata table.")
names(table_s7)[1] <- "NID_VISIT_DAY"
names(table_s7) <- make.unique(names(table_s7), sep = "__dup")
table_s7 <- table_s7 %>%
  filter(!is.na(NID_VISIT_DAY), trimws(as.character(NID_VISIT_DAY)) != "") %>%
  mutate(NID_VISIT_DAY = as.character(NID_VISIT_DAY))
if (anyDuplicated(table_s7$NID_VISIT_DAY)) {
  stop("Table S7 contains duplicated NID_VISIT_DAY identifiers.")
}

missing_s7 <- setdiff(sample_ids, table_s7$NID_VISIT_DAY)
if (length(missing_s7) > 0) {
  stop(
    "Table S7 metadata missing for Table S9 samples: ",
    paste(missing_s7, collapse = ", ")
  )
}

check_fields <- intersect(c("NID", "PID", "VISITCODE", "DAY"), names(table_s7))
table_s7 <- table_s7 %>%
  rename_with(~ paste0(.x, "_TableS7"), all_of(check_fields))
metadata <- parsed_ids %>%
  left_join(table_s7, by = c("SampleID" = "NID_VISIT_DAY"))

# Table S3 contains participant-level characteristics in transposed form:
# variable names run down column B and participants run across columns. Read a
# deliberately bounded block, transpose it, and join one record per NID. These
# variables are constant across every sample from the same participant.
table_s3_raw <- read_excel(
  workbook_file,
  sheet = "Table S3",
  range = readxl::cell_limits(c(4L, 2L), c(30L, 100L)),
  col_names = FALSE,
  col_types = "text",
  .name_repair = "minimal"
) %>%
  as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

s3_nonempty_column <- vapply(
  table_s3_raw,
  function(x) any(!is.na(x) & nzchar(trimws(as.character(x)))),
  logical(1)
)
table_s3_raw <- table_s3_raw[, s3_nonempty_column, drop = FALSE]

s3_nonempty_row <- apply(
  table_s3_raw,
  1,
  function(x) any(!is.na(x) & nzchar(trimws(as.character(x))))
)
table_s3_raw <- table_s3_raw[s3_nonempty_row, , drop = FALSE]
table_s3_raw <- table_s3_raw[
  !is.na(table_s3_raw[[1]]) &
    nzchar(trimws(as.character(table_s3_raw[[1]]))),
  ,
  drop = FALSE
]

if (nrow(table_s3_raw) < 2 || ncol(table_s3_raw) < 2) {
  stop("Table S3 participant metadata block could not be identified.")
}

s3_variable_labels <- trimws(as.character(table_s3_raw[[1]]))
s3_variable_names <- make.names(
  gsub("[[:space:]]+", " ", s3_variable_labels),
  unique = TRUE
)
nid_row <- which(toupper(s3_variable_labels) == "NID")
if (length(nid_row) != 1) {
  stop("Expected exactly one NID row in column B of Table S3.")
}

s3_nid_values <- unlist(
  table_s3_raw[nid_row, -1, drop = FALSE],
  use.names = FALSE
)
s3_participant_columns <- which(
  !is.na(s3_nid_values) & nzchar(trimws(as.character(s3_nid_values)))
) + 1L
if (length(s3_participant_columns) == 0) {
  stop("No participant columns were found in Table S3.")
}

s3_transposed <- t(as.matrix(
  table_s3_raw[, s3_participant_columns, drop = FALSE]
))
colnames(s3_transposed) <- s3_variable_names
table_s3_participant <- as.data.frame(
  s3_transposed, check.names = FALSE, stringsAsFactors = FALSE
)

if (!"NID" %in% names(table_s3_participant)) {
  stop("NID was not retained while transposing Table S3.")
}
table_s3_participant$NID <- trimws(as.character(table_s3_participant$NID))
table_s3_participant <- table_s3_participant %>%
  filter(!is.na(NID), NID != "")
if (anyDuplicated(table_s3_participant$NID)) {
  stop("Table S3 contains duplicated participant NIDs.")
}

# Use stable analysis names while retaining the original information.
sex_column <- which(toupper(names(table_s3_participant)) == "SEX")
if (length(sex_column) == 1) {
  names(table_s3_participant)[sex_column] <- "SEX"
}
if ("ARM" %in% names(table_s3_participant)) {
  names(table_s3_participant)[names(table_s3_participant) == "ARM"] <-
    "ARM_TableS3"
}

metadata <- metadata %>%
  mutate(NID_join = as.character(NID)) %>%
  left_join(
    table_s3_participant %>% rename(NID_join = NID),
    by = "NID_join"
  ) %>%
  select(-NID_join)

if (!"ARM" %in% names(metadata)) stop("ARM was not found in Table S7.")
metadata$ARM <- toupper(trimws(as.character(metadata$ARM)))
if (anyNA(metadata$ARM) || any(metadata$ARM == "")) {
  stop("ARM is missing for at least one Table S9 sample in Table S7.")
}
unexpected_arms <- setdiff(unique(metadata$ARM), c("H2L", "L2H"))
if (length(unexpected_arms) > 0) {
  stop("Unexpected ARM value(s): ", paste(unexpected_arms, collapse = ", "))
}

if ("ARM_TableS3" %in% names(metadata)) {
  arm_s3 <- toupper(trimws(as.character(metadata$ARM_TableS3)))
  arm_mismatch <- !is.na(arm_s3) & arm_s3 != "" & arm_s3 != metadata$ARM
  if (any(arm_mismatch)) {
    stop("ARM values disagree between Table S3 and Table S7.")
  }
}

if (!"SEX" %in% names(metadata) || all(is.na(metadata$SEX))) {
  warning("Sex could not be imported from Table S3; SEX model will be skipped.")
} else {
  metadata$SEX <- factor(trimws(as.character(metadata$SEX)))
}

for (field in c("NID", "VISITCODE", "DAY")) {
  check_name <- paste0(field, "_TableS7")
  if (check_name %in% names(metadata)) {
    mismatch <- !is.na(metadata[[check_name]]) &
      as.character(metadata[[check_name]]) != as.character(metadata[[field]])
    if (any(mismatch)) stop("Parsed ", field, " disagrees with Table S7.")
  }
}

metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$SampleID
metadata <- metadata[sample_ids, , drop = FALSE]
otu_matrix <- otu_matrix[rowSums(otu_matrix) > 0, , drop = FALSE]

OTU <- otu_table(otu_matrix, taxa_are_rows = TRUE)
SAM <- sample_data(metadata)
ps <- phyloseq(OTU, SAM)

message("Imported ", ntaxa(ps), " taxa across ", nsamples(ps), " samples.")

# -----------------------------------------------------------------------------
# 2. Design-variable construction and validation
# -----------------------------------------------------------------------------

add_crossover_variables <- function(metadata) {
  required <- c("NID", "ARM", "VISITCODE")
  missing <- setdiff(required, names(metadata))
  if (length(missing) > 0) {
    stop("Missing metadata columns: ", paste(missing, collapse = ", "))
  }

  out <- metadata %>%
    mutate(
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
    )

  out
}

validate_crossover <- function(metadata) {
  intervention <- metadata %>% filter(VISITCODE %in% c("HFD", "LFD"))

  if (anyNA(intervention[c("NID", "Diet", "Period", "Sequence")])) {
    stop("Missing crossover variables detected among intervention samples.")
  }

  mapping <- intervention %>%
    distinct(NID, Sequence, Period, Diet) %>%
    dplyr::count(Sequence, Period, Diet, name = "n_participants")

  write.csv(
    mapping,
    file.path(output_dir, "design_mapping_check.csv"),
    row.names = FALSE
  )

  participant_check <- intervention %>%
    distinct(NID, Period, Diet) %>%
    dplyr::count(NID, name = "n_intervention_periods")

  if (any(participant_check$n_intervention_periods > 2)) {
    stop("At least one participant maps to more than two intervention periods.")
  }

  invisible(mapping)
}

# Convert phyloseq sample_data to a tibble without relying on
# rownames_to_column(). Some source metadata contain duplicated column names or
# already contain a column named SampleID, both of which cause tibble's
# add_column() to fail. Required analysis columns retain their first occurrence;
# later duplicates receive an explicit __dup suffix and are reported.
sample_metadata_tbl <- function(ps_object) {
  meta <- data.frame(
    sample_data(ps_object),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  sample_ids <- rownames(meta)

  original_names <- names(meta)
  repaired_names <- make.unique(original_names, sep = "__dup")

  # Reserve SampleID for the phyloseq row names.
  repaired_names[repaired_names == "SampleID"] <- "SampleID_metadata"
  repaired_names <- make.unique(repaired_names, sep = "__dup")
  names(meta) <- repaired_names

  repair_log <- tibble(
    column_position = seq_along(original_names),
    original_name = original_names,
    repaired_name = repaired_names
  ) %>%
    filter(original_name != repaired_name)

  if (nrow(repair_log) > 0) {
    write.csv(
      repair_log,
      file.path(output_dir, "metadata_column_name_repairs.csv"),
      row.names = FALSE
    )
    message(
      "Metadata column names were repaired; see metadata_column_name_repairs.csv"
    )
  }

  meta <- as_tibble(meta, .name_repair = "minimal")
  bind_cols(tibble(SampleID = sample_ids), meta)
}

# -----------------------------------------------------------------------------
# 3. Extract intervention samples and construct participant-period mean profiles
# -----------------------------------------------------------------------------

prepare_intervention_phyloseq <- function(ps_object) {
  meta <- sample_metadata_tbl(ps_object) %>%
    add_crossover_variables() %>%
    filter(!is.na(Diet))

  validate_crossover(meta)

  ps_int <- prune_samples(meta$SampleID, ps_object)
  ps_int <- prune_taxa(taxa_sums(ps_int) > 0, ps_int)

  # Convert every sample to relative abundance before averaging days.
  transform_sample_counts(ps_int, function(x) {
    total <- sum(x, na.rm = TRUE)
    if (total == 0) x else x / total
  })
}

make_period_mean_profiles <- function(ps_intervention) {
  otu <- as(otu_table(ps_intervention), "matrix")
  if (taxa_are_rows(ps_intervention)) otu <- t(otu)

  meta <- sample_metadata_tbl(ps_intervention) %>%
    add_crossover_variables() %>%
    filter(!is.na(Diet))

  otu <- otu[meta$SampleID, , drop = FALSE]

  group_key <- interaction(
    meta$NID,
    meta$Period,
    meta$Diet,
    drop = TRUE,
    sep = "__"
  )

  split_rows <- split(seq_len(nrow(otu)), group_key)
  period_abundance <- t(vapply(
    split_rows,
    function(i) colMeans(otu[i, , drop = FALSE], na.rm = TRUE),
    numeric(ncol(otu))
  ))
  colnames(period_abundance) <- colnames(otu)

  period_meta <- imap_dfr(split_rows, function(i, key) {
    block <- meta[i, , drop = FALSE]
    tibble(
      ProfileID = key,
      NID = factor(as.character(block$NID[1])),
      Diet = factor(as.character(block$Diet[1]), levels = c("LF", "HF")),
      Period = factor(as.character(block$Period[1]), levels = c("1", "2")),
      Sequence = factor(as.character(block$Sequence[1]), levels = c("L2H", "H2L")),
      n_day_samples = nrow(block)
    )
  })

  period_meta <- period_meta[match(rownames(period_abundance), period_meta$ProfileID), ]
  stopifnot(identical(rownames(period_abundance), period_meta$ProfileID))

  # Numerical guard: ensure each mean profile sums to one.
  period_abundance <- period_abundance / rowSums(period_abundance)

  list(abundance = period_abundance, metadata = period_meta)
}

# Construct one mean profile per participant for each of the five manuscript
# study conditions: RE, HF, HW, LF, and LW.
make_all_visit_mean_profiles <- function(ps_object) {
  ps_relative <- transform_sample_counts(ps_object, function(x) {
    total <- sum(x, na.rm = TRUE)
    if (total == 0) x else x / total
  })

  abundance <- as(otu_table(ps_relative), "matrix")
  if (taxa_are_rows(ps_relative)) abundance <- t(abundance)

  meta <- sample_metadata_tbl(ps_relative) %>%
    mutate(
      NID = factor(NID),
      Sequence = factor(ARM, levels = c("L2H", "H2L")),
      StudyPeriod = case_when(
        VISITCODE == "REF" ~ "RE",
        VISITCODE == "HFD" ~ "HF",
        VISITCODE == "HFW" ~ "HW",
        VISITCODE == "LFD" ~ "LF",
        VISITCODE == "LFW" ~ "LW",
        TRUE ~ NA_character_
      ),
      StudyPeriod = factor(StudyPeriod, levels = c("RE", "HF", "HW", "LF", "LW"))
    ) %>%
    filter(!is.na(StudyPeriod))

  abundance <- abundance[meta$SampleID, , drop = FALSE]
  group_key <- interaction(meta$NID, meta$StudyPeriod, drop = TRUE, sep = "__")
  split_rows <- split(seq_len(nrow(abundance)), group_key)

  mean_abundance <- t(vapply(
    split_rows,
    function(i) colMeans(abundance[i, , drop = FALSE], na.rm = TRUE),
    numeric(ncol(abundance))
  ))
  colnames(mean_abundance) <- colnames(abundance)
  mean_abundance <- mean_abundance / rowSums(mean_abundance)

  profile_meta <- imap_dfr(split_rows, function(i, key) {
    block <- meta[i, , drop = FALSE]
    tibble(
      ProfileID = key,
      NID = factor(as.character(block$NID[1])),
      Sequence = factor(as.character(block$Sequence[1]), levels = c("L2H", "H2L")),
      StudyPeriod = factor(
        as.character(block$StudyPeriod[1]),
        levels = c("RE", "HF", "HW", "LF", "LW")
      ),
      n_day_samples = nrow(block)
    )
  })

  profile_meta <- profile_meta[match(rownames(mean_abundance), profile_meta$ProfileID), ]
  stopifnot(identical(rownames(mean_abundance), profile_meta$ProfileID))

  list(abundance = mean_abundance, metadata = profile_meta)
}

# -----------------------------------------------------------------------------
# 4. Primary Bray-Curtis analysis: participant-period mean profiles
# -----------------------------------------------------------------------------

run_primary_permanova <- function(period_profiles, nperm = 9999) {
  abundance <- period_profiles$abundance
  metadata <- period_profiles$metadata
  distance <- vegdist(abundance, method = "bray")

  permutation_design <- how(nperm = nperm)
  setBlocks(permutation_design) <- metadata$NID

  # Marginal tests estimate each term after accounting for the others.
  # Only the Diet row is the primary inferential result. Sequence does not vary
  # within participant and its permutation p-value must not be interpreted.
  permanova <- adonis2(
    distance ~ Diet + Period + Sequence,
    data = metadata,
    permutations = permutation_design,
    by = "margin"
  )

  permanova_table <- as.data.frame(permanova) %>%
    rownames_to_column("term") %>%
    mutate(
      analysis = "primary_crossover_period_mean",
      n_profiles = nrow(metadata),
      n_participants = n_distinct(metadata$NID),
      permutations = nperm,
      interpretation = case_when(
        term == "Diet" ~ "Primary LF versus HF effect",
        term == "Period" ~ "Period effect",
        term == "Sequence" ~ "Do not interpret permutation p-value; between-participant term",
        TRUE ~ NA_character_
      )
    )

  diet_dispersion <- betadisper(distance, group = metadata$Diet)
  dispersion_test <- permutest(
    diet_dispersion,
    permutations = permutation_design
  )

  dispersion_table <- tibble(
    analysis = "primary_crossover_period_mean",
    factor = "Diet",
    pseudo_F = unname(dispersion_test$tab[1, "F"]),
    p_value = unname(dispersion_test$tab[1, "Pr(>F)"]),
    permutations = nperm
  )

  list(
    distance = distance,
    permanova = permanova_table,
    dispersion = dispersion_table
  )
}

# -----------------------------------------------------------------------------
# 5. Period 1 Bray-Curtis sensitivity analysis relative to reference
# -----------------------------------------------------------------------------

run_period1_permanova <- function(all_visit_profiles, nperm = 9999) {
  # A direct comparison of Period 1 profiles can still reflect baseline
  # differences between the two randomized sequences. Instead, retain each
  # participant's RE profile and their first intervention profile, and test
  # whether the within-participant RE-to-Period-1 shift differs for HF-first
  # versus LF-first participants.
  metadata <- all_visit_profiles$metadata %>%
    mutate(
      FirstDiet = factor(
        if_else(Sequence == "H2L", "HF", "LF"),
        levels = c("LF", "HF")
      ),
      is_period1 =
        (Sequence == "H2L" & StudyPeriod == "HF") |
        (Sequence == "L2H" & StudyPeriod == "LF")
    ) %>%
    filter(StudyPeriod == "RE" | is_period1) %>%
    mutate(
      Time = factor(
        if_else(StudyPeriod == "RE", "RE", "Period1"),
        levels = c("RE", "Period1")
      )
    ) %>%
    group_by(NID) %>%
    filter(n() == 2, n_distinct(Time) == 2) %>%
    ungroup() %>%
    arrange(NID, Time) %>%
    mutate(
      NID = factor(NID),
      Post = as.integer(Time == "Period1"),
      FirstDietHF = as.integer(FirstDiet == "HF"),
      DifferentialShiftHF = Post * FirstDietHF
    )

  if (n_distinct(metadata$NID) < 2) {
    stop("Fewer than two participants have both RE and Period 1 profiles.")
  }

  profile_match <- match(
    metadata$ProfileID,
    rownames(all_visit_profiles$abundance)
  )
  if (anyNA(profile_match)) {
    stop("Could not align reference-adjusted Period 1 profile metadata.")
  }
  abundance <- all_visit_profiles$abundance[
    profile_match, , drop = FALSE
  ]
  rownames(abundance) <- metadata$ProfileID
  distance <- vegdist(abundance, method = "bray")

  permutation_design <- how(nperm = nperm)
  setBlocks(permutation_design) <- metadata$NID

  # NID absorbs participant-specific background composition. Post is the
  # RE-to-Period-1 shift for the LF-first reference group. The key
  # DifferentialShiftHF term asks whether that shift differs in HF-first
  # participants. This is a baseline-adjusted first-period sensitivity test,
  # not a carryover test.
  permanova <- adonis2(
    distance ~ NID + Post + DifferentialShiftHF,
    data = metadata,
    permutations = permutation_design,
    by = "margin"
  )

  permanova_table <- as.data.frame(permanova) %>%
    rownames_to_column("term") %>%
    mutate(
      analysis = "period1_change_from_reference",
      n_profiles = nrow(metadata),
      n_participants = n_distinct(metadata$NID),
      permutations = nperm,
      interpretation = case_when(
        term == "DifferentialShiftHF" ~
          "Difference in RE-to-Period-1 shift: HF-first versus LF-first",
        term == "Post" ~ "RE-to-Period-1 shift in the LF-first reference group",
        term == "NID" ~ "Participant blocking/background profile term",
        TRUE ~ NA_character_
      )
    )

  # Also report each participant's Bray-Curtis distance from RE to Period 1.
  # This describes shift magnitude, whereas the PERMANOVA above also retains
  # information about the multivariate direction of change.
  distance_matrix <- as.matrix(distance)
  shift_distances <- metadata %>%
    select(NID, Sequence, FirstDiet, Time, ProfileID) %>%
    pivot_wider(names_from = Time, values_from = ProfileID) %>%
    rowwise() %>%
    mutate(BrayShift = distance_matrix[RE, Period1]) %>%
    ungroup() %>%
    rename(REF_ProfileID = RE, Period1_ProfileID = Period1)

  # HF-first is the reference so the coefficient is LF-first minus HF-first.
  shift_model <- lm(
    BrayShift ~ FirstDiet,
    data = shift_distances %>%
      mutate(FirstDiet = factor(FirstDiet, levels = c("HF", "LF")))
  )
  shift_coef <- summary(shift_model)$coefficients
  shift_ci <- confint(shift_model)
  shift_magnitude_test <- tibble(
    term = rownames(shift_coef),
    estimate = shift_coef[, "Estimate"],
    std.error = shift_coef[, "Std. Error"],
    df = df.residual(shift_model),
    statistic = shift_coef[, "t value"],
    p.value = shift_coef[, "Pr(>|t|)"],
    conf.low = shift_ci[, 1],
    conf.high = shift_ci[, 2],
    interpretation = c(
      "Mean RE-to-Period-1 Bray shift for HF-first participants",
      "Difference in Bray shift magnitude: LF-first minus HF-first"
    )
  )

  # Retain the unadjusted Period 1 comparison only as a descriptive secondary
  # analysis. It is not the preferred sensitivity test because the randomized
  # groups can differ in their background community profiles.
  period1_metadata <- metadata %>% filter(Time == "Period1")
  period1_abundance <- abundance[period1_metadata$ProfileID, , drop = FALSE]
  period1_distance <- vegdist(period1_abundance, method = "bray")
  direct_period1 <- adonis2(
    period1_distance ~ FirstDiet,
    data = period1_metadata,
    permutations = nperm,
    by = "margin"
  )
  direct_period1_table <- as.data.frame(direct_period1) %>%
    rownames_to_column("term") %>%
    mutate(
      analysis = "period1_direct_descriptive_unadjusted",
      n_profiles = nrow(period1_metadata),
      n_participants = n_distinct(period1_metadata$NID),
      permutations = nperm,
      interpretation = if_else(
        term == "FirstDiet",
        "Descriptive HF-first versus LF-first comparison; not adjusted for RE",
        NA_character_
      )
    )

  list(
    distance = distance,
    metadata = metadata,
    permanova = permanova_table,
    shift_distances = shift_distances,
    shift_magnitude_test = shift_magnitude_test,
    direct_period1_descriptive = direct_period1_table
  )
}

# -----------------------------------------------------------------------------
# 5b. Five-level omnibus and paired post hoc PERMANOVA analyses
# -----------------------------------------------------------------------------

run_all_visit_permanova <- function(all_visit_profiles, nperm = 9999) {
  abundance <- all_visit_profiles$abundance
  metadata <- all_visit_profiles$metadata
  distance <- vegdist(abundance, method = "bray")

  permutation_design <- how(nperm = nperm)
  setBlocks(permutation_design) <- metadata$NID

  omnibus <- adonis2(
    distance ~ StudyPeriod + Sequence,
    data = metadata,
    permutations = permutation_design,
    by = "margin"
  )

  omnibus_table <- as.data.frame(omnibus) %>%
    rownames_to_column("term") %>%
    mutate(
      analysis = "all_visit_omnibus",
      n_profiles = nrow(metadata),
      n_participants = n_distinct(metadata$NID),
      permutations = nperm,
      interpretation = case_when(
        term == "StudyPeriod" ~ "Omnibus RE/HF/HW/LF/LW effect",
        term == "Sequence" ~ "Do not interpret permutation p-value; between-participant term",
        TRUE ~ NA_character_
      )
    )

  list(distance = distance, omnibus = omnibus_table)
}

run_pairwise_visit_permanova <- function(all_visit_profiles, nperm = 9999) {
  abundance_all <- all_visit_profiles$abundance
  metadata_all <- all_visit_profiles$metadata
  visit_levels <- c("RE", "HF", "HW", "LF", "LW")
  comparisons <- combn(visit_levels, 2, simplify = FALSE)

  results <- map_dfr(comparisons, function(pair) {
    pair_meta <- metadata_all %>%
      filter(StudyPeriod %in% pair) %>%
      group_by(NID) %>%
      filter(n_distinct(StudyPeriod) == 2) %>%
      ungroup() %>%
      mutate(StudyPeriod = factor(StudyPeriod, levels = pair)) %>%
      arrange(NID, StudyPeriod)

    pair_abundance <- abundance_all[pair_meta$ProfileID, , drop = FALSE]
    stopifnot(identical(rownames(pair_abundance), pair_meta$ProfileID))

    pair_distance <- vegdist(pair_abundance, method = "bray")
    permutation_design <- how(nperm = nperm)
    setBlocks(permutation_design) <- pair_meta$NID

    fit <- adonis2(
      pair_distance ~ StudyPeriod,
      data = pair_meta,
      permutations = permutation_design,
      by = "margin"
    )
    fit_row <- as.data.frame(fit)["StudyPeriod", , drop = FALSE]

    # Pair-specific dispersion diagnostic using the same participant blocks.
    dispersion <- betadisper(pair_distance, group = pair_meta$StudyPeriod)
    dispersion_test <- permutest(
      dispersion,
      permutations = permutation_design
    )

    tibble(
      contrast = paste(pair[2], "vs", pair[1]),
      group1 = pair[1],
      group2 = pair[2],
      n_participants = n_distinct(pair_meta$NID),
      n_profiles = nrow(pair_meta),
      df = fit_row$Df,
      sum_of_squares = fit_row$SumOfSqs,
      R2 = fit_row$R2,
      pseudo_F = fit_row$F,
      p_value = fit_row$`Pr(>F)`,
      dispersion_F = unname(dispersion_test$tab[1, "F"]),
      dispersion_p = unname(dispersion_test$tab[1, "Pr(>F)"]),
      permutations = nperm
    )
  })

  results %>%
    mutate(
      p_value_BH = p.adjust(p_value, method = "BH"),
      dispersion_p_BH = p.adjust(dispersion_p, method = "BH"),
      analysis = "paired_pairwise_all_visit",
      multiplicity_adjustment = "BH across all 10 StudyPeriod comparisons"
    )
}

# -----------------------------------------------------------------------------
# 6. Alpha diversity using the same participant-period analysis unit
# -----------------------------------------------------------------------------

run_alpha_models <- function(ps_intervention) {
  # MetaPhlAn values are relative abundances rather than integer read counts.
  # Calculate Shannon directly from proportions. Do not use estimate_richness(),
  # which invokes count-based richness calculations and rejects nonintegers.
  abundance <- as(otu_table(ps_intervention), "matrix")
  if (taxa_are_rows(ps_intervention)) abundance <- t(abundance)

  sample_totals <- rowSums(abundance)
  if (any(!is.finite(sample_totals) | sample_totals <= 0)) {
    stop("At least one intervention sample has zero or invalid total abundance.")
  }
  abundance <- abundance / sample_totals
  shannon <- apply(abundance, 1, function(p) {
    p <- p[is.finite(p) & p > 0]
    -sum(p * log(p))
  })

  alpha_sample <- tibble(
    SampleID = rownames(abundance),
    Shannon = unname(shannon)
  )

  meta <- sample_metadata_tbl(ps_intervention) %>%
    add_crossover_variables() %>%
    filter(!is.na(Diet))

  alpha_period <- alpha_sample %>%
    inner_join(meta %>% select(SampleID, NID, Diet, Period, Sequence), by = "SampleID") %>%
    group_by(NID, Diet, Period, Sequence) %>%
    summarise(
      Shannon = mean(Shannon, na.rm = TRUE),
      n_day_samples = n(),
      .groups = "drop"
    )

  fit_one <- function(outcome) {
    form_primary <- as.formula(paste0(outcome, " ~ Diet + Period + Sequence + (1 | NID)"))
    primary_model <- lmer(form_primary, data = alpha_period, REML = TRUE)

    # Each design factor has two levels, so each marginal contrast is a single
    # planned comparison. With the factor levels defined above, pairwise gives
    # LF-HF for Diet (LF in the numerator) and revpairwise gives Period 2-1 and
    # H2L-L2H.
    marginal_contrasts <- map_dfr(
      c("Diet", "Period", "Sequence"),
      function(factor_name) {
        emm <- emmeans(primary_model, specs = factor_name)
        contrast_method <- if (factor_name == "Diet") "pairwise" else "revpairwise"
        contrast(emm, method = contrast_method, adjust = "none") %>%
          summary(infer = c(TRUE, TRUE)) %>%
          as.data.frame() %>%
          mutate(
            outcome = outcome,
            analysis = "primary_crossover",
            contrast_family = factor_name,
            multiplicity_adjustment = "None: one planned contrast for this two-level factor"
          )
      }
    )

    primary_means <- map_dfr(
      c("Diet", "Period", "Sequence"),
      function(factor_name) {
        emmeans(primary_model, specs = factor_name) %>%
          summary(infer = c(TRUE, TRUE)) %>%
          as.data.frame() %>%
          mutate(outcome = outcome, marginal_factor = factor_name)
      }
    )

    # Exploratory Diet x Sequence model and simple LF-HF effect within each
    # sequence. In a two-treatment, two-period crossover, Diet x Sequence is
    # not separately estimable from Period when all are included together.
    # Period is therefore omitted from this explicitly exploratory model; this
    # is a sequence-dependence assessment, not a formal carryover test.
    form_interaction <- as.formula(
      paste0(outcome, " ~ Diet * Sequence + (1 | NID)")
    )
    interaction_model <- lmer(form_interaction, data = alpha_period, REML = TRUE)
    simple_diet <- contrast(
      emmeans(interaction_model, ~ Diet | Sequence),
      method = "pairwise",
      adjust = "none"
    ) %>%
      summary(infer = c(TRUE, TRUE)) %>%
      as.data.frame() %>%
      mutate(
        outcome = outcome,
        analysis = "diet_within_sequence_exploratory",
        contrast_family = "Diet_within_Sequence",
        p_value_BH = p.adjust(p.value, method = "BH"),
        multiplicity_adjustment = "BH across the two sequence-specific Diet contrasts"
      )

    period1_data <- alpha_period %>% filter(Period == "1") %>% droplevels()
    period1_model <- lm(as.formula(paste0(outcome, " ~ Diet")), data = period1_data)
    period1_contrast <- contrast(emmeans(period1_model, ~ Diet), "pairwise") %>%
      summary(infer = c(TRUE, TRUE)) %>%
      as.data.frame() %>%
      mutate(
        outcome = outcome,
        analysis = "period1_only",
        contrast_family = "Diet",
        multiplicity_adjustment = "None: one prespecified Period 1 contrast"
      )

    list(
      primary_model = primary_model,
      interaction_model = interaction_model,
      period1_model = period1_model,
      primary_means = primary_means,
      contrasts = bind_rows(marginal_contrasts, simple_diet, period1_contrast)
    )
  }

  results <- list(Shannon = fit_one("Shannon"))

  list(
    data = alpha_period,
    models = results,
    marginal_means = map_dfr(results, "primary_means"),
    interaction_tests = imap_dfr(results, function(result, outcome_name) {
      anova(result$interaction_model, type = 3) %>%
        as.data.frame() %>%
        rownames_to_column("term") %>%
        mutate(outcome = outcome_name)
    }),
    contrasts = map_dfr(results, "contrasts")
  )
}

# -----------------------------------------------------------------------------
# 6b. Secondary all-visit alpha-diversity model and five-level post hoc tests
# -----------------------------------------------------------------------------

run_alpha_all_visits <- function(ps_object) {
  abundance <- as(otu_table(ps_object), "matrix")
  if (taxa_are_rows(ps_object)) abundance <- t(abundance)

  sample_totals <- rowSums(abundance)
  if (any(!is.finite(sample_totals) | sample_totals <= 0)) {
    stop("At least one sample has zero or invalid total abundance.")
  }
  abundance <- abundance / sample_totals

  shannon <- apply(abundance, 1, function(p) {
    p <- p[is.finite(p) & p > 0]
    -sum(p * log(p))
  })

  alpha_sample <- tibble(
    SampleID = rownames(abundance),
    Shannon = unname(shannon)
  )

  meta <- sample_metadata_tbl(ps_object) %>%
    mutate(
      NID = factor(NID),
      Sequence = factor(ARM, levels = c("L2H", "H2L")),
      StudyPeriod = case_when(
        VISITCODE == "REF" ~ "RE",
        VISITCODE == "HFD" ~ "HF",
        VISITCODE == "HFW" ~ "HW",
        VISITCODE == "LFD" ~ "LF",
        VISITCODE == "LFW" ~ "LW",
        TRUE ~ NA_character_
      ),
      StudyPeriod = factor(StudyPeriod, levels = c("RE", "HF", "HW", "LF", "LW"))
    ) %>%
    filter(!is.na(StudyPeriod))

  alpha_day <- alpha_sample %>%
    inner_join(
      meta %>% select(
        SampleID, NID, Sequence, StudyPeriod, VISITCODE, DAY
      ),
      by = "SampleID"
    )

  # Average days 5-7 with equal weight within participant and study period.
  # These participant-period means, not the individual day-level points, are
  # the observations used in the mixed model and post hoc contrasts.
  alpha_period <- alpha_day %>%
    group_by(NID, Sequence, StudyPeriod) %>%
    summarise(
      Shannon = mean(Shannon, na.rm = TRUE),
      n_day_samples = n(),
      .groups = "drop"
    )

  model <- lmer(
    Shannon ~ StudyPeriod + Sequence + (1 | NID),
    data = alpha_period,
    REML = TRUE
  )

  emm <- emmeans(model, ~ StudyPeriod)
  marginal_means <- summary(emm, infer = c(TRUE, TRUE)) %>%
    as.data.frame()

  # Ten pairwise comparisons among RE, HF, HW, LF, and LW.
  # revpairwise = later condition minus earlier condition in the RE, HF, HW,
  # LF, LW order, so LF is the numerator against HF (LF - HF) and HF is
  # the numerator against RE (HF - RE).
  contrasts <- contrast(emm, method = "revpairwise", adjust = "none") %>%
    summary(infer = c(TRUE, TRUE)) %>%
    as.data.frame() %>%
    mutate(
      p_value_BH = p.adjust(p.value, method = "BH"),
      analysis = "secondary_all_visit",
      contrast_family = "All 10 StudyPeriod pairwise comparisons",
      multiplicity_adjustment = "BH across the 10 pairwise comparisons"
    )

  list(
    sample_data = alpha_day,
    data = alpha_period,
    model = model,
    marginal_means = marginal_means,
    contrasts = contrasts
  )
}

# -----------------------------------------------------------------------------
# 7. Figures: participant-period Shannon diversity and Bray-Curtis PCoA
# -----------------------------------------------------------------------------

visit_colors <- c(
  RE = "#BFBEBE",
  HF = "#218A42",
  HW = "#B1DAAE",
  LF = "#7B1315",
  LW = "#E8BBBA"
)

# Standardized participant and sequence aesthetics used across manuscript plots.
id_colors <- c(
  "1"="#f3d0ce", "2"="#f26d6a", "3"="#f5a76b",
  "4"="#f3d0ce", "5"="#f26d6a", "6"="#f5a76b",
  "7"="#e6e560", "8"="#97996e", "9"="#6aa77a",
  "10"="#e6e560", "11"="#97996e", "12"="#6aa77a",
  "13"="#90d9e4", "14"="#7886bf", "15"="#90d9e4",
  "16"="#7886bf", "17"="#9885be", "18"="#c3b8c7",
  "19"="#dd82b8", "20"="#9885be", "21"="#a3a2a1",
  "22"="#957a6f", "23"="#c3b8c7", "24"="#dd82b8",
  "25"="#a3a2a1", "26"="#957a6f", "27"="#778482",
  "28"="#99d27e", "29"="#778482", "30"="#99d27e"
)
shape_map <- c(H2L = 16, L2H = 15)

theme_luxfico <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey92", colour = "grey40"),
      strip.text = element_text(face = "bold"),
      legend.key = element_blank(),
      plot.title.position = "plot"
    )
}

save_figure <- function(plot, filename, width, height) {
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
  ggsave(
    file.path(output_dir, paste0(filename, ".pdf")),
    plot = plot, width = width, height = height, units = "in",
    device = pdf_device
  )
  ggsave(
    file.path(output_dir, paste0(filename, ".png")),
    plot = plot, width = width, height = height, units = "in",
    dpi = 600, bg = "white"
  )
}

# Fix the absolute size of the plotting area (panel) in cm. Uses the native
# theme(panel.widths/panel.heights) in ggplot2 >= 4.0, otherwise
# ggh4x::force_panelsizes(). Every panel in a facetted plot gets this size.
fix_panel_size <- function(width_cm, height_cm) {
  if (utils::packageVersion("ggplot2") >= "4.0.0") {
    theme(
      panel.widths = grid::unit(width_cm, "cm"),
      panel.heights = grid::unit(height_cm, "cm")
    )
  } else {
    if (!requireNamespace("ggh4x", quietly = TRUE)) {
      stop("Install ggh4x (or update ggplot2 to >= 4.0.0) to fix panel sizes.")
    }
    ggh4x::force_panelsizes(
      rows = grid::unit(height_cm, "cm"),
      cols = grid::unit(width_cm, "cm")
    )
  }
}

# Square, equal-scale PCoA coordinates: both axes span the same data range so a
# square panel preserves the 1:1 aspect of the ordination.
square_pcoa_coord <- function(data, pad = 0.05) {
  span <- max(diff(range(data$PCoA1)), diff(range(data$PCoA2))) * (1 + 2 * pad)
  centre1 <- mean(range(data$PCoA1))
  centre2 <- mean(range(data$PCoA2))
  coord_fixed(
    ratio = 1,
    xlim = centre1 + c(-1, 1) * span / 2,
    ylim = centre2 + c(-1, 1) * span / 2,
    expand = FALSE
  )
}

make_pcoa_data <- function(abundance, metadata, id_column) {
  distance <- vegdist(abundance, method = "bray")
  # Retain the original manuscript convention: an uncorrected Bray-Curtis
  # PCoA. The revised analysis differs only in using participant-period mean
  # profiles, matching the PERMANOVA analysis unit.
  ordination <- ape::pcoa(distance, correction = "none")
  eigenvalues <- ordination$values$Eigenvalues
  positive_eigenvalues <- eigenvalues[eigenvalues > 0]
  explained <- 100 * eigenvalues[1:2] / sum(positive_eigenvalues)

  coordinates <- as.data.frame(ordination$vectors[, 1:2, drop = FALSE])
  names(coordinates) <- c("PCoA1", "PCoA2")
  coordinates[[id_column]] <- rownames(coordinates)
  coordinates <- coordinates %>%
    left_join(metadata, by = id_column)

  list(
    data = coordinates,
    distance = distance,
    negative_inertia_percent =
      100 * abs(sum(eigenvalues[eigenvalues < 0])) / sum(abs(eigenvalues)),
    axis_labels = c(
      PCoA1 = sprintf("PCoA1 (%.1f%%)", explained[1]),
      PCoA2 = sprintf("PCoA2 (%.1f%%)", explained[2])
    )
  )
}

add_visit_order <- function(data) {
  data %>%
    mutate(
      VisitOrder = case_when(
        StudyPeriod == "RE" ~ 0L,
        Sequence == "H2L" & StudyPeriod == "HF" ~ 1L,
        Sequence == "H2L" & StudyPeriod == "HW" ~ 2L,
        Sequence == "H2L" & StudyPeriod == "LF" ~ 3L,
        Sequence == "H2L" & StudyPeriod == "LW" ~ 4L,
        Sequence == "L2H" & StudyPeriod == "LF" ~ 1L,
        Sequence == "L2H" & StudyPeriod == "LW" ~ 2L,
        Sequence == "L2H" & StudyPeriod == "HF" ~ 3L,
        Sequence == "L2H" & StudyPeriod == "HW" ~ 4L,
        TRUE ~ NA_integer_
      )
    )
}

make_metagenomic_figures <- function(
    period_profiles,
    all_visit_profiles,
    alpha_results,
    alpha_all_visits,
    beta_primary,
    beta_all_visits) {

  nid_levels <- sort(unique(as.character(all_visit_profiles$metadata$NID)))
  missing_id_colors <- setdiff(nid_levels, names(id_colors))
  if (length(missing_id_colors) > 0) {
    stop(
      "No standardized participant color defined for NID: ",
      paste(missing_id_colors, collapse = ", ")
    )
  }
  nid_colors <- id_colors[nid_levels]

  # Primary Shannon plot: one mean value for each intervention period and
  # participant. The printed p-value is the adjusted Diet effect from the
  # Diet + Period + Sequence mixed model, not an unadjusted plot-level test.
  alpha_primary <- alpha_results$data %>%
    mutate(NID = factor(NID), Diet = factor(Diet, levels = c("LF", "HF")))
  diet_test <- alpha_results$contrasts %>%
    filter(analysis == "primary_crossover", contrast_family == "Diet") %>%
    slice(1)
  diet_label <- if (nrow(diet_test) == 1) {
    sprintf("Adjusted LF-HF: p = %.3g", diet_test$p.value)
  } else {
    "Adjusted LF-HF contrast unavailable"
  }
  beta_diet <- beta_primary$permanova %>% filter(term == "Diet") %>% slice(1)
  beta_diet_label <- if (nrow(beta_diet) == 1) {
    sprintf(
      "Diet: pseudo-F = %.2f, R² = %.3f, p = %.3g",
      beta_diet$F, beta_diet$R2, beta_diet$`Pr(>F)`
    )
  } else {
    "Diet PERMANOVA result unavailable"
  }
  beta_visit <- beta_all_visits$omnibus %>%
    filter(term == "StudyPeriod") %>%
    slice(1)
  beta_visit_label <- if (nrow(beta_visit) == 1) {
    sprintf(
      "Study condition: pseudo-F = %.2f, R² = %.3f, p = %.3g",
      beta_visit$F, beta_visit$R2, beta_visit$`Pr(>F)`
    )
  } else {
    "Study-condition PERMANOVA result unavailable"
  }

  p_alpha_primary <- ggplot(alpha_primary, aes(Diet, Shannon)) +
    geom_line(aes(group = NID, colour = NID), linewidth = 0.35, alpha = 0.55) +
    geom_boxplot(
      aes(fill = Diet), width = 0.48, outlier.shape = NA,
      alpha = 0.28, colour = "black"
    ) +
    geom_point(
      aes(shape = Sequence, colour = NID),
      position = position_jitter(width = 0.055, height = 0),
      size = 2.3, alpha = 0.85
    ) +
    scale_fill_manual(values = visit_colors[c("LF", "HF")], guide = "none") +
    scale_colour_manual(values = id_colors, guide = "none") +
    scale_shape_manual(values = shape_map) +
    annotate(
      "text", x = 1.5, y = Inf, label = diet_label,
      vjust = 1.3, size = 3.2
    ) +
    coord_cartesian(clip = "off") +
    labs(
      title = "Metagenomic alpha diversity",
      subtitle = "Participant-period means",
      x = "Intervention diet", y = "Shannon diversity", shape = "Sequence"
    ) +
    theme_luxfico()

  # Secondary five-condition plot. Lines indicate repeated observations from
  # the same participant; their x-order is a condition display order rather
  # than chronological order.
  alpha_five <- alpha_all_visits$data %>%
    mutate(
      NID = factor(NID),
      StudyPeriod = factor(StudyPeriod, levels = c("RE", "HF", "HW", "LF", "LW"))
    )
  p_alpha_five <- ggplot(alpha_five, aes(StudyPeriod, Shannon)) +
    geom_line(aes(group = NID, colour = NID), linewidth = 0.3, alpha = 0.55) +
    geom_boxplot(
      aes(fill = StudyPeriod), width = 0.55, outlier.shape = NA,
      alpha = 0.35, colour = "black"
    ) +
    geom_point(
      aes(shape = Sequence, colour = NID),
      position = position_jitter(width = 0.07, height = 0),
      size = 2, alpha = 0.82
    ) +
    scale_fill_manual(values = visit_colors, guide = "none") +
    scale_colour_manual(values = id_colors, guide = "none") +
    scale_shape_manual(values = shape_map) +
    labs(
      title = "Shannon diversity across study conditions",
      subtitle = "Participant-period means; condition display order",
      x = NULL, y = "Shannon diversity", shape = "Sequence"
    ) +
    theme_luxfico()

  # Add only BH-significant comparisons from the prespecified family of ten
  # all-visit contrasts. This avoids recomputing tests inside the plotting code.
  significant_alpha <- alpha_all_visits$contrasts %>%
    filter(is.finite(p_value_BH), p_value_BH < 0.05) %>%
    separate(contrast, into = c("group1", "group2"), sep = " - ") %>%
    mutate(
      x1 = match(group1, levels(alpha_five$StudyPeriod)),
      x2 = match(group2, levels(alpha_five$StudyPeriod)),
      label = sprintf("BH p = %.3g", p_value_BH)
    ) %>%
    filter(!is.na(x1), !is.na(x2))

  if (nrow(significant_alpha) > 0) {
    alpha_range <- diff(range(alpha_five$Shannon, na.rm = TRUE))
    if (!is.finite(alpha_range) || alpha_range == 0) alpha_range <- 1
    y_start <- max(alpha_five$Shannon, na.rm = TRUE) + 0.08 * alpha_range
    significant_alpha$y <- y_start +
      seq(0, by = 0.10 * alpha_range, length.out = nrow(significant_alpha))

    for (i in seq_len(nrow(significant_alpha))) {
      row <- significant_alpha[i, ]
      p_alpha_five <- p_alpha_five +
        annotate(
          "segment", x = row$x1, xend = row$x2,
          y = row$y, yend = row$y, linewidth = 0.35
        ) +
        annotate(
          "text", x = mean(c(row$x1, row$x2)), y = row$y,
          label = row$label, vjust = -0.25, size = 2.7
        )
    }
    p_alpha_five <- p_alpha_five +
      expand_limits(y = max(significant_alpha$y) + 0.08 * alpha_range)
  }

  # Chronological plot: retain each available day-level Shannon value to show
  # within-period variation, while overlaying boxplots of the participant-
  # period means that are used for inference.
  # Statistics shown above the stacked panels: adjusted LF-HF Diet effect from
  # the primary crossover model plus BH-significant all-visit contrasts.
  sig_visit <- alpha_all_visits$contrasts %>%
    filter(is.finite(p_value_BH), p_value_BH < 0.05)
  alpha_stats_label <- paste0(
    diet_label, "\nAll-visit contrasts (BH): ",
    if (nrow(sig_visit) == 0) {
      "none significant"
    } else {
      paste(
        sprintf("%s p = %.3g", gsub(" - ", " vs ", sig_visit$contrast),
                sig_visit$p_value_BH),
        collapse = "; "
      )
    }
  )

  alpha_chronology <- alpha_all_visits$sample_data %>%
    add_visit_order() %>%
    mutate(
      DAY = as.integer(as.character(DAY)),
      StudyDay = DAY + 7L * (VisitOrder - 1L),
      NID = factor(NID),
      Sequence = factor(Sequence, levels = c("L2H", "H2L")),
      StudyPeriod = factor(StudyPeriod, levels = c("RE", "HF", "HW", "LF", "LW"))
    ) %>%
    arrange(NID, StudyDay)

  alpha_period_chronology <- alpha_five %>%
    add_visit_order() %>%
    mutate(PeriodCenterDay = -1L + 7L * VisitOrder)

  observed_study_days <- c(-2, -1, 0, 5:7, 12:14, 19:21, 26:28)
  p_alpha_chronology <- ggplot(
    alpha_chronology,
    aes(StudyDay, Shannon, group = NID)
  ) +
    geom_boxplot(
      data = alpha_period_chronology,
      aes(
        x = PeriodCenterDay, y = Shannon,
        group = interaction(Sequence, StudyPeriod), fill = StudyPeriod
      ),
      inherit.aes = FALSE,
      width = 2.4, outlier.shape = NA, alpha = 0.20,
      colour = "grey25", linewidth = 0.35
    ) +
    geom_line(aes(colour = NID), linewidth = 0.40, alpha = 0.55) +
    geom_point(
      aes(colour = NID, shape = Sequence), size = 2.2, alpha = 0.9
    ) +
    # H2L stacked on top of L2H.
    facet_wrap(~ Sequence, ncol = 1) +
    scale_x_continuous(
      limits = c(-3, 29),
      breaks = observed_study_days
    ) +
    scale_colour_manual(values = id_colors, guide = "none") +
    scale_fill_manual(values = visit_colors, name = "Study condition") +
    scale_shape_manual(values = shape_map) +
    labs(
      title = "Shannon diversity across the study",
      subtitle = alpha_stats_label,
      x = "Study day", y = "Shannon diversity",
      shape = "Sequence"
    ) +
    theme_luxfico() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    ) +
    # Each panel: 6.5 cm wide x 4 cm high.
    fix_panel_size(6.5, 4)

  # Global Bray-Curtis PCoA for all five participant-period mean profiles.
  pcoa_all <- make_pcoa_data(
    all_visit_profiles$abundance,
    all_visit_profiles$metadata,
    "ProfileID"
  )
  pcoa_all$data <- add_visit_order(pcoa_all$data) %>%
    arrange(NID, VisitOrder)

  p_pcoa_visit <- ggplot(pcoa_all$data, aes(PCoA1, PCoA2)) +
    geom_path(aes(group = NID), colour = "grey72", linewidth = 0.35, alpha = 0.65) +
    geom_point(
      aes(colour = StudyPeriod, shape = Sequence), size = 2.5, alpha = 0.9
    ) +
    scale_colour_manual(values = visit_colors) +
    scale_shape_manual(values = shape_map) +
    labs(
      title = "Bray-Curtis PCoA",
      subtitle = paste("Participant-period mean metagenomic profiles;", beta_visit_label),
      x = pcoa_all$axis_labels[["PCoA1"]],
      y = pcoa_all$axis_labels[["PCoA2"]],
      colour = "Study condition", shape = "Sequence"
    ) +
    theme_luxfico() +
    square_pcoa_coord(pcoa_all$data) +
    fix_panel_size(6.5, 6.5)

  p_pcoa_nid <- ggplot(pcoa_all$data, aes(PCoA1, PCoA2)) +
    geom_path(aes(group = NID, colour = NID), linewidth = 0.45, alpha = 0.55) +
    geom_point(aes(colour = NID, shape = Sequence), size = 2.3, alpha = 0.9) +
    scale_colour_manual(values = nid_colors) +
    scale_shape_manual(values = shape_map) +
    labs(
      title = "Bray-Curtis PCoA coloured by participant",
      subtitle = "Participant-period mean metagenomic profiles",
      x = pcoa_all$axis_labels[["PCoA1"]],
      y = pcoa_all$axis_labels[["PCoA2"]],
      colour = "Participant", shape = "Sequence"
    ) +
    theme_luxfico() +
    square_pcoa_coord(pcoa_all$data) +
    fix_panel_size(6.5, 6.5)

  # Same global coordinates faceted by participant. Unlike separate per-donor
  # PCoAs, every facet retains a common and directly comparable geometry.
  p_pcoa_facet <- ggplot(pcoa_all$data, aes(PCoA1, PCoA2)) +
    geom_path(aes(group = NID), colour = "grey55", linewidth = 0.45) +
    geom_point(aes(colour = StudyPeriod), size = 1.8) +
    facet_wrap(~ NID, ncol = 6) +
    scale_colour_manual(values = visit_colors) +
    labs(
      title = "Within-participant Bray-Curtis trajectories",
      subtitle = "Common global PCoA axes in every facet",
      x = pcoa_all$axis_labels[["PCoA1"]],
      y = pcoa_all$axis_labels[["PCoA2"]],
      colour = "Study condition"
    ) +
    theme_luxfico(base_size = 8) +
    theme(legend.position = "bottom") +
    coord_equal()

  # Primary intervention-only PCoA, using the same profiles as PERMANOVA.
  pcoa_primary <- make_pcoa_data(
    period_profiles$abundance,
    period_profiles$metadata,
    "ProfileID"
  )
  p_primary <- ggplot(pcoa_primary$data, aes(PCoA1, PCoA2)) +
    geom_line(aes(group = NID), colour = "grey72", linewidth = 0.4) +
    geom_point(aes(colour = Diet, shape = Sequence), size = 2.7, alpha = 0.9) +
    scale_colour_manual(values = visit_colors[c("LF", "HF")]) +
    scale_shape_manual(values = shape_map) +
    labs(
      title = "LF versus HF Bray-Curtis PCoA",
      subtitle = paste("Participant-period mean metagenomic profiles;", beta_diet_label),
      x = pcoa_primary$axis_labels[["PCoA1"]],
      y = pcoa_primary$axis_labels[["PCoA2"]],
      colour = "Diet", shape = "Sequence"
    ) +
    theme_luxfico() +
    square_pcoa_coord(pcoa_primary$data) +
    fix_panel_size(6.5, 6.5)

  # Device sizes (inches) leave room around the fixed-size panels for axes,
  # titles and legends.
  save_figure(p_alpha_primary, "figure_alpha_shannon_primary_HF_vs_LF", 4.8, 4.2)
  save_figure(p_alpha_five, "figure_alpha_shannon_all_visits", 6.2, 4.2)
  save_figure(p_alpha_chronology, "figure_alpha_shannon_day_level_trajectory", 7.0, 6.6)
  save_figure(p_pcoa_visit, "figure_bray_pcoa_all_visits", 6.0, 5.0)
  save_figure(p_pcoa_nid, "figure_bray_pcoa_by_participant", 6.2, 5.0)
  save_figure(p_pcoa_facet, "figure_bray_pcoa_participant_facets", 10.5, 8.0)
  save_figure(p_primary, "figure_bray_pcoa_primary_HF_vs_LF", 6.0, 5.0)

  write.csv(
    pcoa_all$data,
    file.path(output_dir, "bray_pcoa_all_visit_coordinates.csv"),
    row.names = FALSE
  )
  write.csv(
    pcoa_primary$data,
    file.path(output_dir, "bray_pcoa_primary_coordinates.csv"),
    row.names = FALSE
  )
  write.csv(
    alpha_chronology,
    file.path(output_dir, "alpha_diversity_day_level_with_study_day.csv"),
    row.names = FALSE
  )

  invisible(list(
    alpha_primary = p_alpha_primary,
    alpha_all_visits = p_alpha_five,
    alpha_day_level_trajectory = p_alpha_chronology,
    pcoa_all_visits = p_pcoa_visit,
    pcoa_participant = p_pcoa_nid,
    pcoa_participant_facets = p_pcoa_facet,
    pcoa_primary = p_primary
  ))
}

# Akkermansia SGBs of interest and their display names. Matching is by SGB ID
# within the taxon names (e.g. "SGB9226" not followed by another digit).
match_akkermansia_sgbs <- function(taxa) {
  sgb_info <- tibble::tribble(
    ~sgb,      ~species,
    "SGB9226", "Akkermansia muciniphila",
    "SGB9228", "Akkermansia muciniphila B",
    "SGB9224", "Akkermansia sp001580195 (KLE1798)"
  )
  sgb_info$taxon <- vapply(sgb_info$sgb, function(id) {
    hit <- grep(paste0(id, "(?![0-9])"), taxa, perl = TRUE, value = TRUE)
    if (length(hit) > 1) {
      stop("More than one taxon matches ", id, ": ", paste(hit, collapse = ", "))
    }
    if (length(hit) == 0) NA_character_ else hit
  }, character(1))
  if (anyNA(sgb_info$taxon)) {
    warning(
      "Not found in the abundance table (skipped): ",
      paste(sgb_info$sgb[is.na(sgb_info$taxon)], collapse = ", ")
    )
    sgb_info <- sgb_info[!is.na(sgb_info$taxon), , drop = FALSE]
  }
  sgb_info
}

# Collection-time bins (COLTIME_Q in Table S7, e.g. "6:00-11:59"): order the
# levels chronologically and make the morning bin (starting at 06:00) the
# reference level, since morning (fasted) samples are the a priori comparison.
order_coltime_levels <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A")] <- NA_character_
  lev <- sort(unique(x[!is.na(x)]))
  if (length(lev) == 0) return(factor(x))
  start <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", lev)))
  if (anyNA(start)) {
    warning("Could not parse COLTIME_Q start times; levels left alphabetical.")
    ref <- lev[1]
  } else {
    lev <- lev[order(start)]
    start <- start[order(start)]
    ref <- if (any(start == 6)) lev[which(start == 6)[1]] else lev[1]
  }
  factor(x, levels = c(ref, setdiff(lev, ref)))
}

# Akkermansia SGBs: participant trajectories across the five study periods.
# One panel per SGB (free y-axis), dashed line and point per participant
# (coloured as elsewhere, shape = study arm), thick black line = mean across
# participants with +/- SEM error bars. Prevalence is recalculated from the
# data: a participant counts as positive when their mean relative abundance
# across their participant-period profiles exceeds AKK_DETECTION_THRESHOLD.
make_akkermansia_figures <- function(all_visit_profiles) {
  AKK_DETECTION_THRESHOLD <- 0.0001  # 0.01% as a proportion; same as the
                                     # MaAsLin3 participant-prevalence rule

  abundance <- all_visit_profiles$abundance  # profiles x taxa, proportions
  meta <- all_visit_profiles$metadata
  stopifnot(identical(rownames(abundance), meta$ProfileID))
  sgb_info <- match_akkermansia_sgbs(colnames(abundance))
  if (nrow(sgb_info) == 0) {
    warning("No Akkermansia SGB taxa found; Akkermansia figure not generated.")
    return(invisible(NULL))
  }

  plot_data <- purrr::map_dfr(seq_len(nrow(sgb_info)), function(i) {
    meta %>%
      mutate(
        sgb = sgb_info$sgb[i],
        species = sgb_info$species[i],
        taxon = sgb_info$taxon[i],
        Abundance_pct = 100 * abundance[ProfileID, sgb_info$taxon[i]]
      )
  })

  prevalence <- plot_data %>%
    group_by(sgb, species, NID) %>%
    summarise(mean_pct = mean(Abundance_pct), .groups = "drop") %>%
    group_by(sgb, species) %>%
    summarise(
      n_detected = sum(mean_pct > 100 * AKK_DETECTION_THRESHOLD),
      n_participants = n(),
      .groups = "drop"
    ) %>%
    mutate(prevalence_label = sprintf(
      "Prevalence: %d/%d", n_detected, n_participants
    ))

  # Donors below the detection threshold (participant mean <= 0.01%) are not
  # drawn individually: with this many samples, trace detections are more
  # likely demultiplexing carryover or other artefacts than real detections.
  # They are still counted in the prevalence denominator, but are excluded from
  # the mean line. The mean +/- SEM is calculated among positive donors only and
  # is not drawn when fewer than 2 donors are positive.
  positive_donors <- plot_data %>%
    group_by(sgb, NID) %>%
    summarise(
      positive = mean(Abundance_pct) > 100 * AKK_DETECTION_THRESHOLD,
      .groups = "drop"
    ) %>%
    group_by(sgb) %>%
    mutate(n_positive = sum(positive)) %>%
    ungroup()
  plot_data <- plot_data %>% left_join(positive_donors, by = c("sgb", "NID"))

  use_markdown <- requireNamespace("ggtext", quietly = TRUE)
  panel_levels <- vapply(seq_len(nrow(sgb_info)), function(i) {
    p <- prevalence[prevalence$sgb == sgb_info$sgb[i], ]
    if (use_markdown) {
      paste0(p$sgb, "<br>*", p$species, "*<br>", p$prevalence_label)
    } else {
      paste0(p$sgb, "\n", p$species, "\n", p$prevalence_label)
    }
  }, character(1))
  names(panel_levels) <- sgb_info$sgb
  plot_data <- plot_data %>%
    mutate(panel = factor(unname(panel_levels[sgb]), levels = panel_levels))

  nid_levels <- as.character(sort(unique(as.numeric(as.character(plot_data$NID)))))
  plot_data <- plot_data %>%
    mutate(NID = factor(as.character(NID), levels = nid_levels))

  p_akk <- ggplot(plot_data, aes(StudyPeriod, Abundance_pct)) +
    geom_line(
      data = ~ dplyr::filter(.x, positive),
      aes(group = NID, colour = NID),
      linetype = "dashed", linewidth = 0.35, alpha = 0.8
    ) +
    geom_point(
      data = ~ dplyr::filter(.x, positive),
      aes(colour = NID, shape = Sequence), size = 1.8, alpha = 0.9
    ) +
    stat_summary(
      data = ~ dplyr::filter(.x, positive, n_positive >= 2),
      aes(group = 1), fun = mean, geom = "line",
      colour = "black", linewidth = 1.1
    ) +
    stat_summary(
      data = ~ dplyr::filter(.x, positive, n_positive >= 2),
      aes(group = 1), fun.data = mean_se, geom = "errorbar",
      width = 0.15, colour = "black", linewidth = 0.4
    ) +
    facet_wrap(~ panel, ncol = 2, scales = "free_y") +
    scale_colour_manual(values = id_colors[nid_levels], name = "Participant") +
    scale_shape_manual(values = shape_map, name = "Study arm") +
    guides(colour = guide_legend(ncol = 2)) +
    labs(
      x = "Study period", y = "Relative abundance (%)",
      caption = paste(
        "Only participants with mean abundance > 0.01% are shown.",
        "Thick line: mean among those participants (not shown when n < 2);",
        "error bars: SEM."
      )
    ) +
    theme_luxfico() +
    theme(
      strip.text = if (use_markdown) {
        ggtext::element_markdown()
      } else {
        element_text(face = "bold")
      },
      strip.background = element_blank()
    )

  save_figure(p_akk, "figure_akkermansia_SGB_spaghetti_by_study_period", 8.5, 6.5)
  write.csv(
    prevalence,
    file.path(output_dir, "akkermansia_SGB_prevalence.csv"),
    row.names = FALSE
  )
  write.csv(
    plot_data %>% select(-panel),
    file.path(output_dir, "akkermansia_SGB_participant_period_abundance_pct.csv"),
    row.names = FALSE
  )

  invisible(list(plot = p_akk, prevalence = prevalence, data = plot_data))
}

# -----------------------------------------------------------------------------
# 8. MaAsLin3 model registry
# -----------------------------------------------------------------------------

RUN_MAASLIN3 <- TRUE

# MaAsLin3 is run on the individual biological-replicate samples. The random
# participant intercept accounts for repeated samples, while the fixed effects
# describe the crossover design. This is intentionally different from the
# participant-period mean profiles used for Bray-Curtis PERMANOVA.
run_maaslin3_registry <- function(
    ps_intervention,
    ps_all_samples = ps_intervention,
    output_root = output_dir) {
  if (!requireNamespace("maaslin3", quietly = TRUE)) {
    stop("Package 'maaslin3' is required for differential-abundance models.")
  }

  maaslin_root <- file.path(output_root, "maaslin3")
  dir.create(maaslin_root, recursive = TRUE, showWarnings = FALSE)

  feature_table <- as(otu_table(ps_intervention), "matrix")
  if (taxa_are_rows(ps_intervention)) feature_table <- t(feature_table)
  feature_table <- as.data.frame(
    feature_table, check.names = FALSE, stringsAsFactors = FALSE
  )

  metadata <- sample_metadata_tbl(ps_intervention) %>%
    add_crossover_variables() %>%
    filter(!is.na(Diet)) %>%
    as.data.frame(stringsAsFactors = FALSE)
  rownames(metadata) <- metadata$SampleID

  feature_table <- feature_table[rownames(metadata), , drop = FALSE]
  stopifnot(identical(rownames(feature_table), rownames(metadata)))

  metadata <- metadata %>%
    mutate(
      NID = factor(NID),
      # HF is the reference level so that MaAsLin3 reports DietLF, i.e. LF
      # versus HF (LF in the numerator), matching the participant log2(LF/HF)
      # heatmap.
      Diet = factor(Diet, levels = c("HF", "LF")),
      Period = factor(Period, levels = c("1", "2")),
      Sequence = factor(Sequence, levels = c("L2H", "H2L"))
    )
  rownames(metadata) <- metadata$SampleID

  # Harmonize names used in earlier drafts with the names in Table S7.
  aliases <- c(
    load_galaxy = "PREDICTED_LOAD_1",
    load_metacardis = "PREDICTED_LOAD_2"
  )
  for (new_name in names(aliases)) {
    old_name <- aliases[[new_name]]
    if (!new_name %in% names(metadata) && old_name %in% names(metadata)) {
      metadata[[new_name]] <- metadata[[old_name]]
    }
  }

  # readxl may import numeric metadata as character when a worksheet column
  # also contains text such as NA. MaAsLin3 otherwise interprets each distinct
  # number as a categorical level and requests a reference category.
  # Unbinned Bristol stool score (1-7) as a numeric covariate: one linear slope,
  # which assumes equal spacing between scores.
  if ("BSS" %in% names(metadata) && !"BSS_score" %in% names(metadata)) {
    metadata$BSS_score <- metadata$BSS
  }
  numeric_covariates <- intersect(
    c("READS", "load_galaxy", "load_metacardis", "BSS_score"),
    names(metadata)
  )
  for (variable in numeric_covariates) {
    original <- trimws(as.character(metadata[[variable]]))
    original[original %in% c("", "NA", "N/A", "na", "n/a")] <- NA_character_
    converted <- suppressWarnings(as.numeric(original))
    conversion_failed <- !is.na(original) & is.na(converted)
    if (any(conversion_failed)) {
      warning(
        "Non-numeric values in ", variable, " were converted to NA: ",
        paste(unique(original[conversion_failed]), collapse = ", ")
      )
    }
    metadata[[variable]] <- converted
  }

  categorical_covariates <- intersect(
    c("SET", "SEX"),
    names(metadata)
  )
  for (variable in categorical_covariates) {
    metadata[[variable]] <- factor(metadata[[variable]])
  }

  # Collection-time bin (COLTIME_Q): chronological levels, morning reference.
  if ("COLTIME_Q" %in% names(metadata)) {
    metadata$COLTIME_Q <- order_coltime_levels(metadata$COLTIME_Q)
  }

  # Filters are fixed once for every model so transformation and covariate
  # sensitivities are evaluated on the same taxon set.
  prevalence <- colMeans(feature_table > 0, na.rm = TRUE)
  mean_abundance <- colMeans(feature_table, na.rm = TRUE)

  # Retain taxa present in at least 10% of intervention samples and with a
  # mean relative abundance of at least 0.01% (0.0001 as a proportion).
  keep_taxa <- prevalence >= 0.10 & mean_abundance >= 0.0001
  if (!any(keep_taxa)) stop("No taxa passed the MaAsLin3 abundance filters.")
  feature_filtered <- feature_table[, keep_taxa, drop = FALSE]

  # Participant-level prevalence is descriptive and is not used to exclude
  # taxa. For each participant, average each taxon's relative abundance across
  # all available samples (RE, HF, HW, LF and LW). A participant is positive
  # when that mean exceeds 0.01%; taxa positive in <50% of participants are
  # flagged. Collapsing within participant prevents people with more collected
  # samples from contributing more heavily to the prevalence estimate.
  prevalence_feature_table <- as(otu_table(ps_all_samples), "matrix")
  if (taxa_are_rows(ps_all_samples)) {
    prevalence_feature_table <- t(prevalence_feature_table)
  }
  prevalence_feature_table <- as.matrix(prevalence_feature_table)
  prevalence_feature_table <- prevalence_feature_table[
    , colnames(feature_table), drop = FALSE
  ]
  prevalence_row_totals <- rowSums(prevalence_feature_table)
  valid_prevalence_rows <- is.finite(prevalence_row_totals) &
    prevalence_row_totals > 0
  prevalence_feature_table <- prevalence_feature_table[
    valid_prevalence_rows, , drop = FALSE
  ]
  prevalence_feature_table <- sweep(
    prevalence_feature_table,
    1,
    rowSums(prevalence_feature_table),
    "/"
  )
  prevalence_metadata <- sample_metadata_tbl(ps_all_samples)
  prevalence_metadata <- prevalence_metadata[
    match(rownames(prevalence_feature_table), prevalence_metadata$SampleID),
    ,
    drop = FALSE
  ]
  participant_rows <- split(
    seq_len(nrow(prevalence_feature_table)),
    as.character(prevalence_metadata$NID)
  )
  participant_mean_abundance <- t(vapply(
    participant_rows,
    function(i) {
      colMeans(prevalence_feature_table[i, , drop = FALSE], na.rm = TRUE)
    },
    numeric(ncol(prevalence_feature_table))
  ))
  colnames(participant_mean_abundance) <- colnames(prevalence_feature_table)
  participant_prevalence <- colMeans(
    participant_mean_abundance > 0.0001,
    na.rm = TRUE
  )
  # TRUE only when prevalence is strictly above 50%; exactly 50% is FALSE.
  # Compared on participant counts to avoid floating-point issues at the boundary.
  n_prevalent_participants <- colSums(
    participant_mean_abundance > 0.0001,
    na.rm = TRUE
  )
  n_participants_prevalence <- colSums(!is.na(participant_mean_abundance))
  above_50_percent_participant_prevalence <-
    2 * n_prevalent_participants > n_participants_prevalence
  mean_abundance_among_prevalent_participants <- vapply(
    seq_len(ncol(participant_mean_abundance)),
    function(j) {
      values <- participant_mean_abundance[, j]
      prevalent_values <- values[is.finite(values) & values > 0.0001]
      if (length(prevalent_values) == 0) NA_real_ else mean(prevalent_values)
    },
    numeric(1)
  )
  names(mean_abundance_among_prevalent_participants) <-
    colnames(participant_mean_abundance)

  row_totals <- rowSums(feature_filtered)
  if (any(!is.finite(row_totals) | row_totals <= 0)) {
    stop("At least one MaAsLin3 sample has zero or invalid total abundance.")
  }
  feature_rel <- sweep(feature_filtered, 1, row_totals, "/")

  positive_values <- unlist(feature_rel[feature_rel > 0], use.names = FALSE)
  clr_pseudocount <- min(positive_values) / 2
  feature_clr <- log(feature_rel + clr_pseudocount)
  feature_clr <- sweep(feature_clr, 1, rowMeans(feature_clr), "-")
  feature_clr <- as.data.frame(feature_clr, check.names = FALSE)

  feature_ast <- as.data.frame(
    asin(sqrt(feature_rel)), check.names = FALSE
  )

  # -------------------------------------------------------------------------
  # Participant-specific LF/HF fold changes for heatmap visualization
  # -------------------------------------------------------------------------
  # Calculate one mean relative abundance per participant and diet by giving
  # each collected intervention-day sample equal weight. The visualization
  # effect is log2((LF + pseudocount) / (HF + pseudocount)); positive values
  # therefore indicate higher abundance on LF.
  # Use abundances normalized against the complete taxonomic profile before
  # selecting the retained taxa. Re-normalizing only the filtered taxa would
  # inflate values and make the 0.01% detection threshold incorrect.
  lfc_row_totals <- rowSums(feature_table)
  lfc_feature_rel <- sweep(feature_table, 1, lfc_row_totals, "/")
  lfc_feature_rel <- lfc_feature_rel[, keep_taxa, drop = FALSE]
  # Fixed pseudocount of +1 on the percent scale (relative abundance x 100),
  # added to both diets before the log2 ratio. Abundances elsewhere in this
  # script stay as proportions.
  lfc_pseudocount <- 1

  intervention_groups <- split(
    seq_len(nrow(lfc_feature_rel)),
    interaction(metadata$NID, metadata$Diet, drop = TRUE, sep = "__")
  )
  participant_diet_abundance <- t(vapply(
    intervention_groups,
    function(i) colMeans(lfc_feature_rel[i, , drop = FALSE], na.rm = TRUE),
    numeric(ncol(lfc_feature_rel))
  ))
  colnames(participant_diet_abundance) <- colnames(lfc_feature_rel)

  participant_diet_key <- imap_dfr(intervention_groups, function(i, key) {
    block <- metadata[i, , drop = FALSE]
    tibble(
      ProfileID = key,
      NID = as.character(block$NID[1]),
      Diet = as.character(block$Diet[1])
    )
  })
  participant_diet_key <- participant_diet_key[
    match(rownames(participant_diet_abundance), participant_diet_key$ProfileID),
    ,
    drop = FALSE
  ]

  lf_rows <- participant_diet_key %>%
    filter(Diet == "LF") %>%
    select(NID, LF_ProfileID = ProfileID)
  hf_rows <- participant_diet_key %>%
    filter(Diet == "HF") %>%
    select(NID, HF_ProfileID = ProfileID)
  paired_participants <- inner_join(lf_rows, hf_rows, by = "NID") %>%
    arrange(NID)

  if (nrow(paired_participants) < 2) {
    stop("Fewer than two participants have paired LF and HF profiles.")
  }

  lf_abundance <- participant_diet_abundance[
    paired_participants$LF_ProfileID, , drop = FALSE
  ]
  hf_abundance <- participant_diet_abundance[
    paired_participants$HF_ProfileID, , drop = FALSE
  ]
  rownames(lf_abundance) <- paired_participants$NID
  rownames(hf_abundance) <- paired_participants$NID

  participant_log2fc <- log2(
    (100 * lf_abundance + lfc_pseudocount) /
      (100 * hf_abundance + lfc_pseudocount)
  )

  # Participant-specific non-detection rule for visualization. A taxon is
  # labelled N.D. when its mean relative abundance across that participant's
  # LF and HF intervention profiles is <0.01% (0.0001 as a proportion).
  participant_intervention_mean <- (lf_abundance + hf_abundance) / 2
  participant_not_detected <- participant_intervention_mean < 0.0001

  # Audit table: why a participant's log2FC is N.D. and how that relates to the
  # prevalence flag. Prevalence uses each participant's mean across ALL study
  # samples (RE, HF, HW, LF, LW; strict > 0.01%); the log2FC N.D. rule uses only
  # the mean of the LF and HF intervention profiles (< 0.01%).
  if (all(colnames(lf_abundance) %in% colnames(participant_mean_abundance)) &&
      all(rownames(lf_abundance) %in% rownames(participant_mean_abundance))) {
    audit_all <- participant_mean_abundance[
      rownames(lf_abundance), colnames(lf_abundance), drop = FALSE
    ]
    detection_audit <- tibble(
      feature = rep(colnames(lf_abundance), each = nrow(lf_abundance)),
      NID = rep(rownames(lf_abundance), times = ncol(lf_abundance)),
      mean_pct_all_samples = as.vector(100 * audit_all),
      mean_pct_LF = as.vector(100 * lf_abundance),
      mean_pct_HF = as.vector(100 * hf_abundance),
      mean_pct_LF_HF = as.vector(100 * participant_intervention_mean),
      positive_for_prevalence = mean_pct_all_samples > 100 * 0.0001,
      ND_in_log2FC = as.vector(participant_not_detected)
    )
    write.csv(
      detection_audit,
      file.path(maaslin_root, "participant_taxon_detection_audit.csv"),
      row.names = FALSE
    )
  }

  # Ward.D2 clustering is based on each participant's mean metagenome profile
  # during the intervention (mean of the participant's LF and HF period means),
  # not on the LF/HF log2FC. Euclidean distances are computed on the raw
  # (untransformed) relative abundances, so abundant taxa dominate the
  # clustering. No N.D. imputation is needed because the profiles are complete.
  ward_profile <- participant_intervention_mean
  informative_taxa <- apply(
    ward_profile, 2, function(x) stats::sd(x) > 0
  )
  ward_input <- ward_profile[, informative_taxa, drop = FALSE]
  if (ncol(ward_input) == 0) {
    stop("No informative taxa remain for participant Ward.D2 clustering.")
  }
  ward_hc <- hclust(stats::dist(ward_input, method = "euclidean"),
                    method = "ward.D2")
  participant_order <- ward_hc$labels[ward_hc$order]
  ward_cluster_3 <- if (nrow(ward_input) >= 3) {
    stats::cutree(ward_hc, k = 3)
  } else {
    setNames(rep(NA_integer_, nrow(ward_input)), rownames(ward_input))
  }

  ward_assignments <- tibble(
    NID = participant_order,
    ward_D2_order = seq_along(participant_order),
    ward_D2_cluster_3 = unname(ward_cluster_3[participant_order])
  )
  write.csv(
    ward_assignments,
    file.path(maaslin_root, "participant_LF_HF_log2FC_WardD2_order.csv"),
    row.names = FALSE
  )

  pdf(
    file.path(maaslin_root, "participant_LF_HF_log2FC_WardD2_dendrogram.pdf"),
    width = 10, height = 6
  )
  plot(
    ward_hc,
    main = "Ward.D2 clustering of participant mean intervention metagenome profiles",
    sub = "Euclidean distance on mean LF/HF intervention relative abundance",
    xlab = "Participant", ylab = "Euclidean distance"
  )
  if (nrow(ward_input) >= 3) rect.hclust(ward_hc, k = 3, border = 2:4)
  dev.off()

  # Numeric matrix: N.D. cells are NA. This is convenient for heatmap software
  # that handles missing values directly.
  participant_log2fc_numeric <- participant_log2fc
  participant_log2fc_numeric[participant_not_detected] <- NA_real_
  participant_log2fc_numeric <- participant_log2fc_numeric[
    participant_order, , drop = FALSE
  ]

  visualization_prevalence_flags <- tibble(
    feature = names(participant_prevalence),
    participant_prevalence = as.numeric(participant_prevalence),
    participant_prevalence_percent = 100 * as.numeric(participant_prevalence),
    participant_prevalence_scope = "all_available_study_samples",
    mean_abundance_among_prevalent_participants = as.numeric(
      mean_abundance_among_prevalent_participants
    ),
    mean_abundance_percent_among_prevalent_participants = 100 * as.numeric(
      mean_abundance_among_prevalent_participants
    ),
    above_50_percent_participant_prevalence =
      as.logical(above_50_percent_participant_prevalence),
    log2FC_pseudocount = lfc_pseudocount,
    participant_ND_threshold = 0.0001,
    participant_ND_threshold_percent = 0.01
  )

  lfc_numeric_table <- as.data.frame(
    t(participant_log2fc_numeric), check.names = FALSE
  ) %>%
    rownames_to_column("feature") %>%
    left_join(visualization_prevalence_flags, by = "feature")

  write.csv(
    lfc_numeric_table,
    file.path(
      maaslin_root,
      "participant_LF_vs_HF_log2FC_WardD2_numeric.csv"
    ),
    row.names = FALSE,
    na = ""
  )

  # Display matrix: retain rounded fold changes as text and explicitly label
  # participant-specific non-detections as N.D. Prevalence and abundance
  # descriptors are appended after the Ward-ordered participant columns.
  lfc_display_matrix <- matrix(
    formatC(participant_log2fc_numeric, format = "f", digits = 3),
    nrow = nrow(participant_log2fc_numeric),
    dimnames = dimnames(participant_log2fc_numeric)
  )
  lfc_display_matrix[!is.finite(participant_log2fc_numeric)] <- "N.D."
  lfc_display_table <- as.data.frame(
    t(lfc_display_matrix), check.names = FALSE, stringsAsFactors = FALSE
  ) %>%
    rownames_to_column("feature") %>%
    left_join(visualization_prevalence_flags, by = "feature")

  write.csv(
    lfc_display_table,
    file.path(
      maaslin_root,
      "participant_LF_vs_HF_log2FC_WardD2_visualization.csv"
    ),
    row.names = FALSE,
    quote = TRUE
  )

  writeLines(
    c(
      paste0(
        "Effect direction: log2((LF% + pseudocount) / (HF% + pseudocount)), ",
        "with abundances in percent (relative abundance x 100)."
      ),
      paste0(
        "Pseudocount (percent scale): ",
        format(lfc_pseudocount, scientific = FALSE, digits = 8)
      ),
      paste0(
        "Participant-specific N.D. threshold: mean LF/HF intervention ",
        "relative abundance <0.0001 (0.01%)."
      ),
      paste0(
        "Ward.D2 ordering: Euclidean distance on participant mean ",
        "intervention metagenome profiles (raw relative abundance, mean of ",
        "LF and HF period means); not based on log2FC."
      )
    ),
    file.path(maaslin_root, "participant_LF_vs_HF_log2FC_notes.txt")
  )

  model_registry <- tibble::tribble(
    ~model_id, ~formula, ~data_type, ~normalization, ~transform, ~role,
    "primary_log", "~ Diet + Period + Sequence + (1 | NID)",
      "untransformed", "TSS", "LOG", "Primary crossover model",
    "exploratory_diet_by_sequence", "~ Diet * Sequence + (1 | NID)",
      "untransformed", "TSS", "LOG",
      "Exploratory sequence dependence; not a formal carryover test",
    "sensitivity_clr", "~ Diet + Period + Sequence + (1 | NID)",
      "clr", "NONE", "NONE", "Alternative CLR transformation",
    "sensitivity_ast", "~ Diet + Period + Sequence + (1 | NID)",
      "ast", "NONE", "NONE", "Alternative arcsine-square-root transformation",
    "sensitivity_SET", "~ Diet + Period + Sequence + SET + (1 | NID)",
      "untransformed", "TSS", "LOG", "Adjustment for sequencing set",
    "sensitivity_SEX", "~ Diet + Period + Sequence + SEX + (1 | NID)",
      "untransformed", "TSS", "LOG", "Adjustment for sex",
    "sensitivity_READS", "~ Diet + Period + Sequence + READS + (1 | NID)",
      "untransformed", "TSS", "LOG", "Adjustment for sequencing depth",
    "sensitivity_BSS", "~ Diet + Period + Sequence + BSS_score + (1 | NID)",
      "untransformed", "TSS", "LOG",
      "Adjustment for Bristol stool score (numeric 1-7, linear)",
    # Diagnostic (not in Table S10): the primary model restricted to the samples
    # that have BSS, to separate loss of samples from the effect of adjusting.
    "diagnostic_primary_BSS_samples", "~ Diet + Period + Sequence + (1 | NID)",
      "untransformed", "TSS", "LOG",
      "Diagnostic: primary model on samples with BSS available",
    "sensitivity_COLTIME", "~ Diet + Period + Sequence + COLTIME_Q + (1 | NID)",
      "untransformed", "TSS", "LOG", "Adjustment for time of stool collection",
    "sensitivity_load_1",
      "~ Diet + Period + Sequence + load_galaxy + (1 | NID)",
      "untransformed", "TSS", "LOG", "Adjustment for predicted microbial load 1",
    "sensitivity_load_2",
      "~ Diet + Period + Sequence + load_metacardis + (1 | NID)",
      "untransformed", "TSS", "LOG", "Adjustment for predicted microbial load 2"
  )

  # The Diet x Sequence column is exactly aliased with Period in a complete
  # two-period, two-sequence crossover. Consequently, the exploratory
  # interaction model cannot also contain Period. It is reported separately
  # and is never described as a formal carryover test.
  data_lookup <- list(
    untransformed = feature_filtered,
    clr = feature_clr,
    ast = feature_ast
  )

  formula_variables <- function(formula_text) {
    all.vars(stats::as.formula(formula_text))
  }

  registry_check <- model_registry %>%
    rowwise() %>%
    mutate(
      missing_metadata = paste(
        setdiff(formula_variables(formula), c(names(metadata), "NID")),
        collapse = ";"
      ),
      status = if_else(missing_metadata == "", "scheduled", "skipped_missing_metadata")
    ) %>%
    ungroup()

  # Covariate models also require complete cases. Primary and transformation
  # models are required; optional covariate models are skipped with an explicit
  # manifest entry when their Table S7 variable is unavailable.
  run_one <- function(registry_row) {
    model_id <- registry_row$model_id[[1]]
    formula_text <- registry_row$formula[[1]]
    data_type <- registry_row$data_type[[1]]
    normalization <- registry_row$normalization[[1]]
    transform <- registry_row$transform[[1]]
    missing_metadata <- registry_row$missing_metadata[[1]]

    if (nzchar(missing_metadata)) {
      message("Skipping ", model_id, "; missing metadata: ", missing_metadata)
      return(tibble(
        model_id = model_id, status = "skipped_missing_metadata",
        n_samples = NA_integer_, n_taxa = ncol(data_lookup[[data_type]]),
        note = missing_metadata
      ))
    }

    if (model_id == "diagnostic_primary_BSS_samples" &&
        !"BSS_score" %in% names(metadata)) {
      message("Skipping ", model_id, "; BSS_score not available.")
      return(tibble(
        model_id = model_id, status = "skipped_missing_metadata",
        n_samples = NA_integer_, n_taxa = ncol(data_lookup[[data_type]]),
        note = "BSS_score"
      ))
    }

    needed <- formula_variables(formula_text)
    # The diagnostic model keeps the primary formula but is restricted to
    # samples with a non-missing BSS_score.
    if (model_id == "diagnostic_primary_BSS_samples") {
      needed <- union(needed, "BSS_score")
    }
    needed <- intersect(needed, names(metadata))
    complete <- complete.cases(metadata[, needed, drop = FALSE])
    data_model <- data_lookup[[data_type]][complete, , drop = FALSE]
    meta_model <- droplevels(metadata[complete, , drop = FALSE])
    if (nrow(meta_model) < 4 || nlevels(meta_model$Diet) < 2) {
      message("Skipping ", model_id, "; insufficient complete observations.")
      return(tibble(
        model_id = model_id, status = "skipped_insufficient_data",
        n_samples = nrow(meta_model), n_taxa = ncol(data_model),
        note = "Fewer than four samples or only one Diet level"
      ))
    }

    model_dir <- file.path(maaslin_root, model_id)
    dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
    model_error <- NULL
    tryCatch(
      maaslin3::maaslin3(
        input_data = data_model,
        input_metadata = meta_model,
        output = model_dir,
        formula = formula_text,
        normalization = normalization,
        transform = transform,
        correction = "BH",
        standardize = TRUE,
        min_prevalence = 0,
        min_abundance = 0,
        evaluate_only = "abundance",
        warn_prevalence = FALSE,
        plot_associations = FALSE
      ),
      error = function(e) {
        model_error <<- conditionMessage(e)
      }
    )

    if (!is.null(model_error)) {
      if (identical(model_id, "primary_log")) {
        stop("Primary MaAsLin3 model failed: ", model_error)
      }
      warning("MaAsLin3 model ", model_id, " failed: ", model_error)
      return(tibble(
        model_id = model_id, status = "failed",
        n_samples = nrow(meta_model), n_taxa = ncol(data_model),
        note = model_error
      ))
    }

    tibble(
      model_id = model_id, status = "completed",
      n_samples = nrow(meta_model), n_taxa = ncol(data_model), note = ""
    )
  }

  run_manifest <- purrr::map_dfr(
    seq_len(nrow(registry_check)),
    ~ run_one(registry_check[.x, , drop = FALSE])
  ) %>%
    left_join(
      model_registry %>% select(model_id, formula, data_type, role),
      by = "model_id"
    ) %>%
    mutate(analysis_component = "abundance_only")

  write.csv(
    run_manifest,
    file.path(maaslin_root, "maaslin3_model_manifest.csv"),
    row.names = FALSE
  )
  write.csv(
    tibble(
      taxon = names(keep_taxa), prevalence = prevalence,
      mean_relative_abundance = mean_abundance,
      mean_relative_abundance_percent = 100 * mean_abundance,
      participant_prevalence = participant_prevalence,
      participant_prevalence_percent = 100 * participant_prevalence,
      participant_prevalence_scope = "all_available_study_samples",
      mean_abundance_among_prevalent_participants =
        mean_abundance_among_prevalent_participants,
      mean_abundance_percent_among_prevalent_participants =
        100 * mean_abundance_among_prevalent_participants,
      above_50_percent_participant_prevalence =
        above_50_percent_participant_prevalence,
      retained = keep_taxa
    ),
    file.path(maaslin_root, "maaslin3_taxon_filter.csv"),
    row.names = FALSE
  )

  # Consolidate the native MaAsLin3 tables into one long Table-S10-ready file.
  completed_ids <- run_manifest$model_id[run_manifest$status == "completed"]
  combined_results <- purrr::map_dfr(completed_ids, function(model_id) {
    result_file <- file.path(maaslin_root, model_id, "all_results.tsv")
    if (!file.exists(result_file)) {
      warning("MaAsLin3 result file not found: ", result_file)
      return(tibble())
    }
    result <- read.delim(
      result_file, check.names = FALSE, stringsAsFactors = FALSE
    )
    result$model_id <- model_id
    result
  }) %>%
    left_join(
      model_registry %>% select(model_id, model_formula = formula, role),
      by = "model_id"
    )

  prevalence_flags <- tibble(
    feature = names(participant_prevalence),
    participant_prevalence = as.numeric(participant_prevalence),
    participant_prevalence_percent = 100 * as.numeric(participant_prevalence),
    participant_prevalence_scope = "all_available_study_samples",
    mean_abundance_among_prevalent_participants = as.numeric(
      mean_abundance_among_prevalent_participants
    ),
    mean_abundance_percent_among_prevalent_participants = 100 * as.numeric(
      mean_abundance_among_prevalent_participants
    ),
    above_50_percent_participant_prevalence =
      as.logical(above_50_percent_participant_prevalence)
  )
  if ("feature" %in% names(combined_results)) {
    combined_results <- combined_results %>%
      left_join(prevalence_flags, by = "feature")
  }

  if (nrow(combined_results) > 0) {
    if (all(c("coef", "stderr") %in% names(combined_results))) {
      combined_results <- combined_results %>%
        mutate(
          conf_low_95 = coef - stats::qnorm(0.975) * stderr,
          conf_high_95 = coef + stats::qnorm(0.975) * stderr
        )
    }

    # MaAsLin3 supplies q-values. This additional column makes the intended
    # multiplicity family explicit: BH across taxa within each model and
    # coefficient (metadata/value) family, never across unrelated outcomes.
    p_col <- intersect(c("pval", "pval_individual"), names(combined_results))[1]
    if (!is.na(p_col) && all(c("metadata", "value") %in% names(combined_results))) {
      combined_results <- combined_results %>%
        group_by(model_id, metadata, value) %>%
        mutate(qval_BH_within_coefficient = p.adjust(.data[[p_col]], method = "BH")) %>%
        ungroup()
    }

    write.csv(
      combined_results,
      file.path(maaslin_root, "maaslin3_all_models_long.csv"),
      row.names = FALSE
    )

    if ("metadata" %in% names(combined_results)) {
      # Diet main-effect rows only. Interaction terms from the exploratory
      # Diet * Sequence model (e.g. value "LF:SequenceH2L") are excluded from
      # Table S10; they remain in maaslin3_all_models_long.csv.
      diet_results <- combined_results %>%
        filter(
          grepl("^Diet", metadata, ignore.case = TRUE),
          !grepl(":", metadata, fixed = TRUE),
          !grepl(":", value, fixed = TRUE),
          !grepl("^diagnostic_", model_id)
        )

      # ---- BSS adjustment comparison (diagnostic, not part of Table S10) ----
      # Compares the Diet effect per taxon in three fits:
      #   primary_log                     all intervention samples
      #   diagnostic_primary_BSS_samples  primary model, only samples with BSS
      #   sensitivity_BSS                 same samples, adjusted for numeric BSS (1-7)
      # so a loss of significance can be attributed either to dropping samples
      # or to the BSS adjustment itself.
      bss_ids <- c(
        primary = "primary_log",
        samples = "diagnostic_primary_BSS_samples",
        adjusted = "sensitivity_BSS"
      )
      comparison_p_col <- intersect(c("pval", "pval_individual"), names(combined_results))[1]
      comparison_q_col <- intersect(c("qval_individual", "qval"), names(combined_results))[1]
      if (all(bss_ids %in% completed_ids) && !is.na(comparison_p_col)) {
        BSS_Q_THRESHOLD <- 0.1
        diet_main <- combined_results %>%
          filter(
            grepl("^Diet", metadata, ignore.case = TRUE),
            !grepl(":", metadata, fixed = TRUE),
            !grepl(":", value, fixed = TRUE),
            model_id %in% bss_ids
          )
        pick_model <- function(id, suffix) {
          diet_main %>%
            filter(model_id == id) %>%
            transmute(
              feature,
              coef = coef, se = stderr,
              p = .data[[comparison_p_col]],
              q = if (is.na(comparison_q_col)) NA_real_ else .data[[comparison_q_col]]
            ) %>%
            rename_with(~ paste0(.x, "_", suffix), -feature)
        }
        n_samples_by_model <- run_manifest %>%
          filter(model_id %in% bss_ids) %>%
          select(model_id, n_samples)
        n_samples_of <- function(id) {
          n_samples_by_model$n_samples[n_samples_by_model$model_id == id][1]
        }
        bss_comparison <- pick_model(bss_ids[["primary"]], "primary") %>%
          left_join(pick_model(bss_ids[["samples"]], "bss_samples"), by = "feature") %>%
          left_join(pick_model(bss_ids[["adjusted"]], "bss_adjusted"), by = "feature") %>%
          mutate(
            n_samples_primary = n_samples_of(bss_ids[["primary"]]),
            n_samples_bss_models = n_samples_of(bss_ids[["adjusted"]]),
            sig_primary = q_primary < BSS_Q_THRESHOLD,
            sig_bss_samples = q_bss_samples < BSS_Q_THRESHOLD,
            sig_bss_adjusted = q_bss_adjusted < BSS_Q_THRESHOLD,
            coef_change_pct_from_sample_restriction =
              100 * (coef_bss_samples - coef_primary) / abs(coef_primary),
            coef_change_pct_from_BSS_adjustment =
              100 * (coef_bss_adjusted - coef_bss_samples) / abs(coef_bss_samples),
            attribution = case_when(
              sig_primary & !sig_bss_samples ~ "lost when restricted to samples with BSS",
              sig_bss_samples & !sig_bss_adjusted ~ "lost with BSS adjustment",
              sig_primary & sig_bss_adjusted ~ "retained",
              !sig_primary & sig_bss_adjusted ~ "gained with BSS adjustment",
              TRUE ~ "not significant"
            ),
            q_threshold = BSS_Q_THRESHOLD
          ) %>%
          arrange(q_primary)
        write.csv(
          bss_comparison,
          file.path(maaslin_root, "maaslin3_BSS_adjustment_comparison.csv"),
          row.names = FALSE
        )
      }

      # Retain a tidy/long version for auditing and downstream programming.
      # The manuscript-facing Table S10 below is wide, matching the layout of
      # the previous supplementary table: feature/metadata/value followed by a
      # contiguous block of statistics for each fitted model.
      write.csv(
        diet_results,
        file.path(maaslin_root, "maaslin3_diet_effects_table_S10_long.csv"),
        row.names = FALSE
      )

      diet_stat_columns <- intersect(
        c(
          "coef", "stderr", "pval", "qval",
          "pval_individual", "qval_individual", "pval_joint", "qval_joint",
          "qval_BH_within_coefficient", "conf_low_95", "conf_high_95"
        ),
        names(diet_results)
      )

      model_blocks <- lapply(completed_ids, function(current_model_id) {
        block <- diet_results %>%
          filter(model_id == current_model_id)

        if (nrow(block) == 0) return(NULL)

        model_info <- model_registry %>%
          filter(model_id == current_model_id) %>%
          slice(1)

        block <- block %>%
          transmute(
            feature,
            metadata,
            value,
            model_id = current_model_id,
            model_formula = model_info$formula[[1]],
            role = model_info$role[[1]],
            data_type = model_info$data_type[[1]],
            normalization = model_info$normalization[[1]],
            transform = model_info$transform[[1]],
            across(all_of(diet_stat_columns))
          )

        names_to_suffix <- setdiff(names(block), c("feature", "metadata", "value"))
        block %>%
          rename_with(
            ~ paste0(.x, "_", current_model_id),
            all_of(names_to_suffix)
          )
      })
      model_blocks <- Filter(Negate(is.null), model_blocks)

      if (length(model_blocks) > 0) {
        table_s10_wide <- reduce(
          model_blocks,
          full_join,
          by = c("feature", "metadata", "value")
        )

        # ---------------------------------------------------------------
        # Robustness of the Diet effect in each sensitivity model, relative
        # to primary_log. Per sensitivity model this adds:
        #   diet_p_lt_0.05_<model>        Diet p-value still < 0.05
        #   diet_same_direction_<model>   Diet coef has the same sign as primary
        #   diet_coef_stable_<model>      same sign AND |coef - primary coef| <=
        #                                 COEF_STABLE_REL_TOL * |primary coef|
        #                                 (NA for CLR/AST: coefficients are on a
        #                                 different scale from the primary model)
        #   covariate_min_p_<model>       smallest p-value among the added
        #                                 covariate's terms (secondary context)
        #   covariate_p_lt_0.05_<model>   added covariate itself associated with
        #                                 the feature (any level p < 0.05)
        # Covariate p-values are nominal and are not part of the Diet claim.
        # The exploratory Diet x Sequence model is not a covariate-adjustment
        # model and is excluded here.
        COEF_STABLE_REL_TOL <- 0.20
        primary_id <- "primary_log"
        sensitivity_ids <- completed_ids[grepl("^sensitivity_", completed_ids)]
        if (primary_id %in% completed_ids && length(sensitivity_ids) > 0 &&
            !is.na(p_col)) {
          primary_info <- model_registry %>% filter(model_id == primary_id) %>% slice(1)
          primary_ref <- diet_results %>%
            filter(model_id == primary_id) %>%
            transmute(
              feature, metadata, value,
              primary_coef = coef, primary_p = .data[[p_col]]
            )

          robustness_blocks <- lapply(sensitivity_ids, function(current_model_id) {
            model_info <- model_registry %>%
              filter(model_id == current_model_id) %>%
              slice(1)
            covariates <- setdiff(
              formula_variables(model_info$formula[[1]]),
              c("Diet", "Period", "Sequence", "NID")
            )
            same_scale <- identical(model_info$data_type[[1]], primary_info$data_type[[1]]) &&
              identical(model_info$transform[[1]], primary_info$transform[[1]]) &&
              identical(model_info$normalization[[1]], primary_info$normalization[[1]])

            diet_block <- diet_results %>%
              filter(model_id == current_model_id) %>%
              transmute(feature, metadata, value, model_coef = coef,
                        model_p = .data[[p_col]]) %>%
              left_join(primary_ref, by = c("feature", "metadata", "value")) %>%
              mutate(
                diet_p_lt_0.05 = model_p < 0.05,
                diet_same_direction = sign(model_coef) == sign(primary_coef),
                diet_coef_stable = if (same_scale) {
                  diet_same_direction &
                    abs(model_coef - primary_coef) <=
                    COEF_STABLE_REL_TOL * abs(primary_coef)
                } else {
                  NA
                }
              ) %>%
              select(feature, metadata, value, diet_p_lt_0.05,
                     diet_same_direction, diet_coef_stable)

            if (length(covariates) > 0) {
              covariate_block <- combined_results %>%
                filter(model_id == current_model_id, metadata %in% covariates) %>%
                group_by(feature) %>%
                summarise(
                  covariate_min_p = if (any(is.finite(.data[[p_col]]))) {
                    min(.data[[p_col]], na.rm = TRUE)
                  } else {
                    NA_real_
                  },
                  covariate_p_lt_0.05 = if (any(is.finite(.data[[p_col]]))) {
                    any(.data[[p_col]] < 0.05, na.rm = TRUE)
                  } else {
                    NA
                  },
                  .groups = "drop"
                )
              diet_block <- diet_block %>% left_join(covariate_block, by = "feature")
            } else {
              diet_block <- diet_block %>%
                mutate(covariate_min_p = NA_real_, covariate_p_lt_0.05 = NA)
            }

            diet_block %>%
              rename_with(
                ~ paste0(.x, "_", current_model_id),
                -c(feature, metadata, value)
              )
          })

          table_s10_wide <- reduce(
            c(list(table_s10_wide), robustness_blocks),
            left_join,
            by = c("feature", "metadata", "value")
          )
        }

        # Put the strongest primary-model Diet results first, matching the old
        # table's practical ordering, while retaining every tested taxon.
        sort_p <- intersect(
          c("pval_primary_log", "pval_individual_primary_log"),
          names(table_s10_wide)
        )[1]
        if (!is.na(sort_p)) {
          table_s10_wide <- table_s10_wide %>%
            arrange(.data[[sort_p]], feature, metadata, value)
        } else {
          table_s10_wide <- table_s10_wide %>%
            arrange(feature, metadata, value)
        }

        write.csv(
          table_s10_wide,
          file.path(maaslin_root, "maaslin3_diet_effects_table_S10.csv"),
          row.names = FALSE
        )
      }
    }
  }

  invisible(list(
    manifest = run_manifest,
    results = combined_results,
    retained_taxa = names(keep_taxa)[keep_taxa]
  ))
}

# -----------------------------------------------------------------------------
# 9. Execute analyses
# -----------------------------------------------------------------------------

ps_intervention <- prepare_intervention_phyloseq(ps)
period_profiles <- make_period_mean_profiles(ps_intervention)
all_visit_profiles <- make_all_visit_mean_profiles(ps)

write.csv(
  period_profiles$metadata,
  file.path(output_dir, "participant_period_profile_metadata.csv"),
  row.names = FALSE
)
write.csv(
  period_profiles$abundance,
  file.path(output_dir, "participant_period_mean_relative_abundance.csv"),
  row.names = TRUE
)
write.csv(
  all_visit_profiles$metadata,
  file.path(output_dir, "all_visit_profile_metadata.csv"),
  row.names = FALSE
)
write.csv(
  all_visit_profiles$abundance,
  file.path(output_dir, "all_visit_mean_relative_abundance.csv"),
  row.names = TRUE
)

beta_primary <- run_primary_permanova(period_profiles)
beta_period1 <- run_period1_permanova(all_visit_profiles)
beta_all_visits <- run_all_visit_permanova(all_visit_profiles)
beta_pairwise_visits <- run_pairwise_visit_permanova(all_visit_profiles)

write.csv(
  beta_primary$permanova,
  file.path(output_dir, "bray_permanova_primary.csv"),
  row.names = FALSE
)
write.csv(
  beta_period1$permanova,
  file.path(output_dir, "bray_permanova_period1_change_from_reference.csv"),
  row.names = FALSE
)
write.csv(
  beta_period1$shift_distances,
  file.path(output_dir, "bray_period1_reference_shift_distances.csv"),
  row.names = FALSE
)
write.csv(
  beta_period1$shift_magnitude_test,
  file.path(output_dir, "bray_period1_reference_shift_magnitude_test.csv"),
  row.names = FALSE
)
write.csv(
  beta_period1$direct_period1_descriptive,
  file.path(output_dir, "bray_permanova_period1_direct_descriptive.csv"),
  row.names = FALSE
)
write.csv(
  beta_primary$dispersion,
  file.path(output_dir, "bray_dispersion_tests.csv"),
  row.names = FALSE
)
write.csv(
  beta_all_visits$omnibus,
  file.path(output_dir, "bray_permanova_all_visit_omnibus.csv"),
  row.names = FALSE
)
write.csv(
  beta_pairwise_visits,
  file.path(output_dir, "bray_permanova_all_visit_pairwise.csv"),
  row.names = FALSE
)

alpha_results <- run_alpha_models(ps_intervention)
alpha_all_visits <- run_alpha_all_visits(ps)
write.csv(
  alpha_results$data,
  file.path(output_dir, "alpha_diversity_participant_period.csv"),
  row.names = FALSE
)
write.csv(
  alpha_results$contrasts,
  file.path(output_dir, "alpha_diversity_contrasts.csv"),
  row.names = FALSE
)
write.csv(
  alpha_results$marginal_means,
  file.path(output_dir, "alpha_diversity_marginal_means.csv"),
  row.names = FALSE
)
write.csv(
  alpha_results$interaction_tests,
  file.path(output_dir, "alpha_diversity_diet_by_sequence_tests.csv"),
  row.names = FALSE
)
write.csv(
  alpha_all_visits$data,
  file.path(output_dir, "alpha_diversity_all_visit_participant_means.csv"),
  row.names = FALSE
)
write.csv(
  alpha_all_visits$marginal_means,
  file.path(output_dir, "alpha_diversity_all_visit_marginal_means.csv"),
  row.names = FALSE
)
write.csv(
  alpha_all_visits$contrasts,
  file.path(output_dir, "alpha_diversity_all_visit_pairwise_contrasts.csv"),
  row.names = FALSE
)

figure_objects <- make_metagenomic_figures(
  period_profiles = period_profiles,
  all_visit_profiles = all_visit_profiles,
  alpha_results = alpha_results,
  alpha_all_visits = alpha_all_visits,
  beta_primary = beta_primary,
  beta_all_visits = beta_all_visits
)

akkermansia_figures <- make_akkermansia_figures(all_visit_profiles)

if (RUN_MAASLIN3) {
  maaslin_results <- run_maaslin3_registry(
    ps_intervention = ps_intervention,
    ps_all_samples = ps
  )
}

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

message("Microbiome crossover reanalysis complete: ", normalizePath(output_dir))
