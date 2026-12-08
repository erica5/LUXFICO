
# LUXFICO 16S diversity reanalysis
#
# Analyses:
#   1. Primary HF-versus-LF crossover PERMANOVA adjusted for Period/Sequence
#   2. Period 1-only PERMANOVA sensitivity analysis
#   3. Five-level RE/HF/HW/LF/LW omnibus and paired post hoc PERMANOVAs
#   4. Matching alpha-diversity mixed models and pairwise contrasts
#
# Distance analyses:
#   - Primary Bray-Curtis recomputed from Table S23 participant-period means
#   - Bray-Curtis, unweighted UniFrac, and weighted UniFrac using one
#     metric-specific medoid sample per participant-period from supplied
#     sample-level distance matrices
#
# Analysis unit:
#   One mean genus relative-abundance profile per participant and study period.
#   Available day-level samples are averaged with equal weight.

suppressPackageStartupMessages({
  library(phyloseq)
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

# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")

set.seed(20260707)

distance_matrix_files <- c(
  Bray_Curtis_Matrix_Medoid = file.path(distance_matrix_dir, "dist_bray.csv"),
  Unweighted_UniFrac_Medoid = file.path(distance_matrix_dir, "dist_unifrac.csv"),
  Weighted_UniFrac_Medoid = file.path(distance_matrix_dir, "dist_wunifrac.csv")
)

output_dir <- file.path(output_root, "16S_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Import genus counts from Table S23 and metadata from Table S7
# -----------------------------------------------------------------------------

required_files <- c(workbook_file, distance_matrix_files)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Input files not found: ", paste(missing_files, collapse = ", "))
}

# Row 4 contains the headers, so skip the first three rows.
table_s23 <- read_excel(
  workbook_file,
  sheet = "Table S23",
  skip = 3,
  col_names = TRUE,
  .name_repair = "minimal"
) %>%
  as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

if (ncol(table_s23) < 2) {
  stop("Table S23 did not contain a taxon column plus sample columns.")
}

# The first column contains genus identifiers. Remove blank/footer rows and
# completely blank columns that may follow the table in the worksheet.
names(table_s23)[1] <- "Taxon"
# Base-R subsetting is used because dplyr::filter() fails on the duplicate or
# blank column names that .name_repair = "minimal" can leave behind.
table_s23 <- table_s23[
  !is.na(table_s23$Taxon) & trimws(as.character(table_s23$Taxon)) != "",
  , drop = FALSE
]

nonempty_columns <- vapply(table_s23, function(x) any(!is.na(x) & trimws(as.character(x)) != ""), logical(1))
table_s23 <- table_s23[, nonempty_columns, drop = FALSE]

taxon_ids <- as.character(table_s23$Taxon)
if (anyDuplicated(taxon_ids)) {
  stop("Duplicated genus identifiers were found in Table S23.")
}

count_df <- table_s23[, setdiff(names(table_s23), "Taxon"), drop = FALSE]
sample_ids <- names(count_df)
if (any(sample_ids == "") || anyDuplicated(sample_ids)) {
  stop("Table S23 contains blank or duplicated sample identifiers.")
}

count_matrix <- vapply(count_df, function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}, numeric(nrow(count_df)))
count_matrix <- as.matrix(count_matrix)
rownames(count_matrix) <- taxon_ids
colnames(count_matrix) <- sample_ids

if (any(!is.finite(count_matrix)) || any(count_matrix < 0)) {
  stop("Table S23 contains nonnumeric, missing, infinite, or negative count values.")
}

# Parse donor, visit, and collection day directly from NID_VISIT_DAY.
parsed_ids <- tibble(SampleID = sample_ids) %>%
  extract(
    SampleID,
    into = c("NID", "VISITCODE", "DAY"),
    regex = "^([0-9]+)_(REF|HFD|HFW|LFD|LFW)_([0-9]+)$",
    remove = FALSE,
    convert = TRUE
  )

if (anyNA(parsed_ids[c("NID", "VISITCODE", "DAY")])) {
  bad_ids <- parsed_ids$SampleID[
    !complete.cases(parsed_ids[c("NID", "VISITCODE", "DAY")])
  ]
  stop(
    "These Table S23 sample names do not follow NID_VISIT_DAY: ",
    paste(bad_ids, collapse = ", ")
  )
}

# Table S7 begins at row 4 and supplies ARM plus ancillary sample metadata.
table_s7 <- read_excel(
  workbook_file,
  sheet = "Table S7",
  skip = 3,
  col_names = TRUE,
  .name_repair = "minimal"
) %>%
  as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

if (ncol(table_s7) < 2) {
  stop("Table S7 did not contain the expected sample metadata table.")
}
names(table_s7)[1] <- "NID_VISIT_DAY"
names(table_s7) <- make.unique(names(table_s7), sep = "__dup")
table_s7 <- table_s7 %>%
  filter(
    !is.na(NID_VISIT_DAY),
    trimws(as.character(NID_VISIT_DAY)) != ""
  ) %>%
  mutate(NID_VISIT_DAY = as.character(NID_VISIT_DAY))

if (anyDuplicated(table_s7$NID_VISIT_DAY)) {
  duplicated_ids <- unique(
    table_s7$NID_VISIT_DAY[duplicated(table_s7$NID_VISIT_DAY)]
  )
  stop(
    "Duplicated NID_VISIT_DAY values in Table S7: ",
    paste(duplicated_ids, collapse = ", ")
  )
}

missing_s7 <- setdiff(sample_ids, table_s7$NID_VISIT_DAY)
if (length(missing_s7) > 0) {
  stop(
    "Table S7 metadata missing for Table S23 samples: ",
    paste(missing_s7, collapse = ", ")
  )
}

# Preserve parsed design fields as authoritative. Rename any same-named Table
# S7 fields before joining so they can be checked explicitly.
check_fields <- intersect(c("NID", "PID", "VISITCODE", "DAY"), names(table_s7))
table_s7 <- table_s7 %>%
  rename_with(~ paste0(.x, "_TableS7"), all_of(check_fields))

metadata <- parsed_ids %>%
  mutate(PID = NID) %>%
  left_join(table_s7, by = c("SampleID" = "NID_VISIT_DAY"))

if (!"ARM" %in% names(metadata)) {
  stop("ARM was not found in Table S7.")
}
metadata$ARM <- toupper(trimws(as.character(metadata$ARM)))
if (anyNA(metadata$ARM) || any(metadata$ARM == "")) {
  stop("ARM is missing for at least one Table S23 sample in Table S7.")
}
unexpected_arms <- setdiff(unique(metadata$ARM), c("H2L", "L2H"))
if (length(unexpected_arms) > 0) {
  stop(
    "Unexpected ARM value(s) in Table S7: ",
    paste(unexpected_arms, collapse = ", "),
    ". Expected H2L or L2H."
  )
}

# Cross-check redundant Table S7 identifiers when present.
if ("NID_TableS7" %in% names(metadata)) {
  mismatch <- !is.na(metadata$NID_TableS7) &
    as.character(metadata$NID_TableS7) != as.character(metadata$NID)
  if (any(mismatch)) stop("Parsed NID disagrees with Table S7 for at least one sample.")
}
if ("PID_TableS7" %in% names(metadata)) {
  mismatch <- !is.na(metadata$PID_TableS7) &
    as.character(metadata$PID_TableS7) != as.character(metadata$PID)
  if (any(mismatch)) stop("Parsed PID disagrees with Table S7 for at least one sample.")
}
if ("VISITCODE_TableS7" %in% names(metadata)) {
  mismatch <- !is.na(metadata$VISITCODE_TableS7) &
    as.character(metadata$VISITCODE_TableS7) != as.character(metadata$VISITCODE)
  if (any(mismatch)) stop("Parsed VISITCODE disagrees with Table S7 for at least one sample.")
}
if ("DAY_TableS7" %in% names(metadata)) {
  mismatch <- !is.na(metadata$DAY_TableS7) &
    as.character(metadata$DAY_TableS7) != as.character(metadata$DAY)
  if (any(mismatch)) stop("Parsed DAY disagrees with Table S7 for at least one sample.")
}

# Table S23 defines the analyzed 16S samples. If Table S7 includes an
# availability flag, verify it without allowing it to silently alter the set.
if ("16S_AVAIL" %in% names(metadata)) {
  avail <- toupper(trimws(as.character(metadata$`16S_AVAIL`)))
  unavailable <- !is.na(avail) & !(avail %in% c("1", "TRUE", "YES", "Y"))
  if (any(unavailable)) {
    stop(
      "Table S23 contains samples not marked as 16S available in Table S7: ",
      paste(metadata$SampleID[unavailable], collapse = ", ")
    )
  }
}

metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$SampleID
metadata <- metadata[sample_ids, , drop = FALSE]

# Remove genera absent from every retained sample.
count_matrix <- count_matrix[rowSums(count_matrix) > 0, , drop = FALSE]

OTU <- otu_table(count_matrix, taxa_are_rows = TRUE)
SAM <- sample_data(metadata)
ps16 <- phyloseq(OTU, SAM)

message(
  "Imported ", ntaxa(ps16), " genera across ", nsamples(ps16),
  " retained samples from Table S23."
)

# -----------------------------------------------------------------------------
# 2. Metadata preparation
# -----------------------------------------------------------------------------

sample_metadata_tbl <- function(ps_object) {
  meta <- data.frame(
    sample_data(ps_object),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  sample_ids <- rownames(meta)
  names(meta) <- make.unique(names(meta), sep = "__dup")
  if ("SampleID" %in% names(meta)) {
    names(meta)[names(meta) == "SampleID"] <- "SampleID_metadata"
  }
  bind_cols(tibble(SampleID = sample_ids), as_tibble(meta, .name_repair = "minimal"))
}

add_design_variables <- function(meta) {
  required <- c("PID", "ARM", "VISITCODE")
  missing <- setdiff(required, names(meta))
  if (length(missing) > 0) {
    stop("Missing design columns: ", paste(missing, collapse = ", "))
  }
  
  meta %>%
    mutate(
      PID = factor(PID),
      Sequence = factor(ARM, levels = c("L2H", "H2L")),
      StudyPeriod = recode(
        as.character(VISITCODE),
        REF = "RE", HFD = "HF", HFW = "HW", LFD = "LF", LFW = "LW",
        .default = NA_character_
      ),
      StudyPeriod = factor(StudyPeriod, levels = c("RE", "HF", "HW", "LF", "LW")),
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
}

meta16 <- sample_metadata_tbl(ps16) %>%
  add_design_variables() %>%
  filter(!is.na(StudyPeriod))

profile_sample_counts <- meta16 %>%
  count(PID, StudyPeriod, name = "n_samples") %>%
  arrange(PID, StudyPeriod)
write.csv(
  profile_sample_counts,
  file.path(output_dir, "day_samples_per_participant_period.csv"),
  row.names = FALSE
)

write.csv(meta16, file.path(output_dir, "analysis_metadata.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Read and align a precomputed distance matrix
# -----------------------------------------------------------------------------

# Remove common non-biological changes introduced when IDs pass through
# Excel or data.frame(check.names = TRUE). The final regular expression still
# ensures that only valid LUXFICO sample IDs are retained.
clean_distance_ids <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^\\ufeff", "", x)
  x <- gsub('^"|"$', "", x)
  x <- sub("^X(?=[0-9]+_(?:REF|HFD|HFW|LFD|LFW)_[0-9]+$)", "", x, perl = TRUE)
  x
}

read_aligned_distance <- function(path, metadata) {
  # Try the common delimiters. Select the import producing the largest square
  # numeric matrix with matching row and column labels.
  readers <- list(
    comma = function() read.csv(path, header = TRUE, check.names = FALSE,
                                row.names = 1, quote = "\"", comment.char = ""),
    semicolon = function() read.csv2(path, header = TRUE, check.names = FALSE,
                                     row.names = 1, quote = "\"", comment.char = ""),
    tab = function() read.delim(path, header = TRUE, check.names = FALSE,
                                row.names = 1, quote = "\"", comment.char = "")
  )
  
  candidates <- purrr::imap(readers, function(reader, delimiter) {
    x <- tryCatch(reader(), error = function(e) NULL)
    if (is.null(x) || nrow(x) < 2 || ncol(x) < 2) return(NULL)
    
    rn <- clean_distance_ids(rownames(x))
    cn <- clean_distance_ids(colnames(x))
    numeric_x <- suppressWarnings(
      matrix(
        as.numeric(as.matrix(x)),
        nrow = nrow(x), ncol = ncol(x),
        dimnames = list(rn, cn)
      )
    )
    
    overlap <- length(intersect(rn, cn))
    valid_numeric <- sum(is.finite(numeric_x))
    list(
      matrix = numeric_x,
      delimiter = delimiter,
      score = overlap * 1e9 + valid_numeric
    )
  }) %>% purrr::compact()
  
  if (length(candidates) == 0) {
    stop("Could not read a two-dimensional distance matrix from: ", path)
  }
  
  best <- candidates[[which.max(vapply(candidates, `[[`, numeric(1), "score"))]]
  mat <- best$matrix
  
  if (anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat))) {
    stop("Duplicated sample IDs after cleaning distance matrix names: ", path)
  }
  
  metadata_ids <- clean_distance_ids(metadata$SampleID)
  shared <- metadata_ids[
    metadata_ids %in% rownames(mat) & metadata_ids %in% colnames(mat)
  ]
  if (length(shared) < 2) {
    stop(
      "Fewer than two samples align with distance matrix: ", path,
      "\nDetected delimiter: ", best$delimiter,
      "\nMetadata examples: ", paste(utils::head(metadata_ids, 6), collapse = ", "),
      "\nMatrix row-name examples: ", paste(utils::head(rownames(mat), 6), collapse = ", "),
      "\nMatrix column-name examples: ", paste(utils::head(colnames(mat), 6), collapse = ", ")
    )
  }
  
  mat <- mat[shared, shared, drop = FALSE]
  if (!isTRUE(all.equal(mat, t(mat), tolerance = 1e-8))) {
    stop("Distance matrix is not symmetric: ", path)
  }
  if (any(!is.finite(mat))) stop("Distance matrix contains invalid values: ", path)
  if (any(abs(diag(mat)) > 1e-8)) stop("Distance-matrix diagonal is not zero: ", path)
  
  list(
    distance = as.dist(mat),
    metadata = metadata[match(shared, metadata_ids), , drop = FALSE]
  )
}

# Select one representative observed sample per participant/study period from
# a distance matrix. The medoid minimizes mean distance to the other available
# days in that participant-period. Latest day breaks exact ties.
select_period_medoids <- function(aligned_distance, metric) {
  distance <- aligned_distance$distance
  metadata <- aligned_distance$metadata %>%
    filter(!is.na(StudyPeriod)) %>%
    mutate(
      Day_numeric = suppressWarnings(as.integer(sub("^.*_", "", SampleID)))
    )
  mat <- as.matrix(distance)
  
  groups <- split(
    seq_len(nrow(metadata)),
    interaction(metadata$PID, metadata$StudyPeriod, drop = TRUE, sep = "__")
  )
  
  selection <- imap_dfr(groups, function(i, group_id) {
    block <- metadata[i, , drop = FALSE]
    ids <- block$SampleID
    
    if (length(ids) == 1) {
      mean_distance <- 0
      selected_id <- ids
    } else {
      within <- mat[ids, ids, drop = FALSE]
      mean_distance_all <- rowMeans(within)
      candidates <- names(mean_distance_all)[
        abs(mean_distance_all - min(mean_distance_all)) < 1e-12
      ]
      candidate_meta <- block[match(candidates, block$SampleID), , drop = FALSE]
      candidate_meta <- candidate_meta %>%
        arrange(desc(Day_numeric), SampleID)
      selected_id <- candidate_meta$SampleID[1]
      mean_distance <- unname(mean_distance_all[selected_id])
    }
    
    selected <- block[match(selected_id, block$SampleID), , drop = FALSE]
    tibble(
      metric = metric,
      group_id = group_id,
      SampleID = selected_id,
      PID = selected$PID,
      Sequence = selected$Sequence,
      StudyPeriod = selected$StudyPeriod,
      Diet = selected$Diet,
      Period = selected$Period,
      selected_day = selected$Day_numeric,
      n_available_days = nrow(block),
      medoid_mean_within_period_distance = mean_distance
    )
  })
  
  selected_ids <- selection$SampleID
  selected_mat <- mat[selected_ids, selected_ids, drop = FALSE]
  selected_meta <- selection %>%
    select(SampleID, PID, Sequence, StudyPeriod, Diet, Period)
  
  list(
    distance = as.dist(selected_mat),
    metadata = selected_meta,
    selection = selection
  )
}

# -----------------------------------------------------------------------------
# 4. PERMANOVA helpers
# -----------------------------------------------------------------------------

subset_distance <- function(distance, keep_ids) {
  mat <- as.matrix(distance)
  as.dist(mat[keep_ids, keep_ids, drop = FALSE])
}

run_distance_analyses <- function(distance, metadata, metric, nperm = 9999) {
  stopifnot(identical(labels(distance), metadata$SampleID))
  
  # Five-level omnibus analysis.
  all_meta <- droplevels(metadata[!is.na(metadata$StudyPeriod), , drop = FALSE])
  all_dist <- subset_distance(distance, all_meta$SampleID)
  perm_all <- how(nperm = nperm)
  setBlocks(perm_all) <- all_meta$PID
  
  omnibus_fit <- adonis2(
    all_dist ~ StudyPeriod + Sequence,
    data = all_meta,
    permutations = perm_all,
    by = "margin"
  )
  omnibus <- as.data.frame(omnibus_fit) %>%
    rownames_to_column("term") %>%
    mutate(
      metric = metric,
      analysis = "all_visit_omnibus",
      n_samples = nrow(all_meta),
      n_participants = n_distinct(all_meta$PID),
      permutations = nperm
    )
  
  # Ten paired post hoc comparisons. Each uses participants represented in both
  # conditions and permutations restricted within participant.
  visit_levels <- c("RE", "HF", "HW", "LF", "LW")
  visit_pairs <- combn(visit_levels, 2, simplify = FALSE)
  
  pairwise <- map_dfr(visit_pairs, function(pair) {
    pair_meta <- all_meta %>%
      filter(StudyPeriod %in% pair) %>%
      group_by(PID) %>%
      filter(n_distinct(StudyPeriod) == 2) %>%
      ungroup() %>%
      mutate(StudyPeriod = factor(StudyPeriod, levels = pair)) %>%
      arrange(PID, StudyPeriod)
    
    pair_dist <- subset_distance(distance, pair_meta$SampleID)
    perm_pair <- how(nperm = nperm)
    setBlocks(perm_pair) <- pair_meta$PID
    
    fit <- adonis2(
      pair_dist ~ StudyPeriod,
      data = pair_meta,
      permutations = perm_pair,
      by = "margin"
    )
    fit_row <- as.data.frame(fit)["StudyPeriod", , drop = FALSE]
    
    dispersion <- betadisper(pair_dist, pair_meta$StudyPeriod)
    dispersion_test <- permutest(dispersion, permutations = perm_pair)
    
    tibble(
      metric = metric,
      contrast = paste(pair[2], "vs", pair[1]),
      group1 = pair[1],
      group2 = pair[2],
      n_participants = n_distinct(pair_meta$PID),
      n_samples = nrow(pair_meta),
      df = fit_row$Df,
      sum_of_squares = fit_row$SumOfSqs,
      R2 = fit_row$R2,
      pseudo_F = fit_row$F,
      p_value = fit_row$`Pr(>F)`,
      dispersion_F = unname(dispersion_test$tab[1, "F"]),
      dispersion_p = unname(dispersion_test$tab[1, "Pr(>F)"])
    )
  }) %>%
    mutate(
      p_value_BH = p.adjust(p_value, method = "BH"),
      dispersion_p_BH = p.adjust(dispersion_p, method = "BH"),
      analysis = "paired_pairwise_all_visit",
      permutations = nperm
    )
  
  # Primary intervention-only crossover model.
  crossover_meta <- metadata %>%
    filter(!is.na(Diet), !is.na(Period), !is.na(Sequence)) %>%
    group_by(PID) %>%
    filter(n_distinct(Diet) == 2, n_distinct(Period) == 2) %>%
    ungroup() %>%
    arrange(PID, Period)
  crossover_dist <- subset_distance(distance, crossover_meta$SampleID)
  perm_cross <- how(nperm = nperm)
  setBlocks(perm_cross) <- crossover_meta$PID
  
  crossover_fit <- adonis2(
    crossover_dist ~ Diet + Period + Sequence,
    data = crossover_meta,
    permutations = perm_cross,
    by = "margin"
  )
  crossover <- as.data.frame(crossover_fit) %>%
    rownames_to_column("term") %>%
    mutate(
      metric = metric,
      analysis = "primary_crossover",
      n_samples = nrow(crossover_meta),
      n_participants = n_distinct(crossover_meta$PID),
      permutations = nperm,
      interpretation = case_when(
        term == "Diet" ~ "Primary LF versus HF effect",
        term == "Period" ~ "Period 2 versus Period 1 effect",
        term == "Sequence" ~ "Do not interpret permutation p-value; between-participant term",
        TRUE ~ NA_character_
      )
    )
  
  # Period 1-only unpaired sensitivity analysis.
  period1_meta <- crossover_meta %>%
    filter(Period == "1") %>%
    droplevels()
  period1_dist <- subset_distance(distance, period1_meta$SampleID)
  period1_fit <- adonis2(
    period1_dist ~ Diet,
    data = period1_meta,
    permutations = nperm,
    by = "margin"
  )
  period1 <- as.data.frame(period1_fit) %>%
    rownames_to_column("term") %>%
    mutate(
      metric = metric,
      analysis = "period1_only",
      n_samples = nrow(period1_meta),
      n_participants = n_distinct(period1_meta$PID),
      permutations = nperm
    )
  
  list(
    omnibus = omnibus,
    pairwise = pairwise,
    crossover = crossover,
    period1 = period1
  )
}

# -----------------------------------------------------------------------------
# 5. Alpha-diversity analyses
# -----------------------------------------------------------------------------

run_alpha_16S <- function(ps_object, metadata) {
  abundance <- as(otu_table(ps_object), "matrix")
  if (taxa_are_rows(ps_object)) abundance <- t(abundance)
  abundance <- abundance[metadata$SampleID, , drop = FALSE]
  
  totals <- rowSums(abundance)
  if (any(totals <= 0)) stop("At least one retained 16S sample has zero counts.")
  proportions <- abundance / totals
  
  alpha_day <- tibble(
    SampleID = rownames(abundance),
    Shannon = apply(proportions, 1, function(p) {
      p <- p[p > 0]
      -sum(p * log(p))
    }),
    Observed = rowSums(abundance > 0)
  ) %>%
    left_join(
      metadata %>% select(SampleID, PID, Sequence, StudyPeriod, Diet, Period),
      by = "SampleID"
    )
  
  # Equal-weight average of available days within participant/study period.
  alpha <- alpha_day %>%
    group_by(PID, Sequence, StudyPeriod, Diet, Period) %>%
    summarise(
      Shannon = mean(Shannon, na.rm = TRUE),
      Observed = mean(Observed, na.rm = TRUE),
      n_day_samples = n(),
      .groups = "drop"
    )
  
  fit_outcome <- function(outcome) {
    crossover_data <- alpha %>% filter(!is.na(Diet), !is.na(Period))
    primary <- lmer(
      as.formula(paste0(outcome, " ~ Diet + Period + Sequence + (1 | PID)")),
      data = crossover_data,
      REML = TRUE
    )
    primary_contrasts <- map_dfr(c("Diet", "Period", "Sequence"), function(x) {
      # Diet: LF - HF (LF in the numerator); Period 2-1 and H2L-L2H unchanged.
      contrast_method <- if (x == "Diet") "pairwise" else "revpairwise"
      contrast(emmeans(primary, specs = x), contrast_method, adjust = "none") %>%
        summary(infer = c(TRUE, TRUE)) %>%
        as.data.frame() %>%
        mutate(outcome = outcome, analysis = "primary_crossover", contrast_family = x)
    })
    
    period1_data <- crossover_data %>% filter(Period == "1") %>% droplevels()
    period1_model <- lm(as.formula(paste0(outcome, " ~ Diet")), data = period1_data)
    period1_contrast <- contrast(
      emmeans(period1_model, ~ Diet), "pairwise", adjust = "none"
    ) %>%
      summary(infer = c(TRUE, TRUE)) %>%
      as.data.frame() %>%
      mutate(outcome = outcome, analysis = "period1_only", contrast_family = "Diet")
    
    all_visit_model <- lmer(
      as.formula(paste0(outcome, " ~ StudyPeriod + Sequence + (1 | PID)")),
      data = alpha,
      REML = TRUE
    )
    all_visit_emm <- emmeans(all_visit_model, ~ StudyPeriod)
    # revpairwise = later minus earlier in the RE, HF, HW, LF, LW order, so LF
    # is the numerator against HF (LF - HF).
    all_visit_contrasts <- contrast(all_visit_emm, method = "revpairwise", adjust = "none") %>%
      summary(infer = c(TRUE, TRUE)) %>%
      as.data.frame() %>%
      mutate(
        outcome = outcome,
        analysis = "all_visit_pairwise",
        contrast_family = "StudyPeriod",
        p_value_BH = p.adjust(p.value, method = "BH")
      )
    
    list(
      primary_model = primary,
      period1_model = period1_model,
      all_visit_model = all_visit_model,
      all_visit_means = summary(all_visit_emm, infer = c(TRUE, TRUE)) %>% as.data.frame(),
      contrasts = bind_rows(primary_contrasts, period1_contrast, all_visit_contrasts)
    )
  }
  
  fits <- set_names(map(c("Shannon", "Observed"), fit_outcome), c("Shannon", "Observed"))
  
  list(
    data = alpha,
    models = fits,
    all_visit_means = imap_dfr(fits, function(x, name) {
      x$all_visit_means %>% mutate(outcome = name)
    }),
    contrasts = map_dfr(fits, "contrasts")
  )
}

# -----------------------------------------------------------------------------
# 6. Execute and export
# -----------------------------------------------------------------------------

# Primary Bray-Curtis matrix recomputed directly from participant-period mean
# genus profiles from Table S23.
genus_counts <- as(otu_table(ps16), "matrix")
if (!taxa_are_rows(ps16)) genus_counts <- t(genus_counts)
genus_relative <- sweep(genus_counts, 2, colSums(genus_counts), "/")

sample_by_genus <- t(genus_relative)
sample_by_genus <- sample_by_genus[meta16$SampleID, , drop = FALSE]
profile_key <- interaction(meta16$PID, meta16$StudyPeriod, drop = TRUE, sep = "__")
split_rows <- split(seq_len(nrow(sample_by_genus)), profile_key)

period_mean_genus <- t(vapply(
  split_rows,
  function(i) colMeans(sample_by_genus[i, , drop = FALSE], na.rm = TRUE),
  numeric(ncol(sample_by_genus))
))
colnames(period_mean_genus) <- colnames(sample_by_genus)
period_mean_genus <- period_mean_genus / rowSums(period_mean_genus)

bray_meta <- imap_dfr(split_rows, function(i, key) {
  block <- meta16[i, , drop = FALSE]
  tibble(
    SampleID = key,
    PID = factor(as.character(block$PID[1])),
    Sequence = factor(as.character(block$Sequence[1]), levels = c("L2H", "H2L")),
    StudyPeriod = factor(
      as.character(block$StudyPeriod[1]),
      levels = c("RE", "HF", "HW", "LF", "LW")
    ),
    Diet = factor(as.character(block$Diet[1]), levels = c("LF", "HF")),
    Period = factor(as.character(block$Period[1]), levels = c("1", "2")),
    n_day_samples = nrow(block)
  )
})
bray_meta <- bray_meta[match(rownames(period_mean_genus), bray_meta$SampleID), ]
stopifnot(identical(rownames(period_mean_genus), bray_meta$SampleID))

bray_table_s23 <- vegdist(period_mean_genus, method = "bray")

distance_inputs <- list(
  Bray_Curtis_TableS23 = list(
    distance = bray_table_s23,
    metadata = bray_meta
  )
)

# Create one metric-specific medoid sample per participant/study period from
# each supplied sample-level distance matrix.
matrix_inputs <- imap(distance_matrix_files, function(path, metric) {
  aligned <- read_aligned_distance(path, meta16)
  select_period_medoids(aligned, metric = metric)
})
distance_inputs <- c(
  distance_inputs,
  map(matrix_inputs, ~ list(distance = .x$distance, metadata = .x$metadata))
)

medoid_selection <- map_dfr(matrix_inputs, "selection")
write.csv(
  medoid_selection,
  file.path(output_dir, "distance_matrix_period_medoid_selection.csv"),
  row.names = FALSE
)

write.csv(
  period_mean_genus,
  file.path(output_dir, "participant_period_mean_genus_relative_abundance.csv"),
  row.names = TRUE
)
write.csv(
  bray_meta,
  file.path(output_dir, "participant_period_profile_metadata.csv"),
  row.names = FALSE
)

distance_results <- imap(distance_inputs, function(x, metric) {
  run_distance_analyses(x$distance, x$metadata, metric = metric)
})

write.csv(
  map_dfr(distance_results, "omnibus"),
  file.path(output_dir, "permanova_all_visit_omnibus.csv"),
  row.names = FALSE
)
write.csv(
  map_dfr(distance_results, "pairwise"),
  file.path(output_dir, "permanova_all_visit_pairwise.csv"),
  row.names = FALSE
)
write.csv(
  map_dfr(distance_results, "crossover"),
  file.path(output_dir, "permanova_primary_crossover.csv"),
  row.names = FALSE
)
write.csv(
  map_dfr(distance_results, "period1"),
  file.path(output_dir, "permanova_period1_only.csv"),
  row.names = FALSE
)

alpha_results <- run_alpha_16S(ps16, meta16)
write.csv(
  alpha_results$data,
  file.path(output_dir, "alpha_diversity_data.csv"),
  row.names = FALSE
)
write.csv(
  alpha_results$all_visit_means,
  file.path(output_dir, "alpha_diversity_all_visit_marginal_means.csv"),
  row.names = FALSE
)
write.csv(
  alpha_results$contrasts,
  file.path(output_dir, "alpha_diversity_contrasts.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 7. Stool sample counts by donor (grid of available samples)
# -----------------------------------------------------------------------------

# One row per donor, one column per visit (V0-V4, taken from the number before
# the underscore in VISITCODE2 of Table S7) and per collection-day slot (1-3).
# Availability comes from Table S7 (16S_AVAIL and METAG_AVAIL):
#   left half-filled circle  = 16S only
#   right half-filled circle = metagenomic only
#   full circle              = both
# Visits 1 and 3 are shaded by diet (green = HF, pink = LF), derived from each
# donor's sequence.
s7_required <- c("NID_VISIT_DAY", "ARM", "VISITCODE2", "16S_AVAIL", "METAG_AVAIL")
if (!all(s7_required %in% names(table_s7))) {
  stop("Table S7 is missing: ", paste(setdiff(s7_required, names(table_s7)), collapse = ", "))
}
is_yes <- function(x) toupper(trimws(as.character(x))) %in% c("YES", "Y", "1", "TRUE")

sample_grid <- table_s7 %>%
  transmute(
    SampleID = NID_VISIT_DAY,
    ARM = toupper(trimws(as.character(ARM))),
    VISITCODE2 = as.character(VISITCODE2),
    has_16S = is_yes(`16S_AVAIL`),
    has_metag = is_yes(METAG_AVAIL)
  ) %>%
  filter(has_16S | has_metag) %>%
  extract(
    SampleID, into = c("Donor", "DayNum"),
    regex = "^([0-9]+)_[A-Za-z]+_([0-9]+)$", remove = FALSE, convert = TRUE
  ) %>%
  mutate(
    Sequence = factor(ARM, levels = c("L2H", "H2L")),
    Visit = suppressWarnings(as.integer(sub("_.*$", "", VISITCODE2)))
  )

if (anyNA(sample_grid$Donor) || anyNA(sample_grid$DayNum)) {
  stop("Some Table S7 sample IDs do not follow NID_VISIT_DAY: ",
       paste(sample_grid$SampleID[is.na(sample_grid$Donor) | is.na(sample_grid$DayNum)],
             collapse = ", "))
}

if (anyNA(sample_grid$Visit)) {
  stop(
    "VISITCODE2 (Table S7) could not be parsed into a visit number for: ",
    paste(sample_grid$SampleID[is.na(sample_grid$Visit)], collapse = ", ")
  )
}
if (anyNA(sample_grid$Donor)) stop("Donor IDs must be numeric for the sample-count plot.")

day_levels <- sort(unique(sample_grid$DayNum))
if (length(day_levels) > 3) {
  stop("More than three collection days found (", paste(day_levels, collapse = ", "),
       "); the sample-count grid expects three day slots.")
}
sample_grid$Slot <- match(sample_grid$DayNum, day_levels)

if (anyDuplicated(sample_grid[c("Donor", "Visit", "Slot")])) {
  stop("More than one sample maps to the same donor/visit/day slot.")
}

donor_info <- sample_grid %>%
  distinct(Donor, Sequence) %>%
  arrange(Donor)
if (anyDuplicated(donor_info$Donor)) stop("A donor has more than one study arm.")
n_donors <- nrow(donor_info)

cells <- expand_grid(Donor = donor_info$Donor, Visit = 0:4, Slot = 1:3) %>%
  left_join(donor_info, by = "Donor") %>%
  left_join(
    sample_grid %>% select(Donor, Visit, Slot, has_16S, has_metag),
    by = c("Donor", "Visit", "Slot")
  ) %>%
  mutate(
    has_16S = coalesce(has_16S, FALSE),
    has_metag = coalesce(has_metag, FALSE),
    present = has_16S | has_metag,
    state = case_when(
      has_16S & has_metag ~ "both",
      has_16S ~ "16S",
      has_metag ~ "metag",
      TRUE ~ NA_character_
    ),
    x = 2 + Visit * 3 + (Slot - 1),
    y = match(Donor, donor_info$Donor),
    diet = case_when(
      Visit == 1 & Sequence == "H2L" ~ "HF",
      Visit == 1 & Sequence == "L2H" ~ "LF",
      Visit == 3 & Sequence == "H2L" ~ "LF",
      Visit == 3 & Sequence == "L2H" ~ "HF",
      TRUE ~ "none"
    ),
    fill = case_when(
      diet == "HF" ~ "#D3E4D1",
      diet == "LF" ~ "#F4D1D1",
      TRUE ~ "#DCDCDC"
    )
  )

write.csv(
  cells %>% select(Donor, Sequence, Visit, Slot, has_16S, has_metag, present),
  file.path(output_dir, "stool_sample_availability_grid.csv"),
  row.names = FALSE
)

row_totals <- cells %>% group_by(Donor) %>% summarise(n = sum(present), .groups = "drop")
col_totals <- cells %>% group_by(x) %>% summarise(n = sum(present), .groups = "drop")
grand_total <- sum(cells$present)

y_visit <- -1
y_slot <- 0
y_total <- n_donors + 1
x_total <- 17

grid_cells <- bind_rows(
  # Donor ID and study-arm columns
  tibble(x = 0, y = donor_info$Donor %>% match(donor_info$Donor),
         label = as.character(donor_info$Donor), fill = "white", face = "plain"),
  tibble(x = 1, y = seq_len(n_donors), label = as.character(donor_info$Sequence),
         fill = ifelse(donor_info$Sequence == "H2L", "#B39DCC", "#FFB81C"),
         face = "plain"),
  # Row totals
  tibble(x = x_total, y = match(row_totals$Donor, donor_info$Donor),
         label = as.character(row_totals$n), fill = "white", face = "plain"),
  # Column totals
  tibble(x = col_totals$x, y = y_total, label = as.character(col_totals$n),
         fill = "white", face = "plain"),
  tibble(x = x_total, y = y_total, label = as.character(grand_total),
         fill = "white", face = "bold"),
  tibble(x = 0, y = y_total, label = "", fill = "white", face = "plain"),
  tibble(x = 1, y = y_total, label = "Total", fill = "white", face = "bold"),
  # Headers
  tibble(x = 0, y = y_slot, label = "Donor\nID", fill = "white", face = "bold"),
  tibble(x = 1, y = y_slot, label = "Study\narm", fill = "white", face = "bold"),
  tibble(x = x_total, y = y_slot, label = "Total", fill = "white", face = "bold"),
  tibble(x = 2:16, y = y_slot, label = as.character(rep(1:3, times = 5)),
         fill = "white", face = "bold"),
  tibble(x = 2 + 3 * (0:4) + 1, y = y_visit, label = paste0("V", 0:4),
         fill = "white", face = "bold")
)

visit_frames <- tibble(
  xmin = 1.5 + 3 * (0:4), xmax = 4.5 + 3 * (0:4),
  ymin = y_visit - 0.5, ymax = y_total + 0.5
)

plot_w <- 5.5
plot_h <- 7.7

# Marker radius of 0.045 in, converted to data units per axis so circles look
# round (cells are not square on the page).
y_legend <- y_total + 1.8
unit_x_in <- (plot_w - 0.3) / (x_total + 1.2)
unit_y_in <- (plot_h - 0.7) / (y_legend - y_visit + 1.2)
marker_rx <- 0.045 / unit_x_in
marker_ry <- 0.045 / unit_y_in

marker_polygon <- function(x, y, state, id) {
  angles <- switch(
    state,
    both = seq(0, 2 * pi, length.out = 41),
    `16S` = seq(pi / 2, 3 * pi / 2, length.out = 21),   # left half
    metag = seq(-pi / 2, pi / 2, length.out = 21)       # right half
  )
  tibble(id = id, px = x + marker_rx * cos(angles), py = y + marker_ry * sin(angles))
}

present_cells <- filter(cells, present)
marker_data <- purrr::pmap_dfr(
  list(present_cells$x, present_cells$y, present_cells$state, seq_len(nrow(present_cells))),
  marker_polygon
)

legend_items <- tibble(
  x = c(2, 6, 11), state = c("16S", "metag", "both"),
  label = c("16S only", "Metagenomic only", "Both")
)
legend_markers <- purrr::pmap_dfr(
  list(legend_items$x, y_legend, legend_items$state, 1000L + seq_len(nrow(legend_items))),
  marker_polygon
)

sample_count_plot <- ggplot() +
  geom_tile(
    data = cells, aes(x = x, y = y, fill = fill),
    colour = "grey40", linewidth = 0.2
  ) +
  geom_tile(
    data = grid_cells, aes(x = x, y = y, fill = fill),
    colour = "grey40", linewidth = 0.2
  ) +
  geom_polygon(data = marker_data, aes(x = px, y = py, group = id), fill = "black") +
  geom_polygon(data = legend_markers, aes(x = px, y = py, group = id), fill = "black") +
  geom_text(
    data = legend_items, aes(x = x + 0.5, y = y_legend, label = label),
    hjust = 0, size = 2.4
  ) +
  geom_text(
    data = grid_cells, aes(x = x, y = y, label = label, fontface = face),
    size = 2.6, lineheight = 0.85
  ) +
  geom_rect(
    data = visit_frames,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = NA, colour = "black", linewidth = 0.6
  ) +
  annotate("rect", xmin = -0.5, xmax = 1.5, ymin = y_slot - 0.5,
           ymax = y_total + 0.5, fill = NA, colour = "black", linewidth = 0.6) +
  annotate("rect", xmin = x_total - 0.5, xmax = x_total + 0.5,
           ymin = y_slot - 0.5, ymax = y_total + 0.5, fill = NA,
           colour = "black", linewidth = 0.6) +
  scale_fill_identity() +
  scale_y_reverse(expand = expansion(add = 0.1)) +
  scale_x_continuous(expand = expansion(add = 0.1)) +
  labs(title = "Stool sample counts by donor") +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(hjust = 0, size = 11, margin = margin(b = 6)),
        plot.margin = margin(8, 8, 8, 8))

ggsave(
  file.path(output_dir, "stool_sample_counts_by_donor.png"),
  sample_count_plot, width = plot_w, height = plot_h, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "stool_sample_counts_by_donor.pdf"),
  sample_count_plot, width = plot_w, height = plot_h, bg = "white"
)
message(
  "Stool sample-count plot written (", grand_total, " samples across ",
  n_donors, " donors: ", sum(cells$state == "both", na.rm = TRUE), " with both, ",
  sum(cells$state == "16S", na.rm = TRUE), " 16S only, ",
  sum(cells$state == "metag", na.rm = TRUE), " metagenomic only)."
)

# -----------------------------------------------------------------------------
# 9. Number of stool samples provided per study period
# -----------------------------------------------------------------------------

# Does the number of stool samples (0 to n_slots collection days) differ between
# study periods? Counts come from the same Table S7 availability used for the
# sample-count figure and are analysed three ways: any available sample, 16S
# available, and metagenomic available.
#   1. Descriptive counts per study period
#   2. Friedman omnibus test across RE/HF/HW/LF/LW (participants as blocks) and
#      paired Wilcoxon signed-rank tests for all 10 pairs (BH-adjusted)
#   3. Binomial mixed model (stools out of n_slots days, participant random
#      intercept): likelihood-ratio omnibus test and all 10 pairwise contrasts
#      (log odds, BH-adjusted)
#   4. Crossover model (Diet + Period + Sequence) for LF versus HF
n_slots <- length(day_levels)
period_levels <- c("RE", "HF", "HW", "LF", "LW")

stool_samples <- sample_grid %>%
  mutate(
    VisitCode = sub("^[0-9]+_([A-Za-z]+)_[0-9]+$", "\\1", SampleID),
    StudyPeriod = recode(
      VisitCode, REF = "RE", HFD = "HF", HFW = "HW", LFD = "LF", LFW = "LW",
      .default = NA_character_
    )
  )
if (anyNA(stool_samples$StudyPeriod)) {
  stop("Unrecognised visit code in sample IDs: ",
       paste(stool_samples$SampleID[is.na(stool_samples$StudyPeriod)], collapse = ", "))
}

count_long <- expand_grid(Donor = donor_info$Donor, StudyPeriod = period_levels) %>%
  left_join(donor_info, by = "Donor") %>%
  left_join(
    stool_samples %>%
      group_by(Donor, StudyPeriod) %>%
      summarise(n_any = n(), n_16S = sum(has_16S), n_metag = sum(has_metag),
                .groups = "drop"),
    by = c("Donor", "StudyPeriod")
  ) %>%
  mutate(
    across(c(n_any, n_16S, n_metag), ~ as.integer(coalesce(.x, 0L))),
    PID = factor(Donor),
    StudyPeriod = factor(StudyPeriod, levels = period_levels),
    Diet = factor(case_when(
      StudyPeriod == "HF" ~ "HF", StudyPeriod == "LF" ~ "LF", TRUE ~ NA_character_
    ), levels = c("LF", "HF")),
    Period = factor(case_when(
      Sequence == "H2L" & Diet == "HF" ~ "1",
      Sequence == "H2L" & Diet == "LF" ~ "2",
      Sequence == "L2H" & Diet == "LF" ~ "1",
      Sequence == "L2H" & Diet == "HF" ~ "2",
      TRUE ~ NA_character_
    ), levels = c("1", "2"))
  )

if (any(count_long$n_any > n_slots)) {
  stop("A participant has more stools in one period than the ", n_slots, " day slots.")
}
write.csv(
  count_long %>% select(Donor, Sequence, StudyPeriod, n_any, n_16S, n_metag),
  file.path(output_dir, "stool_counts_per_participant_period.csv"),
  row.names = FALSE
)

analyse_stool_counts <- function(measure, label) {
  d <- count_long %>% mutate(n = .data[[measure]])

  descriptive <- d %>%
    group_by(StudyPeriod) %>%
    summarise(
      measure = label, n_participants = n(), total_stools = sum(n),
      mean = mean(n), sd = sd(n), median = median(n), min = min(n), max = max(n),
      .groups = "drop"
    )

  wide <- d %>%
    select(PID, StudyPeriod, n) %>%
    pivot_wider(names_from = StudyPeriod, values_from = n)
  mat <- as.matrix(wide[, period_levels])

  friedman <- friedman.test(mat)

  wilcoxon <- map_dfr(combn(period_levels, 2, simplify = FALSE), function(pair) {
    x <- mat[, pair[1]]
    y <- mat[, pair[2]]
    p <- tryCatch(
      suppressWarnings(wilcox.test(y, x, paired = TRUE, exact = FALSE)$p.value),
      error = function(e) NA_real_
    )
    tibble(
      measure = label, analysis = "paired_wilcoxon",
      contrast = paste(pair[2], "vs", pair[1]),
      estimate = mean(y - x), SE = NA_real_, p_value = p
    )
  }) %>% mutate(p_value_BH = p.adjust(p_value, method = "BH"))

  # Binomial mixed model: stools provided out of the available day slots.
  d <- d %>% mutate(n_missing = n_slots - n)
  fit_binomial <- function(formula) {
    suppressWarnings(suppressMessages(
      glmer(formula, data = d, family = binomial,
            control = glmerControl(optimizer = "bobyqa"))
    ))
  }
  glmm <- tryCatch({
    full <- fit_binomial(cbind(n, n_missing) ~ StudyPeriod + Sequence + (1 | PID))
    null <- fit_binomial(cbind(n, n_missing) ~ Sequence + (1 | PID))
    lrt <- anova(null, full)
    ct <- contrast(emmeans(full, ~ StudyPeriod), method = "revpairwise", adjust = "none") %>%
      summary(infer = c(TRUE, TRUE)) %>%
      as.data.frame()
    list(
      omnibus = tibble(
        measure = label, test = "binomial_mixed_model_LRT",
        statistic = lrt$Chisq[2], df = lrt$Df[2], p_value = lrt$`Pr(>Chisq)`[2]
      ),
      pairwise = tibble(
        measure = label, analysis = "binomial_mixed_model",
        contrast = gsub(" - ", " vs ", as.character(ct$contrast)),
        estimate = ct$estimate, SE = ct$SE, p_value = ct$p.value
      ) %>% mutate(p_value_BH = p.adjust(p_value, method = "BH"))
    )
  }, error = function(e) {
    warning("Binomial mixed model failed for ", label, ": ", conditionMessage(e))
    list(omnibus = tibble(measure = label, test = "binomial_mixed_model_LRT",
                          statistic = NA_real_, df = NA_real_, p_value = NA_real_),
         pairwise = tibble())
  })

  crossover <- tryCatch({
    dx <- d %>% filter(!is.na(Diet), !is.na(Period))
    fit <- suppressWarnings(suppressMessages(
      glmer(cbind(n, n_missing) ~ Diet + Period + Sequence + (1 | PID),
            data = dx, family = binomial,
            control = glmerControl(optimizer = "bobyqa"))
    ))
    contrast(emmeans(fit, ~ Diet), method = "pairwise", adjust = "none") %>%
      summary(infer = c(TRUE, TRUE)) %>%
      as.data.frame() %>%
      transmute(
        measure = label, analysis = "crossover_binomial_mixed_model",
        contrast = gsub(" - ", " vs ", as.character(contrast)),
        estimate, SE, p_value = p.value
      )
  }, error = function(e) {
    warning("Crossover model failed for ", label, ": ", conditionMessage(e))
    tibble()
  })

  list(
    descriptive = descriptive,
    omnibus = bind_rows(
      tibble(measure = label, test = "friedman",
             statistic = unname(friedman$statistic),
             df = unname(friedman$parameter), p_value = friedman$p.value),
      glmm$omnibus
    ),
    pairwise = bind_rows(wilcoxon, glmm$pairwise),
    crossover = crossover
  )
}

stool_count_results <- list(
  analyse_stool_counts("n_any", "Any available stool"),
  analyse_stool_counts("n_16S", "16S available"),
  analyse_stool_counts("n_metag", "Metagenomic available")
)

write.csv(map_dfr(stool_count_results, "descriptive"),
          file.path(output_dir, "stool_count_descriptive.csv"), row.names = FALSE)
write.csv(map_dfr(stool_count_results, "omnibus"),
          file.path(output_dir, "stool_count_omnibus_tests.csv"), row.names = FALSE)
write.csv(map_dfr(stool_count_results, "pairwise"),
          file.path(output_dir, "stool_count_pairwise_tests.csv"), row.names = FALSE)
write.csv(map_dfr(stool_count_results, "crossover"),
          file.path(output_dir, "stool_count_crossover_tests.csv"), row.names = FALSE)

message("Stool-count tests written; Friedman p (any stool) = ",
        sprintf("%.3g", stool_count_results[[1]]$omnibus$p_value[1]))

# -----------------------------------------------------------------------------
# 10. Biosample counts and dietary records by study period
# -----------------------------------------------------------------------------

# Summary table: stool, blood and urine samples and diet-record days per study
# period (RE, HF, HW, LF, LW).
#   Stool     = Table S7 samples with 16S or metagenomic data (16S_AVAIL or METAG_AVAIL)
#   Blood     = participant-visit rows in Table S6 (NID_VISIT_2, header row 29)
#   Urine     = Table S6 participant-visit rows with a urine value
#   Diet days = distinct NID x DAY records in Table S4 (header row with NID,
#               VISIT, DAY; DAY is unique within participant and can be negative)
summary_periods <- c("RE", "HF", "HW", "LF", "LW")
summary_period_labels <- c(
  "Reference", "High fiber (HF) diet", "HF washout",
  "Low fiber (LF) diet", "LF washout"
)
visit_to_period <- function(x) {
  x <- toupper(trimws(as.character(x)))
  unname(c(REF = "RE", RE = "RE", HFD = "HF", HF = "HF", HFW = "HW", HW = "HW",
           LFD = "LF", LF = "LF", LFW = "LW", LW = "LW")[x])
}
count_by_period <- function(periods) {
  as.integer(table(factor(periods, levels = summary_periods)))
}

# --- Stool (Table S7) ---------------------------------------------------------
stool_periods <- visit_to_period(
  sub("^[0-9]+_([A-Za-z]+)_[0-9]+$", "\\1", table_s7$NID_VISIT_DAY)
)
if (anyNA(stool_periods)) {
  warning(sum(is.na(stool_periods)), " Table S7 samples have an unrecognised visit code and are excluded.")
}
stool_n <- count_by_period(
  stool_periods[is_yes(table_s7$`16S_AVAIL`) | is_yes(table_s7$METAG_AVAIL)]
)
stool_16S_n <- count_by_period(stool_periods[is_yes(table_s7$`16S_AVAIL`)])
stool_metag_n <- count_by_period(stool_periods[is_yes(table_s7$METAG_AVAIL)])

# --- Blood (Table S6) ---------------------------------------------------------
table_s6 <- read_excel(
  workbook_file, sheet = "Table S6", skip = 28, col_names = TRUE,
  .name_repair = "minimal"
) %>% as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)
s6_id_col <- which(trimws(names(table_s6)) == "NID_VISIT_2")[1]
if (is.na(s6_id_col)) s6_id_col <- 1L
blood_rows <- tibble(id = trimws(as.character(table_s6[[s6_id_col]]))) %>%
  extract(id, into = c("NID", "visit"), regex = "^([0-9]+)_([A-Za-z]+)$", remove = FALSE) %>%
  mutate(period = visit_to_period(visit)) %>%
  filter(!is.na(NID), !is.na(period)) %>%
  distinct(NID, period)
blood_n <- count_by_period(blood_rows$period)

# --- Diet records (Table S4) --------------------------------------------------
s4_raw <- read_excel(
  workbook_file, sheet = "Table S4", col_names = FALSE, col_types = "text",
  .name_repair = "minimal"
)
s4_top <- as.matrix(s4_raw[seq_len(min(15, nrow(s4_raw))), , drop = FALSE])
s4_header <- which(apply(s4_top, 1, function(r) {
  all(c("NID", "VISIT", "DAY") %in% toupper(trimws(as.character(r))))
}))[1]
if (is.na(s4_header)) stop("Table S4 header row with NID, VISIT and DAY was not found.")
s4_names <- toupper(trimws(as.character(unlist(s4_raw[s4_header, ]))))
s4_body <- seq_len(nrow(s4_raw)) > s4_header
diet_records <- tibble(
  NID = trimws(as.character(s4_raw[[match("NID", s4_names)]][s4_body])),
  VISIT = trimws(as.character(s4_raw[[match("VISIT", s4_names)]][s4_body])),
  DAY = trimws(as.character(s4_raw[[match("DAY", s4_names)]][s4_body]))
) %>%
  filter(!is.na(NID), NID != "", !is.na(VISIT), VISIT != "") %>%
  mutate(period = visit_to_period(VISIT))
if (anyNA(diet_records$period)) {
  warning("Table S4 visit values not recognised and excluded: ",
          paste(unique(diet_records$VISIT[is.na(diet_records$period)]), collapse = ", "))
}
if (any(is.na(diet_records$DAY) | diet_records$DAY == "")) {
  warning(sum(is.na(diet_records$DAY) | diet_records$DAY == ""),
          " Table S4 rows have no DAY and are excluded.")
}
diet_days <- diet_records %>%
  filter(!is.na(period), !is.na(DAY), DAY != "") %>%
  distinct(NID, DAY, period)
diet_n <- count_by_period(diet_days$period)

# --- Urine (Table S6: label in row 28, column names in row 29) ------------------
# Urine columns are the ones under a "urine" label in row 28 (labels may be
# written only over the first column of a block, so they are carried to the
# right until the next label). A participant-visit counts as a urine sample when
# any urine column has a value on that NID_VISIT_2 row. The block is read raw
# with fixed limits so columns line up exactly with the row-28 labels.
s6_raw <- read_excel(
  workbook_file, sheet = "Table S6",
  range = readxl::cell_limits(c(28L, 1L), c(2000L, 300L)),
  col_names = FALSE, col_types = "text", .name_repair = "minimal"
) %>% as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

s6_group_label <- trimws(as.character(unlist(s6_raw[1, ], use.names = FALSE)))
s6_col_name <- trimws(as.character(unlist(s6_raw[2, ], use.names = FALSE)))
s6_group_label[is.na(s6_group_label)] <- ""
s6_col_name[is.na(s6_col_name)] <- ""
for (j in seq_along(s6_group_label)) {
  if (s6_group_label[j] == "" && j > 1) s6_group_label[j] <- s6_group_label[j - 1]
}

s6_id_pos <- which(s6_col_name == "NID_VISIT_2")[1]
if (is.na(s6_id_pos)) stop("NID_VISIT_2 was not found in row 29 of Table S6.")
urine_pos <- which(
  s6_col_name != "" & grepl("urine", s6_group_label, ignore.case = TRUE)
)
urine_pos <- setdiff(urine_pos, s6_id_pos)
if (length(urine_pos) == 0) {
  stop("No Table S6 columns sit under a 'urine' label in row 28. Row 28 labels: ",
       paste(unique(s6_group_label[s6_group_label != ""]), collapse = " | "))
}
message("Urine columns (Table S6): ", paste(s6_col_name[urine_pos], collapse = ", "))

s6_body <- s6_raw[-(1:2), , drop = FALSE]
urine_present <- apply(s6_body[, urine_pos, drop = FALSE], 1, function(r) {
  v <- toupper(trimws(as.character(r)))
  any(!is.na(v) & v != "" & !(v %in% c("NA", "N/A", "NAN", ".")))
})
urine_rows_s6 <- tibble(
  id = trimws(as.character(s6_body[[s6_id_pos]])), present = urine_present
) %>%
  extract(id, into = c("NID", "visit"), regex = "^([0-9]+)_([A-Za-z]+)$", remove = FALSE) %>%
  mutate(period = visit_to_period(visit)) %>%
  filter(present, !is.na(NID), !is.na(period)) %>%
  distinct(NID, period)
urine_n <- count_by_period(urine_rows_s6$period)

# --- Table and figure -----------------------------------------------------------
biosample_summary <- tibble(
  `Study period` = c(summary_period_labels, "Total"),
  Stool = c(stool_n, sum(stool_n)),
  Blood = c(blood_n, sum(blood_n)),
  Urine = c(urine_n, sum(urine_n)),
  `Diet days` = c(diet_n, sum(diet_n))
)
write.csv(biosample_summary, file.path(output_dir, "biosample_and_diet_summary.csv"),
          row.names = FALSE)

# Stool counts by data type, for reference.
write.csv(
  tibble(`Study period` = c(summary_period_labels, "Total"),
         `Stool (16S or metagenomics)` = c(stool_n, sum(stool_n)),
         `Stool with 16S` = c(stool_16S_n, sum(stool_16S_n)),
         `Stool with metagenomics` = c(stool_metag_n, sum(stool_metag_n))),
  file.path(output_dir, "stool_counts_by_data_type.csv"), row.names = FALSE
)

# Column layout (data units): label | Stool Blood Urine | gap | Diet days
col_tbl <- tibble(
  name = c("label", "Stool", "Blood", "Urine", "Diet days"),
  xmin = c(0, 4.0, 5.1, 6.1, 7.5),
  xmax = c(4.0, 5.1, 6.1, 7.1, 8.9)
)
row_fill <- c("#DCDCDC", "#D3E4D1", "#DCDCDC", "#F4D1D1", "#DCDCDC", "white")
table_cells <- bind_rows(lapply(seq_len(6), function(i) {
  vals <- c(biosample_summary$`Study period`[i],
            as.character(unlist(biosample_summary[i, c("Stool", "Blood", "Urine", "Diet days")])))
  col_tbl %>% mutate(row = i, label = vals, fill = row_fill[i],
                     face = ifelse(i == 6, "bold", "plain"))
}))
header_cells <- col_tbl %>%
  mutate(row = 0, label = ifelse(name == "label", "", name), fill = "white", face = "bold")
all_cells <- bind_rows(table_cells, header_cells) %>%
  mutate(xmid = (xmin + xmax) / 2,
         is_label = name == "label",
         tx = ifelse(is_label, xmin + 0.1, xmid),
         hj = ifelse(is_label, 0, 0.5))
group_frames <- tibble(
  xmin = c(0, 4.0, 7.5), xmax = c(4.0, 7.1, 8.9), ymin = -0.5, ymax = 6.5
)
biosample_plot <- ggplot() +
  geom_rect(data = all_cells,
            aes(xmin = xmin, xmax = xmax, ymin = row - 0.5, ymax = row + 0.5, fill = fill),
            colour = "grey30", linewidth = 0.25) +
  geom_text(data = all_cells,
            aes(x = tx, y = row, label = label, hjust = hj, fontface = face), size = 3.4) +
  geom_rect(data = group_frames,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = "black", linewidth = 0.6) +
  annotate("text", x = 5.55, y = -1.3, label = "Biosample counts", size = 5) +
  annotate("text", x = 8.2, y = -1.3, label = "Dietary records", size = 5) +
  scale_fill_identity() +
  scale_y_reverse() +
  theme_void() +
  theme(plot.margin = margin(6, 6, 6, 6))
ggsave(file.path(output_dir, "biosample_and_diet_summary.png"), biosample_plot,
       width = 6.5, height = 3, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "biosample_and_diet_summary.pdf"), biosample_plot,
       width = 6.5, height = 3, bg = "white")
message("Biosample/diet summary written (stool ", sum(stool_n), ", blood ",
        sum(blood_n), ", urine ", sum(urine_n), ", diet days ", sum(diet_n), ").")

message("16S analysis complete: ", normalizePath(output_dir))

