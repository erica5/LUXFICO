# =============================================================================
# LUXFICO 16S: participant-clustered Monte Carlo power analysis of the
# HF-versus-LF crossover PERMANOVA (Bray-Curtis, participant-period mean profiles)
# =============================================================================
#
# Analysis unit (primary analysis):
#   Each stool sample (1-3 per participant during the last 3 days of each study
#   period) is converted from counts to relative abundance. A mean genus
#   profile is then calculated for each participant and period. Each randomized
#   intervention period therefore contributes one observation, periods with
#   more available samples receive no extra statistical weight, and the
#   analysis unit matches the level at which Diet and Period were assigned.
#
# Steps:
#   1. Observed crossover PERMANOVA: Diet + Period + Sequence, permutations
#      restricted within participant (Bray-Curtis on period-mean profiles)
#   2. PCoA of the Bray-Curtis distance (first 20 axes, then all axes with
#      positive eigenvalues)
#   3. Multivariate linear model on the PCoA axes (Diet, Period, Sequence);
#      residual covariance split into a between-participant and a
#      within-participant component
#   4. Monte Carlo simulation: participant-level + within-participant noise,
#      centred Diet effect scaled to a stated true R2; power = proportion of
#      simulations with PERMANOVA p < 0.05
#   5. Size check (R2 = 0), power over a grid of true R2 (0 to 0.02), and
#      minimum detectable true R2 at 80% power
#
# Usage:
#   Copy config.example.R to config.R, set workbook_file there, and run this
#   script from the folder that contains config.R. Output goes to
#   <output_root>/permanova_power.
#
# Input (workbook_file in config.R, the supplementary tables workbook):
#   - "Table S23": genus counts (genera in rows, samples in columns,
#                  sample names formatted NID_VISITCODE_DAY)
#   - "Table S7" : sample metadata, including ARM (H2L or L2H)
#
# =============================================================================
# 0. Settings
# =============================================================================

# All file paths are set in config.R (copy config.example.R to config.R and edit it).
if (!file.exists("config.R")) {
    stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
         "paths, and run from the folder containing the scripts.")
}
source("config.R")
output_dir <- file.path(output_root, "permanova_power")
seed <- 20260707

# Observed PERMANOVA
nperm_obs <- 9999

# Monte Carlo power analysis. Use n_sim_grid = 5000 and nperm_grid = 9999 for
# final reporting.
n_sim_grid   <- 5000
nperm_grid   <- 9999
true_r2_grid <- c(0, 0.002, 0.004, 0.006, 0.008, 0.010, 0.012, 0.015, 0.020)

# =============================================================================
# 1. Packages
# =============================================================================

required_packages <- c(
    "phyloseq", "readxl", "dplyr", "tibble", "tidyr", "vegan", "permute",
    "MASS", "ggplot2", "openxlsx"
)

missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
    stop(
        "Please install the missing package(s): ",
        paste(missing_packages, collapse = ", ")
    )
}

# MASS is used as MASS::mvrnorm() only, so that it does not mask dplyr::select.
suppressPackageStartupMessages({
    library(phyloseq)
    library(readxl)
    library(dplyr)
    library(tibble)
    library(tidyr)
    library(vegan)
    library(permute)
    library(ggplot2)
    library(openxlsx)
})

set.seed(seed)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(workbook_file)) {
    stop("Input workbook not found: ", workbook_file)
}

# =============================================================================
# 2. Import counts (Table S23) and metadata (Table S7)
# =============================================================================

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
table_s23 <- table_s23 %>%
    filter(!is.na(Taxon), trimws(as.character(Taxon)) != "")

nonempty_columns <- vapply(
    table_s23,
    function(x) any(!is.na(x) & trimws(as.character(x)) != ""),
    logical(1)
)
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

count_matrix <- vapply(
    count_df,
    function(x) suppressWarnings(as.numeric(as.character(x))),
    numeric(nrow(count_df))
)
count_matrix <- as.matrix(count_matrix)
rownames(count_matrix) <- taxon_ids
colnames(count_matrix) <- sample_ids

if (any(!is.finite(count_matrix)) || any(count_matrix < 0)) {
    stop("Table S23 contains nonnumeric, missing, infinite, or negative count values.")
}

# Parse participant, visit, and collection day from NID_VISIT_DAY.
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

# The parsed design fields are authoritative. Rename any same-named Table S7
# fields before joining so they can be checked explicitly.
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
check_against_parsed <- function(field) {
    s7_name <- paste0(field, "_TableS7")
    if (s7_name %in% names(metadata)) {
        mismatch <- !is.na(metadata[[s7_name]]) &
            as.character(metadata[[s7_name]]) != as.character(metadata[[field]])
        if (any(mismatch)) {
            stop("Parsed ", field, " disagrees with Table S7 for at least one sample.")
        }
    }
}
invisible(lapply(c("NID", "PID", "VISITCODE", "DAY"), check_against_parsed))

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

ps16 <- phyloseq(
    otu_table(count_matrix, taxa_are_rows = TRUE),
    sample_data(metadata)
)

message(
    "Imported ", ntaxa(ps16), " genera across ", nsamples(ps16),
    " retained samples from Table S23."
)

# =============================================================================
# 3. Metadata preparation
# =============================================================================

sample_metadata_tbl <- function(ps_object) {
    meta <- data.frame(
        sample_data(ps_object),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    ids <- rownames(meta)
    names(meta) <- make.unique(names(meta), sep = "__dup")
    if ("SampleID" %in% names(meta)) {
        names(meta)[names(meta) == "SampleID"] <- "SampleID_metadata"
    }
    bind_cols(tibble(SampleID = ids), as_tibble(meta, .name_repair = "minimal"))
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

# =============================================================================
# 4. Relative abundance per sample
# =============================================================================

genus_counts <- as(otu_table(ps16), "matrix")
if (taxa_are_rows(ps16)) {
    genus_counts <- t(genus_counts)
}

sample_abund <- genus_counts[meta16$SampleID, , drop = FALSE]
sample_abund <- sweep(sample_abund, 1, rowSums(sample_abund), "/")

# =============================================================================
# 5. HF vs LF crossover dataset: one mean taxonomic profile per participant
#    and diet period (equal weight per period, whatever the number of samples)
# =============================================================================

meta_days <- meta16 %>%
    filter(!is.na(Diet)) %>%
    group_by(PID) %>%
    filter(
        n_distinct(Diet) == 2,
        n_distinct(Period) == 2
    ) %>%
    ungroup()

day_abund <- sample_abund[meta_days$SampleID, , drop = FALSE]
profile_key <- paste(meta_days$PID, meta_days$Diet, sep = "_")

profile_sums <- rowsum(day_abund, group = profile_key)
profile_n <- as.vector(
    table(factor(profile_key, levels = rownames(profile_sums)))
)
names(profile_n) <- rownames(profile_sums)

period_mean <- profile_sums / profile_n

meta_hf_lf <- meta_days %>%
    mutate(ProfileID = paste(PID, Diet, sep = "_")) %>%
    distinct(ProfileID, PID, Diet, Period, Sequence) %>%
    as.data.frame()

meta_hf_lf <- meta_hf_lf[match(rownames(period_mean), meta_hf_lf$ProfileID), ]
rownames(meta_hf_lf) <- meta_hf_lf$ProfileID
meta_hf_lf$n_samples <- profile_n[meta_hf_lf$ProfileID]
meta_hf_lf$Diet <- factor(meta_hf_lf$Diet, levels = c("HF", "LF"))

stopifnot(
    all(rownames(period_mean) == meta_hf_lf$ProfileID),
    nrow(meta_hf_lf) == 2 * nlevels(droplevels(meta_hf_lf$PID))
)

cat(
    "\nProfiles analysed:", nrow(meta_hf_lf),
    "| participants:", nlevels(droplevels(meta_hf_lf$PID)),
    "| samples per profile (min-max):",
    min(meta_hf_lf$n_samples), "-", max(meta_hf_lf$n_samples), "\n"
)

write.csv(
    meta_hf_lf,
    file.path(output_dir, "power_analysis_profile_metadata.csv"),
    row.names = FALSE
)

# =============================================================================
# 6. Bray-Curtis distance and observed PERMANOVA
# =============================================================================

dist_bc <- vegdist(period_mean, method = "bray")

# Permutations restricted within participant
perm_cross <- how(nperm = nperm_obs)
setBlocks(perm_cross) <- meta_hf_lf$PID

obs_fit <- adonis2(
    dist_bc ~ Diet + Period + Sequence,
    data = meta_hf_lf,
    permutations = perm_cross,
    by = "margin"
)

# =============================================================================
# 7. PCoA and variance explained by number of components
# =============================================================================

pcoa <- cmdscale(
    dist_bc,
    k = nrow(meta_hf_lf) - 1,
    eig = TRUE
)

keep <- pcoa$eig[1:ncol(pcoa$points)] > 0

Y_all <- pcoa$points[, keep, drop = FALSE]
colnames(Y_all) <- paste0("PC", seq_len(ncol(Y_all)))

# The simulation uses the positive axes
ev_all <- pcoa$eig
n_axes <- ncol(Y_all)
ev_use <- ev_all[seq_len(n_axes)]

den_pos <- sum(ev_all[ev_all > 0])
den_all <- sum(ev_all)

var_explained <- data.frame(
    Components       = seq_len(n_axes),
    Eigenvalue       = ev_use,
    Pct_variance     = 100 * ev_use / den_pos,
    Cum_pct_variance = 100 * cumsum(ev_use) / den_pos,
    Pct_of_total     = 100 * ev_use / den_all,
    Cum_pct_of_total = 100 * cumsum(ev_use) / den_all
)

write.xlsx(
    list(All_components = var_explained),
    file.path(output_dir, "PCoA_Variance_Explained.xlsx"),
    overwrite = TRUE
)

# =============================================================================
# 8. Model design (shared by all axis sets)
# =============================================================================

X <- model.matrix(~ Diet + Period + Sequence, data = meta_hf_lf)

diet_cols <- grep("^Diet", colnames(X))

# Part of the Diet column not explained by the intercept, Period and Sequence:
# its sum of squares is the marginal Diet SS.
x_diet_r <- lm.fit(X[, -diet_cols, drop = FALSE], X[, diet_cols])$residuals

pid_idx <- as.integer(factor(meta_hf_lf$PID))
n_part  <- max(pid_idx)
rows_by <- split(seq_len(nrow(meta_hf_lf)), pid_idx)
stopifnot(all(lengths(rows_by) == 2))
i1 <- vapply(rows_by, `[`, integer(1), 1)
i2 <- vapply(rows_by, `[`, integer(1), 2)

# Force positive semi-definiteness (Sigma_b is a difference of estimates)
make_psd <- function(S) {
    e <- eigen((S + t(S)) / 2, symmetric = TRUE)
    e$vectors %*% diag(pmax(e$values, 0), nrow = length(e$values)) %*% t(e$vectors)
}

# =============================================================================
# 9. Multivariate model for a given number of PCoA axes
# =============================================================================

build_model <- function(k) {

    Yk <- Y_all[, seq_len(k), drop = FALSE]

    fit_k <- lm.fit(x = X, y = Yk)
    B <- fit_k$coefficients
    Residuals <- Yk - X %*% B

    # Diet signal: centred, residualised on the other model terms
    b_diet <- as.vector(B[diet_cols, ])
    Y_diet <- outer(as.vector(x_diet_r), b_diet)

    # Fixed (non-Diet) part of the mean structure
    B_noDiet <- B
    B_noDiet[diet_cols, ] <- 0
    Y_base <- X %*% B_noDiet

    # Variance components: between and within participant
    #   d_i = r_i1 - r_i2     -> Var(d) = 2 * Sigma_w
    #   m_i = (r_i1 + r_i2)/2 -> Var(m) = Sigma_b + Sigma_w / 2
    # Degrees of freedom: n_participants - 2 for each (two fixed parameters each).
    D <- Residuals[i1, , drop = FALSE] - Residuals[i2, , drop = FALSE]
    M <- (Residuals[i1, , drop = FALSE] + Residuals[i2, , drop = FALSE]) / 2

    Sigma_w <- make_psd(crossprod(D) / (2 * (n_part - 2)))
    Sigma_b <- make_psd(crossprod(M) / (n_part - 2) - Sigma_w / 2)

    list(
        k       = k,
        Y_base  = Y_base,
        Y_diet  = Y_diet,
        ss_diet = sum(Y_diet^2),
        Sigma_b = Sigma_b,
        Sigma_w = Sigma_w
    )
}

# =============================================================================
# 10. Monte Carlo power function
# =============================================================================
# true_r2 is the Diet R2 of the simulated SIGNAL (population effect). Power is
# reported against this true R2 only.

distance_power <- function(
        model,
        true_r2,
        n_sim = 5000,
        nperm = 9999,
        alpha = 0.05) {

    perm_scheme <- how(nperm = nperm)
    setBlocks(perm_scheme) <- meta_hf_lf$PID

    k <- model$k
    p_val <- rep(NA_real_, n_sim)

    for (i in seq_len(n_sim)) {

        # participant-level noise (shared by the two periods of a participant)
        U <- MASS::mvrnorm(n_part, mu = rep(0, k), Sigma = model$Sigma_b)
        # within-participant noise (one draw per profile)
        W <- MASS::mvrnorm(nrow(meta_hf_lf), mu = rep(0, k), Sigma = model$Sigma_w)
        E <- U[pid_idx, , drop = FALSE] + W

        # centred total SS of the signal-free data
        Y0      <- model$Y_base + E
        ss_base <- sum(scale(Y0, scale = FALSE)^2)

        scale_factor <- sqrt(true_r2 * ss_base / ((1 - true_r2) * model$ss_diet))

        Y_sim    <- Y0 + scale_factor * model$Y_diet
        sim_dist <- dist(Y_sim)

        fit_sim <- tryCatch(
            adonis2(
                sim_dist ~ Diet + Period + Sequence,
                data = meta_hf_lf,
                permutations = perm_scheme,
                by = "margin"
            ),
            error = function(e) NULL
        )

        if (!is.null(fit_sim)) {
            p_val[i] <- fit_sim["Diet", "Pr(>F)"]
        }
    }

    ok    <- !is.na(p_val)
    power <- mean(p_val[ok] < alpha)

    data.frame(
        True_R2 = true_r2,
        Power   = power,
        MC_SE   = sqrt(power * (1 - power) / sum(ok)),
        N_valid = sum(ok)
    )
}

# =============================================================================
# 11. Run simulation: 20 axes and all positive axes
# =============================================================================
# The first grid value (0) is the size check: the rejection rate should be
# close to 0.05.

axis_sets <- c(
    "First 20 axes"     = min(20, n_axes),
    "All positive axes" = n_axes
)

# Reset the seed so that the simulation does not depend on how many random
# numbers the observed PERMANOVA consumed.
set.seed(seed)

power_grid <- do.call(
    rbind,
    lapply(names(axis_sets), function(set_name) {

        model <- build_model(axis_sets[[set_name]])

        res <- do.call(
            rbind,
            lapply(true_r2_grid, function(r2) {
                distance_power(model, r2, n_sim = n_sim_grid, nperm = nperm_grid)
            })
        )

        cbind(Axes = set_name, N_axes = model$k, res)
    })
)

print(power_grid, row.names = FALSE)

cat("\nSize check (true R2 = 0):\n")
print(power_grid[power_grid$True_R2 == 0, c("Axes", "Power")], row.names = FALSE)

# ---- Minimum detectable effect ----------------------------------------------
# Smallest true R2 reaching 80% power (linear interpolation on the grid).
summary_by_axes <- do.call(
    rbind,
    lapply(names(axis_sets), function(set_name) {

        g <- power_grid[power_grid$Axes == set_name, ]

        data.frame(
            Axes = set_name,
            Size_check_rejection_rate    = g$Power[g$True_R2 == 0],
            Min_detectable_true_R2_80pct = approx(g$Power, g$True_R2, xout = 0.80, ties = "ordered")$y
        )
    })
)

print(summary_by_axes, row.names = FALSE)

cat(
    "\nIf Min_detectable_true_R2_80pct is NA, 80% power is not reached within the",
    "grid (true R2 up to", max(true_r2_grid), ").\n"
)

# =============================================================================
# 12. Plot
# =============================================================================

p <- ggplot(power_grid, aes(100 * True_R2, Power, colour = Axes, fill = Axes)) +
    geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey50") +
    geom_hline(yintercept = 0.80, linetype = "dashed", colour = "grey40") +
    geom_ribbon(
        aes(ymin = pmax(0, Power - 1.96 * MC_SE),
            ymax = pmin(1, Power + 1.96 * MC_SE)),
        alpha = 0.15, colour = NA
    ) +
    geom_line() +
    geom_point(size = 2) +
    scale_y_continuous(limits = c(0, 1)) +
    theme_classic(base_size = 14) +
    theme(legend.position = "bottom") +
    labs(
        title = "Distance-based Monte Carlo Power Analysis",
        subtitle = "HF vs LF crossover PERMANOVA, Bray-Curtis on participant-period means",
        x = expression("True Diet " * R^2 * " of the simulated effect (%)"),
        y = "Power"
    )

print(p)

ggsave(
    file.path(output_dir, "PERMANOVA_DistanceBased_Power.png"),
    p, width = 7.5, height = 5.5, dpi = 300
)

# =============================================================================
# 13. Export results and session information
# =============================================================================

write.xlsx(
    list(
        Power_grid      = power_grid,
        Summary_by_axes = summary_by_axes
    ),
    file = file.path(output_dir, "PERMANOVA_Power_Simulation_Results.xlsx"),
    overwrite = TRUE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "sessionInfo.txt")
)
