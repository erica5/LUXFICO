# LUXFICO CyTOF: 2500-cluster reanalysis
#
# Data: Zenodo https://doi.org/10.5281/zenodo.15828665 (currently private)
#   metadata_nid.csv            file_name, sample id, batch, visit
#   cluster_counts_2500_nid.csv clusters (rows) x samples (NID-VISIT, header) cell counts
#   cluster_freq_2500.csv       clustering_prop, cluster (overall cluster proportions)
#   median_expr_2500.csv        per-cluster median expression of 33 markers
#
# Analyses:
#   1. Per-sample cluster frequencies and cell counts per sample
#   2. Bray-Curtis PCoA and PERMANOVA of the five-level RE/HF/HW/LF/LW study
#      period, permuted within participant (NID) and adjusted for batch
#   3. Per-cluster binomial GLMM of study period versus RE, plus LF - HF
#      (random intercept for participant, adjusted for Sequence and batch),
#      BH-adjusted
#   4. Median-expression heatmap of the significant clusters
#
# Design information:
#   The study period is the metadata 'visit' (REF/HFD/HFW/LFD/LFW = RE/HF/HW/
#   LF/LW); ARM (H2L/L2H) comes from Table S7 of the supplementary workbook,
#   matched on NID.
#
# Analysis unit:
#   One cell-count profile (2500 clusters) per participant and visit.
#
# The four csv files are read from data_dir (local copy of the Zenodo record).
# Any file missing there is downloaded from Zenodo; while the record is private,
# set ZENODO_TOKEN (Zenodo personal access token) in the environment.

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(vegan)
  library(permute)
  library(lme4)
  library(ggplot2)
  library(ComplexHeatmap)
})

# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")

set.seed(20261130)

zenodo_record <- "15828665"
data_dir <- cytof_data_dir
output_dir <- file.path(output_root, "cytof_analysis")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

data_files <- c(
  metadata = "metadata_nid.csv",
  counts = "cluster_counts_2500_nid.csv",
  freq = "cluster_freq_2500.csv",
  median_expr = "median_expr_2500.csv"
)

period_levels <- c("RE", "HF", "HW", "LF", "LW")
baseline_period <- "RE"
min_cluster_total <- 50L   # clusters with fewer total cells are not modelled
min_samples_detected <- 5L # ...or detected in fewer samples
FDR_cutoff <- 0.05

# ---- Import from Zenodo -----------------------------------------------------

fetch_zenodo_file <- function(file_name) {
  dest <- file.path(data_dir, file_name)
  if (file.exists(dest)) return(dest)
  token <- Sys.getenv("ZENODO_TOKEN")
  headers <- if (nzchar(token)) c(Authorization = paste("Bearer", token)) else character()
  url <- sprintf("https://zenodo.org/records/%s/files/%s?download=1",
                 zenodo_record, file_name)
  status <- tryCatch(
    download.file(url, dest, mode = "wb", quiet = TRUE, headers = headers),
    error = function(e) stop("Download of ", file_name, " failed: ",
                             conditionMessage(e),
                             ". The record is private: set ZENODO_TOKEN or ",
                             "copy the file to ", data_dir, call. = FALSE)
  )
  if (status != 0L) stop("Download of ", file_name, " failed")
  dest
}
paths <- vapply(data_files, fetch_zenodo_file, character(1))

read_table <- function(path, ...) {
  read.csv(path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, ...)
}

# ---- Metadata ---------------------------------------------------------------

md <- read_table(paths[["metadata"]])
stopifnot(all(c("file_name", "sample id", "batch", "visit") %in% names(md)))
md <- md %>%
  rename(sample_id = `sample id`) %>%
  mutate(sample_id = trimws(sample_id),
         NID = sub("-[^-]+$", "", sample_id),
         visit = toupper(trimws(as.character(visit))),
         period = recode(visit, REF = "RE", HFD = "HF", HFW = "HW",
                         LFD = "LF", LFW = "LW", .default = NA_character_),
         batch = factor(batch))
if (anyDuplicated(md$sample_id)) stop("Duplicated sample id in metadata")
if (anyNA(md$period)) {
  stop("Unrecognised visit (expected REF, HFD, HFW, LFD, LFW): ",
       paste(unique(md$visit[is.na(md$period)]), collapse = ", "))
}
# sample id is NID-VISIT: check it agrees with the visit column
if (any(sub("^.*-", "", md$sample_id) != md$visit)) {
  stop("Visit in 'sample id' disagrees with the 'visit' column")
}

# Table S7 (one row per stool sample, NID_VISIT_DAY) supplies ARM, which is
# constant within participant. Collapse to one row per NID.
table_s7 <- read_excel(workbook_file, sheet = "Table S7", skip = 3,
                       .name_repair = "minimal") %>%
  as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)
names(table_s7)[1] <- "NID_VISIT_DAY"
s7_required <- c("NID_VISIT_DAY", "ARM")
if (!all(s7_required %in% names(table_s7))) {
  stop("Table S7 is missing: ", paste(setdiff(s7_required, names(table_s7)), collapse = ", "))
}
design <- table_s7 %>%
  filter(!is.na(NID_VISIT_DAY), nzchar(trimws(NID_VISIT_DAY))) %>%
  transmute(NID = sub("_.*$", "", trimws(as.character(NID_VISIT_DAY))),
            ARM = toupper(trimws(as.character(ARM)))) %>%
  distinct()
if (anyDuplicated(design$NID)) stop("Table S7 gives more than one ARM for a NID")
if (!all(design$ARM %in% c("H2L", "L2H"))) stop("Unexpected ARM in Table S7")

md <- md %>% left_join(design, by = "NID")
if (anyNA(md$ARM)) {
  stop("No Table S7 ARM for NID: ", paste(unique(md$NID[is.na(md$ARM)]), collapse = ", "))
}
md <- md %>%
  mutate(NID = factor(NID),
         ARM = factor(ARM, levels = c("L2H", "H2L")),
         period = factor(period, levels = period_levels))
md$period <- relevel(md$period, ref = baseline_period)
write.csv(md, file.path(output_dir, "sample_design.csv"), row.names = FALSE)
rownames(md) <- md$sample_id

# ---- Cluster counts (clusters in rows, samples in columns) ------------------

counts_raw <- read_table(paths[["counts"]])
# A leading column that is not a sample is the cluster identifier
if (!names(counts_raw)[1] %in% md$sample_id) {
  cluster_ids <- as.character(counts_raw[[1]])
  counts_raw <- counts_raw[, -1, drop = FALSE]
} else {
  cluster_ids <- as.character(seq_len(nrow(counts_raw)))
}
names(counts_raw) <- trimws(names(counts_raw))
counts <- as.matrix(counts_raw)
storage.mode(counts) <- "numeric"
dimnames(counts) <- list(cluster_ids, colnames(counts_raw))
if (anyDuplicated(rownames(counts))) stop("Duplicated cluster ids in counts")
if (anyNA(counts) || any(counts < 0)) stop("Missing or negative counts")
if (any(abs(counts - round(counts)) > 1e-6)) stop("Counts are not integers")
storage.mode(counts) <- "integer"

miss_md <- setdiff(colnames(counts), md$sample_id)
if (length(miss_md)) stop("Samples without metadata: ", paste(miss_md, collapse = ", "))
md <- md[colnames(counts), , drop = FALSE]
stopifnot(identical(rownames(md), colnames(counts)))
message("Clusters: ", nrow(counts), "; samples: ", ncol(counts),
        "; participants: ", nlevels(droplevels(md$NID)))

cells_per_sample <- tibble(sample_id = colnames(counts), total_cells = colSums(counts)) %>%
  left_join(md, by = "sample_id")
write.csv(cells_per_sample, file.path(output_dir, "cells_per_sample.csv"), row.names = FALSE)

p_cells <- ggplot(cells_per_sample, aes(sample_id, total_cells, fill = period)) +
  geom_col() +
  labs(x = NULL, y = "Cells", fill = "Period") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6))
ggsave(file.path(output_dir, "cells_per_sample.pdf"), p_cells, width = 10, height = 4)

# ---- Overall cluster proportions and median expression ----------------------

cluster_freq <- read_table(paths[["freq"]])
stopifnot(all(c("clustering_prop", "cluster") %in% names(cluster_freq)))
write.csv(cluster_freq, file.path(output_dir, "cluster_freq_overall.csv"), row.names = FALSE)

median_expr <- read_table(paths[["median_expr"]])
if (!is.numeric(median_expr[[1]])) {
  rownames(median_expr) <- median_expr[[1]]
  median_expr <- median_expr[, -1, drop = FALSE]
}
median_expr <- as.matrix(median_expr)
if (nrow(median_expr) != nrow(counts)) stop("median_expr rows != number of clusters")
if (is.null(rownames(median_expr)) || all(rownames(median_expr) == seq_len(nrow(median_expr)))) {
  rownames(median_expr) <- rownames(counts)
}
if (!all(rownames(counts) %in% rownames(median_expr))) {
  stop("Cluster ids differ between counts and median_expr")
}
median_expr <- median_expr[rownames(counts), , drop = FALSE]

# ---- Per-sample cluster frequencies -----------------------------------------

freq <- sweep(counts, 2, colSums(counts), "/")
write.csv(freq, file.path(output_dir, "cluster_frequency_by_sample.csv"))

# ---- Bray-Curtis PCoA and PERMANOVA -----------------------------------------

bray <- vegdist(t(freq), method = "bray")
pcoa <- cmdscale(bray, k = 2, eig = TRUE)
pv <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
pcoa_df <- data.frame(PCo1 = pcoa$points[, 1], PCo2 = pcoa$points[, 2], md)

p_pcoa <- ggplot(pcoa_df, aes(PCo1, PCo2, color = period, shape = ARM)) +
  geom_point(size = 3) +
  labs(x = paste0("PCo1: ", pv[1], "%"), y = paste0("PCo2: ", pv[2], "%"),
       title = "Bray-Curtis on cluster frequencies") +
  theme_classic()
ggsave(file.path(output_dir, "PCoA_bray.pdf"), p_pcoa, width = 7, height = 5)
write.csv(pcoa_df, file.path(output_dir, "PCoA_coordinates.csv"), row.names = FALSE)

# Study periods are permuted within participant (ARM is constant within NID,
# so only the period and batch terms are interpretable)
use_batch <- nlevels(droplevels(md$batch)) > 1

# PERMANOVA of period (marginal test) on a subset of samples. within = TRUE
# restricts permutations to within participant; adjust_batch = FALSE gives the
# unadjusted sensitivity model.
run_permanova <- function(keep, within = TRUE, adjust_batch = use_batch) {
  d <- droplevels(md[keep, , drop = FALSE])
  dm <- as.dist(as.matrix(bray)[keep, keep])
  rhs <- if (adjust_batch && nlevels(d$batch) > 1) "batch + period" else "period"
  ctrl <- if (within) how(nperm = 999, blocks = d$NID) else how(nperm = 999)
  set.seed(20261130)
  fit <- adonis2(as.formula(paste("dm ~", rhs)), data = d, by = "margin",
                 permutations = ctrl)
  out <- as.data.frame(fit)["period", , drop = FALSE]
  out$n_samples <- nrow(d)
  out$n_participants <- nlevels(d$NID)
  out$permutations <- 999L
  list(table = as.data.frame(fit), period = out)
}

all_samples <- rep(TRUE, nrow(md))
permanova_period <- run_permanova(all_samples)
print(permanova_period$table)
write.csv(permanova_period$table, file.path(output_dir, "PERMANOVA_period.csv"))

# Primary crossover contrast: LF versus HF only
permanova_hf_lf <- run_permanova(md$period %in% c("HF", "LF"))
print(permanova_hf_lf$table)
write.csv(permanova_hf_lf$table, file.path(output_dir, "PERMANOVA_HF_vs_LF.csv"))

# Sensitivity: omnibus without batch adjustment, and Period 1 only (first diet
# of each sequence, unpaired HF vs LF; removes any carryover)
permanova_nobatch <- run_permanova(all_samples, adjust_batch = FALSE)
period1 <- (md$ARM == "H2L" & md$period == "HF") | (md$ARM == "L2H" & md$period == "LF")
permanova_period1 <- if (sum(period1) > 3 && length(unique(md$period[period1])) == 2) {
  run_permanova(period1, within = FALSE)
} else NULL
write.csv(rbind(cbind(model = "omnibus_no_batch", permanova_nobatch$period),
                if (!is.null(permanova_period1)) cbind(model = "period1_HF_vs_LF", permanova_period1$period)),
          file.path(output_dir, "PERMANOVA_sensitivity.csv"), row.names = FALSE)

disp <- betadisper(bray, md$period)
write.csv(as.data.frame(anova(disp)), file.path(output_dir, "betadisper_period.csv"))

# ---- Per-cluster binomial GLMM ----------------------------------------------

totals <- colSums(counts)
keep <- rowSums(counts) >= min_cluster_total & rowSums(counts > 0) >= min_samples_detected
message("Clusters modelled: ", sum(keep), " of ", nrow(counts))

glmm_formula <- if (use_batch) {
  cbind(y, total - y) ~ period + ARM + batch + (1 | NID)
} else {
  cbind(y, total - y) ~ period + ARM + (1 | NID)
}

fit_cluster <- function(cl) {
  d <- data.frame(y = as.numeric(counts[cl, ]), total = as.numeric(totals), md)
  fit <- tryCatch(
    suppressMessages(suppressWarnings(
      glmer(glmm_formula, data = d, family = binomial,
            control = glmerControl(optimizer = "bobyqa"))
    )),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  cf <- coef(summary(fit))
  cf <- cf[grepl("^period", rownames(cf)), , drop = FALSE]
  out <- tibble(cluster = cl,
                contrast = paste0(sub("^period", "", rownames(cf)), " vs ", baseline_period),
                logOR = cf[, "Estimate"], se = cf[, "Std. Error"], pval = cf[, "Pr(>|z|)"])
  # LF - HF (primary crossover contrast) from the same fit
  if (all(c("periodLF", "periodHF") %in% rownames(cf))) {
    k <- setNames(rep(0, nrow(cf)), rownames(cf))
    k[c("periodLF", "periodHF")] <- c(1, -1)
    V <- as.matrix(vcov(fit))[rownames(cf), rownames(cf)]
    est <- sum(k * cf[, "Estimate"])
    se <- sqrt(drop(t(k) %*% V %*% k))
    out <- bind_rows(out, tibble(cluster = cl, contrast = "LF vs HF", logOR = est,
                                 se = se, pval = 2 * pnorm(-abs(est / se))))
  }
  out
}

glmm <- bind_rows(lapply(rownames(counts)[keep], fit_cluster)) %>%
  group_by(contrast) %>%
  mutate(adjp = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  arrange(adjp, pval)
write.csv(glmm, file.path(output_dir, "GLMM_period_contrasts.csv"), row.names = FALSE)
print(glmm %>% group_by(contrast) %>% summarise(n_sig = sum(adjp < FDR_cutoff, na.rm = TRUE)))

# ---- Heatmap of significant clusters (median expression) --------------------

sig_clusters <- unique(glmm$cluster[!is.na(glmm$adjp) & glmm$adjp < FDR_cutoff])
if (length(sig_clusters) >= 2) {
  hm_mat <- scale(median_expr[sig_clusters, , drop = FALSE])
  pdf(file.path(output_dir, "Heatmap_significant_clusters.pdf"), width = 9,
      height = max(4, 0.15 * length(sig_clusters) + 2))
  draw(Heatmap(hm_mat, name = "z-score", show_row_names = length(sig_clusters) <= 80,
               column_names_gp = grid::gpar(fontsize = 8),
               row_names_gp = grid::gpar(fontsize = 6)))
  dev.off()
} else {
  message("Fewer than 2 clusters pass FDR < ", FDR_cutoff, "; heatmap skipped")
}

# ---- Frequency by visit for the top clusters --------------------------------

top_clusters <- head(unique(glmm$cluster), 12)
if (length(top_clusters)) {
  top_df <- as.data.frame(t(freq[top_clusters, , drop = FALSE]) * 100) %>%
    rownames_to_column("sample_id") %>%
    pivot_longer(-sample_id, names_to = "cluster", values_to = "percent") %>%
    left_join(md, by = "sample_id")
  p_top <- ggplot(top_df, aes(period, percent, group = NID)) +
    geom_line(color = "grey70") +
    geom_point(aes(color = period), size = 1.5) +
    facet_wrap(~cluster, scales = "free_y") +
    labs(x = NULL, y = "% of cells", color = "Period") +
    theme_classic()
  ggsave(file.path(output_dir, "Top_clusters_by_period.pdf"), p_top, width = 10, height = 8)
}

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
