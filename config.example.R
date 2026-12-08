# =============================================================================
# LUXFICO analysis settings  --  COPY THIS FILE TO  config.R  AND EDIT THE PATHS
# =============================================================================
# Every analysis script reads its file locations from config.R. config.R holds
# your local paths and is NOT committed to git (it is listed in .gitignore);
# this template (config.example.R) is the committed version.
#
#   1. Copy this file:   config.example.R  ->  config.R
#   2. Edit the paths below (only item 1 is required for most scripts)
#   3. Run each script from the folder that contains config.R
#      (e.g. open the folder as an RStudio project, or setwd() to it)

# -----------------------------------------------------------------------------
# 1. REQUIRED -- the supplementary tables workbook
# -----------------------------------------------------------------------------
# Excel file with the supplementary tables (S1, S3, S4, S6-S12, S20-S23, ...).
# Download it from [ADD LINK / DOI HERE] and give its full path.
workbook_file <- "PATH/TO/Grant_LUXFICO_SupplementaryTables.xlsx"

# -----------------------------------------------------------------------------
# 2. Output folder (created if missing)
# -----------------------------------------------------------------------------
# All results are written below this folder, one sub-folder per script.
# Default: an "R_output" folder next to the workbook.
output_root <- file.path(dirname(workbook_file), "R_output")

# -----------------------------------------------------------------------------
# 3. Script 01 (16S) only -- distance matrices
# -----------------------------------------------------------------------------
# Folder containing dist_bray.csv, dist_unifrac.csv and dist_wunifrac.csv.
distance_matrix_dir <- "PATH/TO/distance_matrices"

# -----------------------------------------------------------------------------
# 4. Script 07 (CyTOF) only -- Zenodo files
# -----------------------------------------------------------------------------
# Folder where the CyTOF files from Zenodo (record 15828665) are stored/downloaded.
cytof_data_dir <- "PATH/TO/Cytof_zenodo"

# -----------------------------------------------------------------------------
# Sanity check (leave as is)
# -----------------------------------------------------------------------------
if (!file.exists(workbook_file)) {
  stop("workbook_file does not exist: ", workbook_file,
       "\nEdit the path in config.R (copy of config.example.R).")
}
