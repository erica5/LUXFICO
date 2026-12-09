# LUXFICO analysis scripts

R scripts for the LUXFICO human crossover study (Luxembourgish Fiber Cohort, [NCT04352231](https://clinicaltrials.gov/study/NCT04352231)): 16S and
metagenomic analyses, CAZyme/sulfatase profiles, stool and serum/plasma markers,
mouse and culture experiments, CyTOF, and PERMANOVA power analysis.

## Quick start

1. **Get the supplementary tables workbook** ([ADD LINK / DOI]) and save it
   anywhere on your computer.
2. **Create your settings file.** Copy `config.example.R` to `config.R` and edit
   the paths in it. This is the only place file locations are set:

   | Setting | Needed by | What to put |
   |---|---|---|
   | `workbook_file` | all scripts | full path to the supplementary tables workbook (Excel) |
   | `output_root` | all scripts | results folder (default: `R_output` next to the workbook) |
   | `distance_matrix_dir` | 01 | folder with `dist_bray.csv`, `dist_unifrac.csv`, `dist_wunifrac.csv` |
   | `cytof_data_dir` | 07 | folder for the CyTOF files from Zenodo ([record 15828665](https://doi.org/10.5281/zenodo.15828665))|

   `config.R` is listed in `.gitignore`, so your local paths are never committed.
3. **Run each script from this folder** (open the folder as an RStudio project,
   or `setwd()` to it). Each script stops with a clear message if `config.R` or
   the workbook cannot be found.

## Scripts and run order

| Script | Content |
|---|---|
| `01_16S.R` | 16S composition, alpha and beta diversity, crossover models |
| `02_metagenome_taxa.R` | metagenomic taxa, diversity, PERMANOVA, MaAsLin3 |
| `03_metagenome_cazy.R` | CAZyme and sulfatase (Cayman, SulfAtlas) profiles |
| `04_other_markers_BDL_sens.R` | stool, serum/plasma and metabolite markers; detection-limit sensitivity analyses; correlations and heatmaps |
| `05_mouse_experiment.R` | IL10 knockout gnotobiotic mouse experiment |
| `06_culture_transcriptome.R` | M. torques culture RNA-seq (DESeq2) |
| `07_cytof.R` | CyTOF immune profiles |
| `08_permanova_post_hoc_power.R` | Monte Carlo power analysis of the HF vs LF crossover PERMANOVA (16S) |

Run 02 before 04 (it reads the metagenomic outputs of script 02).

## Requirements

R >= 4.5. Main packages: dplyr, tidyr, purrr, stringr, tibble, readxl, ggplot2,
ggforce, ggrepel, lme4, lmerTest, emmeans, vegan, permute, GLMMadaptive, ordinal,
broom, flextable, officer, phyloseq, DESeq2, MaAsLin3, survival, ComplexHeatmap.
Install what each script lists at its top; `sessionInfo()` for the versions used is
written by script 06 and can be generated for the others.

## Statistical conventions (summary)

* Linear mixed models fitted by REML; p-values and 95% CIs with Satterthwaite
  degrees of freedom (`lmerTest`, `emmeans` with `lmer.df = "satterthwaite"`).
* Multiple comparisons: Benjamini-Hochberg within pre-defined families; the
  families and the number of tests per family are written to
  `R_output/other_markers/multiple_comparison_families.csv` by script 04.
* Below-detection values: substituted at the detection limit / sqrt(2) for figures,
  with censored-model, detected-only, substitution and two-part sensitivity analyses.

## Data availability

The supplementary tables are available at [ADD LINK / DOI]. CyTOF data are on Zenodo
([record 15828665](https://doi.org/10.5281/zenodo.15828665). 

## Citation and licence

[ADD CITATION]
