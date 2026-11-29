# 2026C_FusariumGreenhouse

Susceptibility of celery and parsley cultivars to *Fusarium oxysporum* f. sp. *apii*
(isolate KX31) under greenhouse conditions. Data from Ferreira Junior et al. 2024,
*Plant Disease*.

## Group

| Group member                | GitHub user name |
|-----------------------------|------------------|
| Tarciso Almeida Ferreira Jr | `ferreirajuni0r` |
| Lajanda Blake               | `lajb-rasta`     |
| Marta Hernández             | `martaherndez`   |
| Riley White                 | `qt3-1415`       |
| Malea Hilschert             | `mhilsch`        |

## Repository map

```
data/
  raw/Foa4_gh_data.csv       the ONLY raw data file, exactly as published. Never edit it.
  clean/Foa4_gh_clean.csv    made by scripts/01_clean_data.R (tracked)
  fusarium.Rdata             made by scripts/Dataclean.R (NOT tracked: run the script to create it)
  README.md                  column dictionary and known errors in the raw file
scripts/
  01_clean_data.R            raw -> data/clean/Foa4_gh_clean.csv
  02_ttest_celery.R          t-test, celery C26 vs C42
  03_anova_crops.R           one-way ANOVA, celery vs Curly vs Italian
  Dataclean.R                raw -> data/fusarium.Rdata (object F1), used by the Quarto files
  GLMM_paper_analysis.R      Simon's GLMM analysis, fixed so it runs on this repo
  GLMM_original_Simon_2024-04-11.R   Simon's script as received (reference only, does not run as is)
results/                     tables and figures written by the scripts
Project_proposal.qmd, Final_Document.qmd, Quarto<Name>.qmd   reports
```

## Which dataset each analysis uses

All analyses start from the same raw file. There are two cleaning routes:

| Analysis | Reads | Made from raw by |
|---|---|---|
| `scripts/02_ttest_celery.R`, `scripts/03_anova_crops.R` | `data/clean/Foa4_gh_clean.csv` | `scripts/01_clean_data.R` (renames columns, fixes one plant position, adds `dead`) |
| `QuartoLAj.qmd`, `QuartoMalea.qmd`, `QuartoMarta.qmd`, Riley's qmd | `data/fusarium.Rdata` (object `F1`) | `scripts/Dataclean.R` (keeps original column names, drops `height_middle` and `Rate_discoloration`) |
| `scripts/GLMM_paper_analysis.R` | `data/raw/Foa4_gh_data.csv` directly | nothing (the script prepares the data itself) |

The measurements are identical in both routes; only column names and the
columns kept differ.

## How to run

Open `2026C_FusariumGreenhouse.Rproj` in RStudio (so paths start at the project
folder), then run in this order:

1. `scripts/01_clean_data.R` and `scripts/Dataclean.R` (create the derived data)
2. any analysis script or Quarto file

## Teacher's feedback

The qmd script describing your project knits without errors. Well done!

The data are apropriate. You will not have an article to follow, but in your proposal the workflow is well described. 

I want you also to look for the correlation of all the dependent variables and to try a multivariate analysis to see which varibles discriminate better. There are not too many variables but I think it is interesting that you learn this technique. 
