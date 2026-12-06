# 2026C_FusariumGreenhouse

Susceptibility of celery and parsley cultivars to *Fusarium oxysporum* f. sp. *apii*
(isolate KX31) under greenhouse conditions. Data from Ferreira Junior et al. 2024,
*Plant Disease*.

## Document to render

**`Preliminary-results.qmd`** is the project report. It renders to HTML on its own: it
needs only `references.bib` and the figures in `results/figures/`, which are in the
repository. The `.qmd` files listed below as working files are individual drafts and
are not meant to be rendered.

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
  04_multivariate.R          correlations, PCA and LDA (teacher's request)
  05_figures.R               key figures of scripts 01-04 -> results/figures/
  06_mortality.R             mortality: Fisher's exact test per variety
  Dataclean.R                raw -> data/fusarium.Rdata (object F1), used by the Quarto files
  GLMM_paper_analysis.R      Simon's GLMM analysis, fixed so it runs on this repo
  GLMM_original_Simon_2024-04-11.R   Simon's script as received (reference only, does not run as is)
results/                     tables and figures from GLMM_paper_analysis.R
results/figures/             figures from 05_figures.R
Preliminary-results.qmd      the report to render (uses references.bib and results/figures/)
QuartoLAj_revised.qmd        Lajanda's analysis, revised: Treatment x Variety ANOVA with assumption checks
Project_proposal.qmd         project proposal (earlier task)
QuartoLAj.qmd, QuartoMalea.qmd, QuartoMarta.qmd, QuartoRiley.qmd
                             individual working files (drafts, not part of the report)
```

**Final assessment only:** all analyses use the final assessment. The
intermediate height (`height_middle`, 41 days after inoculation) is kept in the
raw file but dropped by both cleaning scripts.

## Which dataset each analysis uses

All analyses start from the same raw file. There are two cleaning routes:

| Analysis | Reads | Made from raw by |
|---|---|---|
| `scripts/02_ttest_celery.R` to `scripts/06_mortality.R` | `data/clean/Foa4_gh_clean.csv` | `scripts/01_clean_data.R` (renames columns, fixes one plant position, drops `height_middle`, adds `dead`) |
| `QuartoLAj_revised.qmd`, `QuartoLAj.qmd`, `QuartoMalea.qmd`, `QuartoMarta.qmd`, Riley's qmd | `data/fusarium.Rdata` (object `F1`) | `scripts/Dataclean.R` (keeps original column names, drops `height_middle` and `Rate_discoloration`) |
| `scripts/GLMM_paper_analysis.R` | `data/raw/Foa4_gh_data.csv` directly | nothing (the script prepares the data itself) |

The measurements are identical in both routes; only column names and the
columns kept differ.

## How to run

Open `2026C_FusariumGreenhouse.Rproj` in RStudio (so paths start at the project
folder), restart R (Session > Restart R), then run in this order:

1. `scripts/01_clean_data.R` and `scripts/Dataclean.R` (create the derived data)
2. any analysis script (`02` to `06`, `GLMM_paper_analysis.R`) or Quarto file

`GLMM_paper_analysis.R` needs: tidyverse, ggh4x, glmmTMB, DHARMa, ggResidpanel,
emmeans, multcomp, ggpubr, writexl, ggthemes. Scripts 01-06 need only base R and MASS.

## Teacher's feedback

The qmd script describing your project knits without errors. Well done!

The data are apropriate. You will not have an article to follow, but in your proposal the workflow is well described. 

I want you also to look for the correlation of all the dependent variables and to try a multivariate analysis to see which varibles discriminate better. There are not too many variables but I think it is interesting that you learn this technique. 
