# Data

## raw/Foa4_gh_data.csv

Greenhouse experiment, 208 plants: 4 varieties (celery C26, C42; parsley Curly,
Italian) x 2 treatments (Control, KX31-inoculated) x 26 plants, in 4 blocks
(6, 6, 6 and 8 plants per group). Identical to the file used for the 2024 paper
(`Paper data_ Sep23_Fusarium experiment evaluation.csv`).
MD5: `08d9345b0a8c213cd6975f0e5f2416c6`. Never edit this file; corrections are
made in code.

| Column | Meaning |
|---|---|
| TreatCode | treatment code T1-T8 (contains errors, see below; not used) |
| Rep (first) | plant number within its group, R1-R26 (header is "Rep " with a space) |
| PlantVar | crop_variety, e.g. Celery_C26 |
| Treatment | Control or KX31-inoculated |
| Block | greenhouse block 1-4 |
| Rep (second) | position of the plant in its block, 1-6 (1-8 in block 4); R reads it as `Rep.1` |
| height_middle | plant height at 41 days after inoculation (cm) |
| height_final | final plant height (cm) |
| Total_weight | total fresh weight (g) |
| Roots_weight | root fresh weight (g) |
| Perc_discoloration | vascular discoloration (%) |
| Rate_discoloration | discoloration score; 0 = died without symptoms, 1 = no symptoms (score 2 never used) |
| Plant, Variety | crop and variety |
| PlantVarTreat | crop_variety_treatment |

## Known errors in the raw file

Both are corrected (or avoided) in code, never in the file:

- **Position:** plant R26 of inoculated Italian parsley is at position 6 of
  block 4, already used by R24; position 8 is empty. `scripts/01_clean_data.R`
  sets it to 8.
- **TreatCode:** 8 cells carry the wrong code (C42 inoculated R13, R17 = T3
  instead of T2; Curly inoculated R10, R11, R13, R14, R15 = T4/T5/T6 instead of
  T3; Italian inoculated R10 = T5 instead of T4). No analysis uses TreatCode.

## Derived files

- `clean/Foa4_gh_clean.csv` (made by `scripts/01_clean_data.R`): clear column
  names with units, TreatCode/PlantVar/PlantVarTreat dropped, `height_middle`
  dropped (the group analyses the final assessment only), `dead` added
  (final height and weight both 0).
- `fusarium.Rdata` (made by `scripts/Dataclean.R`, not tracked by Git): object
  `F1` with the original column names, minus `height_middle` and
  `Rate_discoloration`.
