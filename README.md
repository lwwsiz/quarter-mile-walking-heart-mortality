# Reproducible survey analyses

This code archive reconstructs the prespecified five-year heart-disease mortality analyses from the public-use 2001–2014 NHIS and NHANES files linked to the 2019 National Death Index. It includes the survey-weighted standardized risk differences and the separate walking-question prediction comparison.

Individual-level source files, intermediate records, personal paths, model checkpoints and logs are not included. Obtain public-use inputs directly from the CDC and run locally. The two surveys share a mortality source and can contain overlapping participants.

## Software

The original computation used Python 3.12.10, numpy 2.5.2 and pandas 3.0.5, plus R 4.6.1 with survey 4.5, jsonlite 2.0.0 and digest 0.6.39. R packages splines, parallel and stats are part of R. Install these dependencies in a local environment; the scripts do not install packages. The R package survey also imports minqa, numDeriv, mitools and Rcpp; a standard CRAN installation of survey resolves these dependencies. For example, run Rscript -e "install.packages(c('survey','jsonlite','digest'), repos='https://cloud.r-project.org')" in a suitable R environment. The original R 4.6.1 run displayed a startup notice that its survey 4.5 binary was built under R 4.6.2.

## Public input files

Public sources:

- [NHANES survey data and documentation](https://wwwn.cdc.gov/nchs/nhanes/)
- [NHIS survey data and documentation](https://archive.cdc.gov/www_cdc_gov/nchs/nhis/1997-2018.htm)
- [CDC 2019 public-use linked mortality files](https://www.cdc.gov/nchs/linked-data/mortality-files/); the 2019 public-use release is also indexed at https://data.cdc.gov/National-Center-for-Health-Statistics/Public-Use-Linked-Mortality-Files/r9nv-zxge

Use two local input roots, called ORIGINAL and EXTRA below. They must be outside this repository. Filenames are case-sensitive on some systems. CDC NHANES downloads may use an uppercase .XPT extension; on case-sensitive systems save or rename each file with the exact lowercase .xpt extension shown below, preserving the uppercase component and suffix. A suffix B, C, D, E, F, G or H corresponds respectively to the NHANES cycles beginning in 2001, 2003, 2005, 2007, 2009, 2011 and 2013.

For each NHANES cycle, ORIGINAL contains a directory named nhanes_START_END with:

- DEMO_SUFFIX.xpt, MCQ_SUFFIX.xpt, PFQ_SUFFIX.xpt, WHQ_SUFFIX.xpt, SMQ_SUFFIX.xpt and DIQ_SUFFIX.xpt from the CDC survey files;
- NHANES_START_END_MORT_2019_PUBLIC.dat from the CDC mortality linkage.

The CDC survey-file pattern is https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/START/DataFiles/COMPONENT_SUFFIX.XPT . The mortality-file pattern is https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_START_END_MORT_2019_PUBLIC.dat .

For each NHIS year from 2001 through 2014, ORIGINAL contains a directory nhis_YEAR with samadult.sas, samadult.zip (or unpacked samadult.dat), and NHIS_YEAR_MORT_2019_PUBLIC.dat. For 2004 also include personsx.sas, personsx.zip, househld.sas and househld.zip in that year's ORIGINAL directory. The CDC dataset and program-code patterns are respectively https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NHIS/YEAR/NAME.zip and https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Program_Code/NHIS/YEAR/NAME.sas ; some releases instead provide unpacked files under a subdirectory. Mortality files follow https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHIS_YEAR_MORT_2019_PUBLIC.dat .

EXTRA contains HUQ_SUFFIX.xpt and BPQ_SUFFIX.xpt for each of the seven NHANES cycles. It also contains nhis_YEAR/personsx.sas and nhis_YEAR/personsx.zip (or the corresponding unpacked personsx.dat) for every NHIS year. The 2004 personsx files may be copied to both relevant input directories; this does not require downloading the same public file twice.

## Execution

Create a new empty WORK directory outside the repository. Run the phases in order, substituting local paths for the placeholders. Use a Python environment containing the packages above and pass an Rscript executable available on the machine.

    python run.py --phase prepare --original ORIGINAL --extra EXTRA --work WORK
    python run.py --phase association --work WORK --rscript Rscript
    python run.py --phase prediction --work WORK --rscript Rscript --workers 4

Alternatively, use --phase all with the same input and Rscript arguments. Preparation refuses a nonempty work directory; association refuses to overwrite completed association files. Prediction keeps identity-checked checkpoints and requires the same script, input and frozen specification for continuation. Work files include person-level data and must not be uploaded. Do not copy WORK into this repository.

## Scientific and computational definitions

The primary analysis retains people aged at least 60 with a valid answer to the one-quarter-mile walking item and an eligible five-year outcome. The diabetes indicator uses the reported history of being told by a physician. NHIS uses FLWALK; NHANES uses PFQ060B in 2001–2002 and PFQ061B in later cycles. NHANES PFQ055/PFQ054 skip patterns are not recoded as answers to the distance item. Heart-disease death is UCOD_LEADING = 001; known other-cause deaths remain competing events and unknown five-year cause is excluded. NHIS uses quarters and NHANES interview-based months, including the 20-quarter or 60-month boundary.

NHIS uses SA_WGT_NEW/14 with design-period-specific strata and PSU; NHANES uses WTINT2YR/7 with cycle-nested strata and PSU. The original regression adjusts for age, sex, smoking, coronary heart disease or myocardial infarction, and stroke, then uses the weighted covariate distribution for standardization. The survey bootstrap uses 500 replicates and seed 20261204.

The prediction extension uses the common complete population with valid walking and stair responses. M1 adds stair difficulty to the prespecified baseline; M3 adds both stair and walking difficulty. NHIS uses five folds grouped by design period, stratum and PSU; NHANES applies the locked NHIS coefficients without refitting. The paired M3-minus-M1 Brier-score difference and supporting measures use 1,000 stratified PSU bootstrap replicates. Fold, NHIS-bootstrap and NHANES-bootstrap seeds are 20261204, 20261205 and 20261206. NHANES uncertainty is conditional on the locked NHIS model.

The public linkage may perturb some follow-up times or causes, and exact NHANES interview dates are not available. Full inclusion and timing rules are implemented in the code.

## Frozen aggregate checks

The following rounded values identify the prior analysis and are checks, not inputs:

| Survey | Diabetes status | Model-complete n / heart deaths | Standardized risk difference, percentage points (95% CI) |
|---|---|---:|---:|
| NHIS | Yes | 18,991 / 1,195 | 3.67 (2.85, 4.49) |
| NHIS | No | 81,876 / 3,145 | 2.49 (2.14, 2.84) |
| NHANES | Yes | 1,932 / 70 | 3.09 (0.55, 5.63) |
| NHANES | No | 8,117 / 265 | 1.95 (1.02, 2.89) |

The prediction common domains were NHIS 18,024 / 1,142 heart deaths and NHANES 1,841 / 65. The frozen paired Brier differences were −0.00002864 (−0.00010334, 0.00004607) and −0.00004088 (−0.00021252, 0.00013076), respectively. These values do not replace reconstruction from public inputs.

## Code map

- src/input_readers.py: public fixed-width and survey-file readers and shared encodings.
- src/prepare_primary.py: original walking-response domain, linkage and design rows.
- src/prepare_common.py: additional variables and the common prediction domain.
- src/association.R: weighted standardization and 500-replicate confidence intervals.
- src/prediction.R: survey-grouped validation, fixed model application and 1,000-replicate intervals.
- run.py: local orchestration and input hash checks.


