# s3timulate-ama1

Code and analysis of S3timulate AMA1 amplicon sequencing data from the PRISM cohorts in Uganda.

This repository contains the pipeline used to combine and quality-control *Plasmodium falciparum* AMA1 haplotype calls (generated with [SeekDeep](https://github.com/bailey-lab/SeekDeep)), link them to cohort visit and entomological data, infer individual infections over time, and model how prior strain exposure and host factors relate to parasite density and body temperature.

## Visit and entomological metadata

The visit-level clinical data and entomological data used in this analysis are not stored in this repository. They have been previously published on ClinEpiDB and can be downloaded from there:

- **PRISM Cohort:** visit and entomological data are available at ClinEpiDB: https://clinepidb.org/ce/app/workspace/analyses/DS_0ad509829e/new/details
- **PRISM2 Cohort:** visit and entomological data are available at ClinEpiDB: https://clinepidb.org/ce/app/workspace/analyses/DS_51b40fe2e2/new/details

Several scripts expect these files to be in a `data/meta/` folder, and intermediate outputs are written to a `results/` folder. Create both folders before running the code.

## Repository structure

```
s3timulate-ama1/
├── code/        R and Python scripts for data preparation, QC, imputation and modeling
├── data/        Study participant IDs and SeekDeep sequencing outputs, place visit and entomological data here under subfolder `meta`.
├── figs/        Main-text and supplemental figures (PDF and JPG)
├── notebooks/   Jupyter notebooks for sequencing processing, EIR, infection inference and plotting
├── params/      Reference files used for protein translation and sequence distances
├── LICENSE
└── README.md
```

### `code/`

| File | Description |
|---|---|
| `dataPrep.R` | Combines visit data from PRISM1, the PRISM Nagongera cohort and PRISM2 into one harmonized visit-level table, restricted to S3timulate participants. |
| `QC.py` | Python library of quality-control functions for haplotype sequencing data, imported by the notebooks. |
| `inferMissingData.R` | Imputes haplotype data for parasite-positive visits that were not successfully sequenced. |
| `modelS3timulate.R` | Main statistical analysis from AMA1 data.|
| `popcharacteristics.R` | Describes the study population: per-participant age range, follow-up time, symptomatic and asymptomatic parasitemic visits, and cumulative EIR, summarized by site. Compares clone counts between DBS and whole-blood samples and produces descriptive figures (EIR by site and age, temperature and parasite density by age, episodes per year). |

### `data/`

| Path | Description |
|---|---|
| `IDs_in_S3timulate.csv` | Participant IDs included in the S3timulate study. |
| `seq/exp1/`, `seq/JH025/`, `seq/Jessica_previous/`, `seq/S3A001/`, `seq/S3A004/` | SeekDeep outputs and metadata for the samples for each sequencing run. |
| `seq/combined_seekDeep_2024-05-24.tsv` | Haplotype calls from all sequencing runs, combined and harmonized (output of `CombineSeekDeep.ipynb`). |
| `seq/combined_nocalls_2024-05-24.tsv` | Samples from all runs that failed or had no haplotype calls. |
| `seq/validated_seekdeep_2024-05-24.tsv` | Haplotype calls after QC filtering (output of `hapValidation_workflow.ipynb`). |

### `notebooks/`

| Notebook | Description |
|---|---|
| `CombineSeekDeep.ipynb` | Standardizes the SeekDeep outputs from each sequencing run and writes the combined haplotype, no-call and attempted-sequencing tables in `data/seq/`. |
| `hapValidation_workflow.ipynb` | Haplotype QC pipeline using `code/QC.py`. |
| `CompareSequencing.ipynb` | Compares haplotype calls for samples sequenced more than once. |
| `successSequencing.ipynb` | Calculates the proportion of each participant's parasite-positive and symptomatic visits that were successfully sequenced. |
| `CalculateEIR.ipynb` | Estimates the entomological inoculation rate (EIR) per household and per site (Jinja, Kanungu, Tororo) from mosquito collection data. |
| `inferInfections.ipynb` | Infers unique infections from AMA1 sequenced data. |
| `Timelines.ipynb` | Plots infection timelines for individual participants. |

### `params/`

| File | Description |
|---|---|
| `ama1_protein.gb` | GenBank record of the AMA1 reference protein, used to translate haplotypes and define the AMA1, C1 and C1L regions. |
| `blosum80.txt` | BLOSUM80 substitution matrix, used to calculate amino-acid distances between haplotypes. |

## Analysis workflow

The steps run roughly in this order:

1. **Combine sequencing runs:** `notebooks/CombineSeekDeep.ipynb`
2. **QC and validate haplotypes:** `notebooks/hapValidation_workflow.ipynb` (uses `code/QC.py`)
3. **Compare & deduplicate sequences w/ multiple samples:** `notebooks/CompareSequencing.ipynb`
3. **Prepare visit metadata:** `code/dataPrep.R` (requires the ClinEpiDB data in `data/meta/`)
4. **Calculate EIR:** `notebooks/CalculateEIR.ipynb`
5. **Impute missing sequencing data:** `code/inferMissingData.R`
6. **Infer infections:** `notebooks/inferInfections.ipynb`
7. **Model outcomes:** `code/modelS3timulate.R`
8. **Descriptive analyses and figures:** `code/popcharacteristics.R`, `notebooks/successSequencing.ipynb`, `notebooks/Timelines.ipynb`

## Requirements

**R:** `tidyverse`, `lubridate`, `readstata13`, `lme4`, `ggpubr`, `VGAM`, `MASS`, `scales`, `colorspace`

**Python:** `pandas`, `numpy`, `matplotlib`, `scipy`, `jupyter`

Some scripts set the working directory to a local project path. Update this to the location of your clone before running.

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE).
