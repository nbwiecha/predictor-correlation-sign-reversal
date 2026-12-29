# Code for "Impact of predictor correlation on point estimate stability and sign reversal"

R code for the simulations (Tables 1 and 2, Figures 1 and 2), the NHANES 2001–2002 example (Figures 4 and 5), and Figure 3.

Figure 3 plots the odds ratios that Lin et al. published (JAMA Psychiatry, 2025, Figure 1B). The correlations reported for the prenatal lead example come from restricted data and are not reproduced here.

## Requirements

R (R Foundation for Statistical Computing, Vienna, Austria) with these packages:
- `mvtnorm`
- `data.table`
- `ggplot2`
- `car`
- `haven`
- `tidyverse`

Tested with R 4.6.0 on Windows. `run_all.R` saves the versions it used in `output/sessionInfo.txt`.

## NHANES data

Download these NHANES 2001–2002 data files from CDC and put them in a folder named `nhanes_2001` inside this folder:

- [`TELO_B.xpt`](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/TELO_B.xpt) (telomere length)
- [`L28POC_B.xpt`](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/L28POC_B.xpt) (persistent organic pollutants)
- [`BMX_B.xpt`](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/BMX_B.xpt) (body measures)
- [`DEMO_B.xpt`](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/DEMO_B.xpt) (demographics)
- [`L06_B.xpt`](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/L06_B.xpt) (cotinine)
- [`L25_B.xpt`](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/L25_B.xpt) (complete blood count)

`00_nhanes_data.R` builds the analysis data set from them. It follows Mitro et al. (Environ Health Perspect, 2016) and Gibson et al. (Environ Health, 2019).

## Running

From this folder:

```
Rscript run_all.R
```

All results are written to `output/`, which takes about 25 minutes in total. The simulations use fixed seeds, so they reproduce the numbers in the paper exactly.

| Script | Produces |
|---|---|
| `00_nhanes_data.R` | NHANES analysis data |
| `01_two_predictor_sims.R` | Table 1 (`table1.csv`), the Table 2 percentages (`error_patterns.csv`) and the Figure 1 results |
| `02_multi_predictor_sims.R` | Figure 2 results, linear regression |
| `03_logistic_sims.R` | Figure 2 results, logistic regression |
| `04_nhanes_example.R` | NHANES estimates and correlations |
| `05_figures.R` | `figure1.png` to `figure5.png` |
