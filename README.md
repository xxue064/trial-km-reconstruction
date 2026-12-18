# Regenerating overall survival curves in R

This script draws the trial curves for Panel A of KEYNOTE-177 and MAVERICC. It starts with approximate individual patient data (IPD) exported from the [IPDfromKM R Shiny app](https://biostatistics.mdanderson.org/shinyapps/IPDfromKM/). Each run writes a standalone PNG and a CSV in the current working directory's `outputs/` folder. Repeated runs add a version suffix. The script does not assemble the other manuscript panels.

## Quick start

Tested with R 4.3.3 and survival 3.5-8. If needed, run `install.packages("survival")` in R.

In RStudio, open `run_figures.R`, click **Source**, then run one line in the console. The demo uses 160 simulated observations and requires no input files. Each trial command prompts you to select that trial's reconstructed IPD export.

```r
main("--demo")
main(c("KEYNOTE177", file.choose()))
main(c("MAVERICC", file.choose()))
```

From a terminal in the script folder, use one of these commands with your own file path.

```sh
Rscript run_figures.R --demo
Rscript run_figures.R KEYNOTE177 "path/to/KEYNOTE177_2022_Shiny_IPD.csv"
Rscript run_figures.R MAVERICC "path/to/MAVERICC_Shiny_IPD.csv"
```

## Reconstruct approximate IPD

1. Obtain the published overall survival figure from [KEYNOTE-177, Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9533375/) or [MAVERICC, Figure 1B](https://pubmed.ncbi.nlm.nih.gov/30224341/). Source images and reconstructed records are excluded from this repository.
2. In IPDfromKM (version 1.2.6.0 used here), calibrate months and survival from 0 to 100%. Trace each arm separately, following the steps of the curve. Combine the extracted coordinates using the app's example format with survival in percent. Keep the arm order shown below.
3. Enter the published numbers at risk and event settings below. Reconstruct both arms and check the fitted curves against the digitized points. Export the combined reconstructed IPD as a CSV with the header `Survival time,Status,Treatment group`. Use months, status 1 for death or 0 for censoring, and treatment codes 1 and 2.
4. Choose the matching trial command above. The script checks the column order, follow-up range, event codes and arm sizes. Verify arm order manually, especially for MAVERICC where the sizes are equal.

### KEYNOTE-177

Calibrate 0 to 60 months. Use chemotherapy as group 1 and pembrolizumab as group 2. Enter 78 and 62 deaths, respectively.

```text
Months       0   4   8  12  16  20  24  28  32  36  40  44  48  52  56  60
Group 1    154 137 121 110  99  95  88  85  79  71  53  36  18  11   3   0
Group 2    153 134 123 119 112 107 104 101  97  92  70  48  28  16   4   0
```

### MAVERICC

Calibrate 0 to 44 months. Use mFOLFOX6 plus bevacizumab as group 1 and FOLFIRI plus bevacizumab as group 2. Leave both total event fields blank.

```text
Months       0   4   8  12  16  20  24  28  32  36  40  44
Group 1    188 176 162 142 107  77  52  29  17   9   3   0
Group 2    188 180 158 140 115  79  53  24  15   9   1   0
```

## Reading the results

The R script fits Kaplan–Meier curves with `survival::survfit` and shades pointwise 95% confidence intervals on the log scale. Each trial's hazard ratio and corresponding 95% confidence interval come from its original publication. The demo omits the hazard ratio.

The CSV reports survival and confidence limits in percent at axis ticks and six-month intervals. A blank estimate indicates that no one remained at risk or that the limit was undefined. Risk counts include observations ending at the specified time. Estimates include events at that time.

Manual digitization can change the reconstructed risk counts and events. Our Shiny runs yielded 77 and 61 deaths for KEYNOTE-177 and 95 and 72 for MAVERICC. The displayed risk tables use the reconstructed records. See [Liu et al. on IPDfromKM](https://doi.org/10.1186/s12874-021-01308-8) for the reconstruction method.
