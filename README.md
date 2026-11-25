# Weibull PoF: Infrastructure Probability of Failure

An R Shiny app for assessing infrastructure probability of failure (PoF) with two-parameter Weibull curves.

## Tabs

1. **Weibull Explorer.** Adjust the shape (β) and scale (η) with linked sliders and numeric boxes, and see the cumulative PoF curve, F(t) = 1 − exp[−(t/η)^β], on an interactive plotly chart. It includes:
   - a reference line at t = η (63.2% PoF)
   - a PoF and reliability readout at a time you choose
   - B10 life
   - an x-axis that scales automatically or that you set by hand
2. **Expert Elicitation.** Pick an asset group from the expert-elicitation data (experts' PoF estimates at several times). The app:
   - fits β and η by **nonlinear least squares on the PoF scale**, starting from a Weibull-plot regression (0 and 1 estimates are used as-is), and reports R² on the PoF scale
   - plots the best-fit curve with each expert's estimates, plus an optional 10th–90th percentile PoF band
   - brackets parameter uncertainty with up to **500 resampling iterations** (fixed seed). Each iteration drops 1–2 experts at random, then a random share of the remaining points (20% by default), and refits.
   - reports the 10th, 50th and 90th percentiles of β and η, with a β–η scatter and histograms of the iterations
   - lets you download the iteration results as a CSV
3. **Surrogate Age Analysis.** Pick an asset group from the surrogate-age workbook. The app:
   - fits β and η by **median-rank regression**: Bernard's ranks (i − 0.3)/(n + 0.4) across the condition grades, with a regression of ln(−ln(1 − F)) on ln(t)
   - reports β, η, R² and B10 life, plus a fit table and a Weibull probability plot
   - projects each grade forward 0 to 50 years (years added to the surrogate age) and plots
     - **unconditional PoF**, F(t + Δ)
     - **conditional PoF**, [F(t + Δ) − F(t)] / [1 − F(t)]
   - shows a heatmap you can toggle between the two, and lets you download the projections as a CSV
4. **Sensitivity Analysis.** A one-at-a-time sensitivity analysis of **conditional PoF** for an asset group you select (separate from the Surrogate Age tab). The baseline uses the median-rank β and η for that group.
   - **Shape run:** β × (1 + p) for p = −20% to +20% in 1% steps, with η at baseline.
   - **Scale run:** η × (1 + p) over the same range, with β at baseline.
   - Each condition grade is evaluated at its surrogate age for six separate windows: 1, 3, 5, 10, 20 and 50 years.
   - **All windows** grid: compact range charts for all six windows.
   - **Per-window sub-tabs:**
     - a range chart by grade (min–max bars for each run, markers at −20%, +20% and baseline)
     - response curves (PoF against % change) for β and η
     - a summary table
   - Download all results as a CSV.

## Data

`data/ExpertElicitation.csv` holds expert PoF estimates with the columns `Asset.Group`, `Expert`, `Time.years` and `Value` (PoF from 0 to 1). You can upload a replacement with the same columns on the Expert Elicitation tab.

`data/SurrogateAgeDemo.xlsx` holds surrogate ages in years by asset group (rows) and condition grade (columns), from **A** (best) to **CF** (worst). You can upload a different workbook with the same layout from the sidebar of the Surrogate Age Analysis tab.

## Running the app

```r
install.packages(c("shiny", "bslib", "plotly", "readxl", "DT"))
shiny::runApp()   # from the repository root
```

## Structure

```
app.R                    # UI and server
R/weibull_functions.R    # Weibull CDF, quantiles, conditional PoF, median-rank regression,
                         # data readers, sensitivity run and summary,
                         # NLS fit and resampling for expert elicitation
data/SurrogateAgeDemo.xlsx
data/ExpertElicitation.csv
```
