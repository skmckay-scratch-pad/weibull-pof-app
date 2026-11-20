# Weibull PoF: Infrastructure Probability of Failure

An R Shiny app for assessing infrastructure probability of failure (PoF) with two-parameter Weibull curves.

## Tabs

1. **Weibull Explorer.** Adjust the shape (β) and scale (η) with linked sliders and numeric boxes, and see the cumulative PoF curve, F(t) = 1 − exp[−(t/η)^β], on an interactive plotly chart. It includes:
   - a reference line at t = η (63.2% PoF)
   - a PoF and reliability readout at a time you choose
   - B10 life and mean life
   - an x-axis that scales automatically or that you set by hand
2. **Surrogate Age Analysis.** Pick an asset group from the surrogate-age workbook. The app:
   - fits β and η by **median-rank regression**: Bernard's ranks (i − 0.3)/(n + 0.4) across the condition grades, with a regression of ln(−ln(1 − F)) on ln(t)
   - reports β, η, R² and B10 life, plus a fit table and a Weibull probability plot
   - projects each grade forward 0 to 50 years (years added to the surrogate age) and plots
     - **unconditional PoF**, F(t + Δ)
     - **conditional PoF**, [F(t + Δ) − F(t)] / [1 − F(t)]
   - shows a heatmap you can toggle between the two, and lets you download the projections as a CSV
3. **Sensitivity Analysis.** Placeholder for future work.

## Data

`data/SurrogateAgeDemo.xlsx` holds surrogate ages in years by asset group (rows) and condition grade (columns), from **A** (best) to **CF** (worst). You can upload a different workbook with the same layout from the sidebar of the Surrogate Age Analysis tab.

## Running the app

```r
install.packages(c("shiny", "bslib", "plotly", "readxl", "DT"))
shiny::runApp()   # from the repository root
```

## Structure

```
app.R                    # UI and server
R/weibull_functions.R    # Weibull CDF, quantiles, conditional PoF, median-rank regression, data reader
data/SurrogateAgeDemo.xlsx
```
