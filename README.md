# Weibull PoF: Infrastructure Probability of Failure

An R Shiny app for assessing infrastructure probability of failure (PoF) with two-parameter Weibull curves.

**Live app:** https://skmckay-scratch-pad.github.io/weibull-pof-app/ (runs entirely in your browser via [Shinylive](https://posit-dev.github.io/r-shinylive/); the first load downloads R and packages, so allow a little time)

## Tabs

0. **Home.** The app's purpose, a guide to each tab, a **comparison with prior USACE models** (the best-fit β and η from the expert data for every asset group alongside the prior USACE parameters, with R² and the % differences), and relevant resources: citations with links to bundled PDF copies (in `reports/`) and to official sources where they exist.
1. **Weibull Explorer.** Adjust the shape (β) and scale (η) with linked sliders and numeric boxes, and see the cumulative PoF curve, F(t) = 1 − exp[−(t/η)^β], on an interactive plotly chart. It includes:
   - a reference line at t = η (63.2% PoF)
   - a PoF and reliability readout at a time you choose
   - B10 life
   - an x-axis that scales automatically or that you set by hand
2. **Expert Elicitation.** Pick an asset group from the expert-elicitation data (experts' PoF estimates at several times). The app:
   - fits β and η by **nonlinear least squares on the PoF scale**, starting from a Weibull-plot regression (0 and 1 estimates are used as-is), and reports R² on the PoF scale
   - plots the best-fit curve with each expert's estimates, plus an optional 10th–90th percentile PoF band
   - brackets parameter uncertainty with up to **200 resampling iterations** (fixed seed). Each iteration drops 1–2 experts at random, then a random share of the remaining points (20% by default), and refits.
   - reports the 10th, 50th and 90th percentiles of β and η, with a β–η scatter and histograms of the iterations
   - compares the results with the **prior USACE Weibull model**: the prior values appear under the β and η boxes, as a dashed curve on the fit plot, as a marker on the β–η scatter and as lines on the histograms
   - lets you download the iteration results as a CSV

   On the Expert Elicitation, Surrogate Age and Sensitivity tabs, an **asset group card** shows the group's ID, the prior USACE Weibull parameters, its asset types, and an expandable list of examples. The asset group drop-downs are labeled "ID · name" and sorted by ID.

   The Surrogate Age and Sensitivity tabs use the same fits and resampling settings (computed once for each group and reused).
3. **Surrogate Age Analysis.** Pick an asset group from the expert-elicitation data and a parameter source: the best fit, the prior USACE model, or the 10th, 50th or 90th percentile from tab 2.
   - **D-** is the age at which that curve reaches a chosen PoF (default 63.2%, so D- = η).
   - **F-** is the age at a higher PoF (default 99%).
   - A table links each condition grade to its surrogate age using fixed relationships:

     | Grade | Surrogate age |
     |---|---|
     | A … C | 3/12 … 9/12 × D- |
     | C-, D+, D | 13/16, 14/16, 15/16 × D- |
     | D- | anchor 1 |
     | F+, F | D- + ⅓ or ⅔ of (F- − D-) |
     | F- | anchor 2 |
     | CF | F- + ⅓ (F- − D-) |

   - Each grade is projected 0 to 50 years ahead, showing **unconditional PoF** F(t + Δ) and **conditional PoF** [F(t + Δ) − F(t)] / [1 − F(t)], with a heatmap that toggles between the two and a CSV download.
4. **Sensitivity Analysis.** A one-at-a-time sensitivity analysis of **conditional PoF** for an asset group you select, with its own choice of baseline parameters and D-/F- levels.
   - β is swept across its **minimum–maximum** range from the tab 2 resampling (or its 10th–90th percentile range) in 41 steps plus the baseline, with η at baseline. η is then swept the same way, with β at baseline.
   - Surrogate ages stay fixed at their baseline values.
   - The baseline can also be the prior USACE model, and a note shows whether the prior β and η fall inside the swept ranges.
   - Results cover six separate windows (1, 3, 5, 10, 20 and 50 years):
     - an **All windows** grid of range charts
     - one sub-tab per window, with a range chart by grade, response curves and a summary table
   - Download all results as a CSV.

## Data

`data/ExpertElicitation.csv` holds expert PoF estimates for 31 asset groups (6 experts × 5 times each), with the columns `Asset.Group`, `Expert`, `Time.years` and `Value` (PoF from 0 to 1). You can upload a replacement with the same columns on the Expert Elicitation tab.


`data/AssetGroupDescriptions.csv` describes each asset group with the columns `Asset.Group`, `ID`, `Weibull.Shape` and `Weibull.Scale` (the prior USACE model), `Asset.Type` and `Example`. A few typos in the examples were corrected (for example "Anchroages" → "Anchorages" and "Hosting" → "Hoisting"). You can upload a replacement on the Expert Elicitation tab.

## Deployment (GitHub Pages)

`.github/workflows/deploy-shinylive.yml` runs on every push to `main`:
1. It copies `app.R`, `R/` and `data/` into a staging folder, so the reports aren't part of the browser download.
2. It exports that folder with `shinylive::export()`.
3. It publishes the result to GitHub Pages.

One-time setup: **Settings → Pages → Build and deployment → Source: GitHub Actions**.

Everything in the live app, including the code and the bundled data, can be downloaded by anyone with the link.

## Running the app locally

```r
install.packages(c("shiny", "bslib", "plotly", "DT"))
shiny::runApp()   # from the repository root
```

## Structure

```
app.R                    # UI and server
R/weibull_functions.R    # Weibull CDF, quantiles, conditional PoF, condition-to-age rules,
                         # PoF projection, sensitivity sweep and summary,
                         # NLS fit and resampling for expert elicitation
data/ExpertElicitation.csv
data/AssetGroupDescriptions.csv
reports/                 # PDF copies of the reports cited on the Home tab
.github/workflows/deploy-shinylive.yml
```
