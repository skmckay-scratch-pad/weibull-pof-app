# Infrastructure Probability of Failure (PoF) - Weibull Curves
# ---------------------------------------------------------------------------
# Home                             - purpose, tab guide and relevant resources
# Tab 1: Weibull Explorer          - interactively explore a 2-parameter Weibull
# Tab 2: Expert Elicitation        - fit Weibull to expert PoF estimates (NLS) and
#                                    bracket parameter uncertainty by resampling
# Tab 3: Surrogate Age Analysis    - link condition grades to surrogate ages (D-/F-
#                                    anchors from the tab 2 curve) and project PoF
# Tab 4: Sensitivity Analysis      - one-at-a-time sensitivity of conditional PoF
#                                    to beta and eta over the tab 2 resampling range
# ---------------------------------------------------------------------------

library(shiny)
library(bslib)
library(plotly)
library(DT)

source(file.path("R", "weibull_functions.R"), local = TRUE)

default_ee_path   <- file.path("data", "ExpertElicitation.csv")
default_desc_path <- file.path("data", "AssetGroupDescriptions.csv")

# Repository and bundled reports (served from GitHub so they are not bundled
# into the browser-based Shinylive app)
repo_url    <- "https://github.com/skmckay-scratch-pad/weibull-pof-app"
report_link <- function(file) paste0(repo_url, "/raw/main/reports/", file)

resources <- list(
  list(cite = "Ayyub, B. M. 2000. <i>Methods for Expert-Opinion Elicitation of Probabilities and Consequences for Corps Facilities.</i> IWR Report 00-R-10. Alexandria, VA: US Army Corps of Engineers, Institute for Water Resources.",
       file = "Ayyub_2000_IWR_00-R-10.pdf", url = NULL, url_label = NULL),
  list(cite = "Ayyub, B. M. 2001. <i>A Practical Guide on Conducting Expert-Opinion Elicitation of Probabilities and Consequences for Corps Facilities.</i> IWR Report 01-R-01. Alexandria, VA: US Army Corps of Engineers, Institute for Water Resources.",
       file = "Ayyub_2001_IWR_01-R-01.pdf", url = NULL, url_label = NULL),
  list(cite = "Ayyub, B. M., A. N. Blair, and R. C. Patev. 2002. <i>Expert-Opinion Elicitation for the Risk Analysis of Design-Improvement Alternatives to the Lindy Claiborne Boggs Lock and Dam.</i> ERDC/ITL TR-02-2. Vicksburg, MS: US Army Engineer Research and Development Center.",
       file = "Ayyub_et_al_2002_ERDC-ITL_TR-02-2.pdf",
       url = "https://apps.dtic.mil/sti/pdfs/ADA411314.pdf", url_label = "DTIC"),
  list(cite = "Patev, R. C., D. L. Buccini, J. W. Bartek, and S. D. Foltz. 2013. <i>Improved Reliability Models for Mechanical and Electrical Components at Navigation Lock and Dam and Flood Risk Management Facilities.</i> ERDC/CERL TR-13-4. Champaign, IL: US Army Engineer Research and Development Center.",
       file = "Patev_et_al_2013_ERDC-CERL_TR-13-4.pdf",
       url = "https://apps.dtic.mil/sti/pdfs/ADA582967.pdf", url_label = "DTIC"),
  list(cite = "US Army Corps of Engineers. 2025. <i>Mechanical and Electrical Reliability Models for Major Rehabilitation Evaluation Reports.</i> Engineering and Construction Bulletin 2025-5, Rev. 1. Washington, DC: Headquarters, US Army Corps of Engineers (CECW-EC).",
       file = "USACE_2025_ECB_2025-5_Rev1.pdf",
       url = "https://www.wbdg.org/FFC/ARMYCOE/COEECB/ecb_2025_5_rev_1.pdf", url_label = "WBDG"),
  list(cite = "Schultz, M. T., G. Nikabou, and B. Bauer. 2026. <i>Estimating Component Probability of Failure at USACE Civil Works Facilities for Asset Management.</i> ERDC TR-26-4. Vicksburg, MS: US Army Engineer Research and Development Center.",
       file = "Schultz_et_al_2026_ERDC_TR-26-4.pdf",
       url = "https://dx.doi.org/10.21079/11681/50067", url_label = "doi:10.21079/11681/50067"),
  list(cite = "Schultz, M. T., G. Nikabou, K. F. Chambers, and B. M. Bauer. 2026. <i>Probability of Failure Models and Covariates for Components of a Miter Gate Operating System.</i> ERDC TR-26-24. Vicksburg, MS: US Army Engineer Research and Development Center.",
       file = "Schultz_et_al_2026_ERDC_TR-26-24.pdf", url = NULL, url_label = NULL)
)

# Card describing an asset group: ID, prior USACE Weibull, asset types, examples
group_card <- function(group, d) {
  if (is.null(d)) {
    return(card(card_header(strong(group)),
                p(class = "text-muted mb-0", "No description is available for this asset group.")))
  }
  types <- names(d$types)
  fmt_num <- function(x, digits) if (is.finite(x)) format(round(x, digits), nsmall = 0) else "n/a"
  card(
    card_header(
      class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
      strong(if (is.finite(d$id)) paste0(d$id, " \u00b7 ", group) else group),
      span(class = "small text-muted",
           HTML(sprintf("Prior USACE Weibull model: &beta; = %s, &eta; = %s yr",
                        fmt_num(d$prior_beta, 2), fmt_num(d$prior_eta, 1))))
    ),
    div(
      span(class = "me-2 fw-semibold", "Asset types:"),
      lapply(types, function(t) span(class = "badge rounded-pill text-bg-light border me-1 mb-1 fw-normal", t))
    ),
    accordion(
      open = FALSE,
      accordion_panel(
        "Show examples",
        tags$ul(class = "mb-0", lapply(types, function(t) {
          ex <- d$types[[t]]
          tags$li(strong(t), if (length(ex)) paste0(": ", paste(ex, collapse = ", ")) else "")
        }))
      )
    )
  )
}

resource_item <- function(r) {
  links <- list(tags$a(href = report_link(r$file), target = "_blank", rel = "noopener", "PDF"))
  if (!is.null(r$url)) {
    links <- c(links, list(" \u00b7 ",
                           tags$a(href = r$url, target = "_blank", rel = "noopener", r$url_label)))
  }
  tags$li(class = "mb-2", HTML(r$cite), " [", links, "]")
}

# Palette -------------------------------------------------------------------
# Ordinal blue ramp for condition grades (best = lighter, worst = darker)
grade_ramp   <- c("#86b6ef", "#5598e7", "#3987e5", "#256abf", "#1c5cab", "#104281", "#0d366b")
# Sequential blue ramp for heatmaps (near zero recedes toward the surface)
heat_ramp    <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
heat_scale   <- lapply(seq_along(heat_ramp), function(i) list((i - 1) / (length(heat_ramp) - 1), heat_ramp[i]))
curve_color  <- "#256abf"
accent_color <- "#d1495b"
ref_color    <- "#8a8a85"
base_color   <- "#3d3d3a"
band_color   <- "rgba(138, 138, 133, 0.22)"
prior_color  <- "#d95926"   # prior USACE model (dashed / x marker)
# Categorical palette for experts (fixed order; experts beyond 8 drawn in gray)
expert_palette <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
expert_colors  <- function(n) c(expert_palette, rep("#a3a39e", max(0, n - length(expert_palette))))[seq_len(n)]

# Sensitivity analysis settings
sens_windows <- c(1, 3, 5, 10, 20, 50)
param_colors <- c(beta = "#2a78d6", eta = "#eb6834")
param_labels <- c(beta = "Shape (\u03b2)", eta = "Scale (\u03b7)")
param_source_choices <- c("Best fit (all data)" = "best", "Prior USACE model" = "prior", "10th percentile" = "p10",
                          "50th percentile" = "p50", "90th percentile" = "p90")

grade_colors <- function(n) grDevices::colorRampPalette(grade_ramp)(n)

pct <- function(x, digits = 1) sprintf(paste0("%.", digits, "f%%"), 100 * x)

num_or <- function(v, default) if (is.null(v) || !is.finite(v)) default else v

# Linked slider + numeric input ---------------------------------------------
linked_input <- function(id, label, min, max, value, step) {
  tagList(
    sliderInput(paste0(id, "_slider"), label, min = min, max = max, value = value, step = step),
    numericInput(paste0(id, "_num"), NULL, min = min, max = max, value = value, step = step)
  )
}

link_inputs <- function(input, session, id, min, max, step) {
  s <- paste0(id, "_slider")
  n <- paste0(id, "_num")
  observeEvent(input[[s]], {
    v <- input[[n]]
    # Ignore slider events that are just the slider snapping to a typed value
    if (is.null(v) || !is.finite(v) || abs(input[[s]] - v) > step / 2 + 1e-9) {
      updateNumericInput(session, n, value = input[[s]])
    }
  }, ignoreInit = TRUE)
  observeEvent(input[[n]], {
    v <- input[[n]]
    if (is.null(v) || !is.finite(v)) return()
    v <- min(max(v, min), max)
    if (!isTRUE(all.equal(v, input[[s]]))) updateSliderInput(session, s, value = v)
  }, ignoreInit = TRUE)
  reactive({
    v <- input[[n]]
    if (is.null(v) || !is.finite(v)) v <- input[[s]]
    min(max(v, min), max)
  })
}

# UI ------------------------------------------------------------------------
ui <- page_navbar(
  title = "Weibull PoF",
  theme = bs_theme(version = 5, primary = curve_color),
  fillable = FALSE,

  # ---- Home ----
  nav_panel(
    "Home",
    div(
      class = "container-lg py-3",
      style = "max-width: 960px;",
      h2("Weibull Curves for Probability of Failure"),
      p(class = "lead",
        HTML(paste(
          "This app estimates and explores the probability of failure (PoF) of infrastructure components at",
          "US Army Corps of Engineers (USACE) Civil Works facilities using two-parameter Weibull models.",
          "It turns experts' estimates of cumulative PoF at several ages into a best-fit Weibull curve for",
          "each asset group, and resamples those estimates to show how uncertain the shape (&beta;) and",
          "scale (&eta;) parameters are. It then links Operational Condition Assessment (OCA) grades to",
          "surrogate ages, so an asset's current condition can be turned into a current and future PoF,",
          "and a sensitivity analysis shows how strongly those results depend on the Weibull parameters.",
          "Each analysis tab also describes the selected asset group: its ID, asset types, examples and the prior",
          "USACE Weibull model.",
          "Together, these tools support risk-informed asset management decisions where component failure",
          "data are scarce."
        ))),
      h4(class = "mt-4", "What each tab does"),
      tags$ul(
        tags$li(HTML("<b>Weibull Explorer:</b> adjust &beta; and &eta; interactively, see the cumulative PoF curve, and read off the PoF, reliability and B10 life at any age.")),
        tags$li(HTML("<b>Expert Elicitation:</b> for each asset group, fit a Weibull curve to the experts' PoF estimates by nonlinear least squares, report &beta;, &eta; and R<sup>2</sup>, resample up to 200 times (dropping experts and data points) to give the 10th, 50th and 90th percentiles of the parameters, and compare the results with the prior USACE Weibull model for the group.")),
        tags$li(HTML("<b>Surrogate Age Analysis:</b> set the D- and F- anchor ages as the ages at chosen PoF levels on the fitted, percentile or prior USACE curve, link every condition grade from A to CF to a surrogate age, and project unconditional and conditional PoF up to 50 years ahead.")),
        tags$li(HTML("<b>Sensitivity Analysis:</b> sweep &beta; and &eta; across the range found by resampling, and summarize how conditional PoF responds for each condition grade over windows of 1, 3, 5, 10, 20 and 50 years."))
      ),
      h4(class = "mt-4", "Comparison with prior USACE models"),
      p(HTML(paste(
        "The table compares the Weibull parameters fitted to the expert-elicitation data (the best fit to all",
        "estimates for each group, as on the Expert Elicitation tab) with the parameters of the prior USACE",
        "models from the asset group descriptions. &Delta;&beta; and &Delta;&eta; are the differences relative",
        "to the prior. With the bundled data, the scale parameter (&eta;, the characteristic life at which 63.2%",
        "of components have failed) agrees closely with the prior models for every group, typically within a few",
        "percent. The shape parameter (&beta;) differs much more, which means the experts expect failures to",
        "concentrate around the characteristic life either more sharply (higher &beta;) or more gradually",
        "(lower &beta;) than the prior models assume. Groups with a low R<sup>2</sup> have more disagreement among",
        "experts, so their fitted parameters, especially &beta;, are less certain."
      ))),
      DTOutput("home_compare"),
      h4(class = "mt-4", "Relevant resources"),
      tags$ul(lapply(resources, resource_item)),
      p(class = "text-muted small mt-3",
        "PDF links open copies of each report kept in the app's ",
        tags$a(href = repo_url, target = "_blank", rel = "noopener", "GitHub repository"),
        ". Other links go to the official source where one is available.")
    )
  ),

  # ---- Tab 1: Weibull Explorer ----
  nav_panel(
    "Weibull Explorer",
    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        h5("Parameters"),
        linked_input("beta", HTML("Shape (&beta;)"), min = 0.1, max = 10, value = 2, step = 0.05),
        linked_input("eta",  HTML("Scale (&eta;, years)"), min = 1, max = 400, value = 50, step = 1),
        hr(),
        h5("PoF readout"),
        numericInput("t_eval", "Time (years)", value = 25, min = 0, step = 1),
        hr(),
        h5("X-axis"),
        radioButtons("x_mode", NULL, c("Auto-scale" = "auto", "Manual" = "manual"), inline = TRUE),
        conditionalPanel(
          "input.x_mode == 'manual'",
          numericInput("x_max", "Maximum time (years)", value = 150, min = 1, step = 5)
        )
      ),
      layout_column_wrap(
        width = 1 / 3,
        value_box("PoF at selected time", textOutput("vb_pof")),
        value_box("Reliability at selected time", textOutput("vb_rel")),
        value_box("B10 life (years)", textOutput("vb_b10"))
      ),
      card(
        card_header("Cumulative probability of failure, F(t)"),
        plotlyOutput("explorer_plot", height = "480px"),
        card_footer(
          HTML("F(t) = 1 &minus; exp[&minus;(t / &eta;)<sup>&beta;</sup>]. ",
               "The dashed lines mark t = &eta;, where PoF is always 63.2%.")
        )
      )
    )
  ),

  # ---- Tab 2: Expert Elicitation ----
  nav_panel(
    "Expert Elicitation",
    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        fileInput("ee_file", "Expert elicitation data (.csv)", accept = ".csv",
                  placeholder = "ExpertElicitation.csv"),
        helpText("Optional. Leave blank to use the bundled data. ",
                 "Columns: Asset.Group, Expert, Time.years, Value (PoF, 0 to 1)."),
        fileInput("desc_file", "Asset group descriptions (.csv)", accept = ".csv",
                  placeholder = "AssetGroupDescriptions.csv"),
        helpText("Optional. Columns: Asset.Group, ID, Weibull.Shape, Weibull.Scale, Asset.Type, Example."),
        selectInput("ee_group", "Asset group", choices = NULL),
        hr(),
        h5("Resampling"),
        numericInput("ee_iter", "Iterations (max 200)", value = 200, min = 25, max = 200, step = 25),
        sliderInput("ee_drop_pct", "Share of remaining points dropped", min = 0, max = 40,
                    value = 20, step = 5, post = "%"),
        numericInput("ee_seed", "Random seed", value = 2026, step = 1),
        helpText("Each iteration drops 1 or 2 experts at random, then drops the share of ",
                 "remaining points above, and refits."),
        checkboxInput("ee_band", "Show 10th to 90th percentile PoF band", value = TRUE),
        hr(),
        downloadButton("ee_download", "Download iterations (CSV)")
      ),
      uiOutput("ee_group_card"),
      layout_column_wrap(
        width = 1 / 4,
        value_box(HTML("Shape (&beta;)"), textOutput("ee_beta"),
                  p(class = "small mb-0", textOutput("ee_beta_prior", inline = TRUE))),
        value_box(HTML("Scale (&eta;, years)"), textOutput("ee_eta"),
                  p(class = "small mb-0", textOutput("ee_eta_prior", inline = TRUE))),
        value_box(HTML("R<sup>2</sup> (PoF scale)"), textOutput("ee_r2")),
        value_box("Estimates used", textOutput("ee_n"))
      ),
      card(
        card_header("Best-fit Weibull curve and expert estimates"),
        plotlyOutput("ee_plot", height = "500px"),
        card_footer(HTML("Fit by nonlinear least squares on the PoF scale using all estimates for the group. ",
                         "Colored points and faint lines are individual experts; the shaded band is the ",
                         "10th to 90th percentile PoF across resampling iterations; the dashed orange line is ",
                         "the prior USACE Weibull model."))
      ),
      h4(class = "mt-3", "Parameter uncertainty from resampling"),
      layout_columns(
        col_widths = c(5, 7),
        card(
          card_header("Weibull parameter percentiles"),
          DTOutput("ee_pct_table"),
          card_footer(textOutput("ee_iter_note"))
        ),
        card(
          card_header(HTML("Iteration results: &beta; vs &eta;")),
          plotlyOutput("ee_scatter", height = "380px")
        )
      ),
      layout_column_wrap(
        width = 1 / 2,
        card(card_header(HTML("Distribution of shape (&beta;)")),
             plotlyOutput("ee_hist_beta", height = "320px")),
        card(card_header(HTML("Distribution of scale (&eta;)")),
             plotlyOutput("ee_hist_eta", height = "320px"))
      )
    )
  ),

  # ---- Tab 3: Surrogate Age Analysis ----
  nav_panel(
    "Surrogate Age Analysis",
    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        selectInput("sa_group", "Asset group", choices = NULL),
        radioButtons("sa_src", "Weibull parameters (from Expert Elicitation)",
                     choices = param_source_choices, selected = "best"),
        numericInput("sa_pd", "D- PoF level (%)", value = 63.2, min = 0.1, max = 99.9, step = 0.1),
        numericInput("sa_pf", "F- PoF level (%)", value = 99, min = 0.1, max = 99.99, step = 0.1),
        helpText("D- and F- are the ages at which the selected Weibull curve reaches these PoF levels. ",
                 "Percentile parameters use the resampling settings on the Expert Elicitation tab. ",
                 "The prior USACE model comes from the asset group descriptions."),
        hr(),
        sliderInput("sa_years", "Years added to surrogate age", min = 0, max = 50, value = c(0, 50), step = 1),
        downloadButton("sa_download", "Download projections (CSV)")
      ),
      uiOutput("sa_group_card"),
      layout_column_wrap(
        width = 1 / 4,
        value_box(HTML("Shape (&beta;)"), textOutput("sa_beta")),
        value_box(HTML("Scale (&eta;, years)"), textOutput("sa_eta")),
        value_box("D- age (years)", textOutput("sa_dminus")),
        value_box("F- age (years)", textOutput("sa_fminus"))
      ),
      card(
        card_header("Condition grade to surrogate age"),
        DTOutput("sa_cond_table"),
        card_footer(HTML("A to C rise by 1/12 of D- per grade; C- to D rise by 1/16 of D-; ",
                         "F+ and F split D- to F- into thirds; CF adds one more third beyond F-."))
      ),
      layout_column_wrap(
        width = 1 / 2,
        card(
          card_header("Unconditional PoF, F(t + years)"),
          plotlyOutput("sa_uncond_plot", height = "440px")
        ),
        card(
          card_header("Conditional PoF, failure within the added years given survival to t"),
          plotlyOutput("sa_cond_plot", height = "440px")
        )
      ),
      card(
        card_header(
          class = "d-flex justify-content-between align-items-center",
          "PoF heatmap by condition grade",
          radioButtons("sa_heat_type", NULL, inline = TRUE,
                       c("Unconditional" = "pof_unconditional", "Conditional" = "pof_conditional"))
        ),
        plotlyOutput("sa_heatmap", height = "460px")
      )
    )
  ),

  # ---- Tab 4: Sensitivity Analysis ----
  nav_panel(
    "Sensitivity Analysis",
    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        selectInput("sens_group", "Asset group", choices = NULL),
        radioButtons("sens_src", "Baseline Weibull parameters",
                     choices = param_source_choices, selected = "best"),
        numericInput("sens_pd", "D- PoF level (%)", value = 63.2, min = 0.1, max = 99.9, step = 0.1),
        numericInput("sens_pf", "F- PoF level (%)", value = 99, min = 0.1, max = 99.99, step = 0.1),
        radioButtons("sens_range", "Sweep range (from Expert Elicitation resampling)",
                     choices = c("Minimum to maximum" = "minmax", "10th to 90th percentile" = "p1090"),
                     selected = "minmax"),
        helpText(HTML("Each run sweeps one parameter across the range in 41 even steps (plus the baseline) ",
                      "while holding the other at baseline. Surrogate ages stay fixed at their baseline values.")),
        checkboxInput("sens_log", "Log scale for PoF axis on range charts", value = FALSE),
        hr(),
        downloadButton("sens_download", "Download all results (CSV)")
      ),
      uiOutput("sens_group_card"),
      layout_column_wrap(
        width = 1 / 4,
        value_box(HTML("Baseline shape (&beta;)"), textOutput("sens_beta")),
        value_box(HTML("Baseline scale (&eta;, years)"), textOutput("sens_eta")),
        value_box(HTML("&beta; sweep range"), textOutput("sens_beta_rng")),
        value_box(HTML("&eta; sweep range (years)"), textOutput("sens_eta_rng"))
      ),
      uiOutput("sens_prior_note"),
      do.call(navset_card_tab, c(
        list(id = "sens_tabs"),
        list(nav_panel(
          "All windows",
          do.call(layout_column_wrap, c(
            list(width = 1 / 3),
            lapply(sens_windows, function(w) {
              card(card_header(sprintf("%d-year window", w)),
                   plotlyOutput(paste0("sens_grid_", w), height = "430px"))
            })
          )),
          p(class = "text-muted small",
            HTML("Blue bars: shape (&beta;) run. Orange bars: scale (&eta;) run. ",
                 "Open circle = low end of sweep, filled circle = high end, dark diamond = baseline. ",
                 "Each panel has its own PoF axis."))
        )),
        lapply(sens_windows, function(w) {
          nav_panel(
            sprintf("%d yr", w),
            card(
              card_header(sprintf("Range of conditional PoF within %d year%s, by condition grade",
                                  w, if (w == 1) "" else "s")),
              plotlyOutput(paste0("sens_range_", w), height = "560px"),
              card_footer(HTML("Bars span the minimum to maximum conditional PoF across each sweep. ",
                               "Open circle = low end of sweep, filled circle = high end, diamond = baseline."))
            ),
            layout_column_wrap(
              width = 1 / 2,
              card(card_header(HTML("Response to shape (&beta;)")),
                   plotlyOutput(paste0("sens_resp_beta_", w), height = "420px")),
              card(card_header(HTML("Response to scale (&eta;)")),
                   plotlyOutput(paste0("sens_resp_eta_", w), height = "420px"))
            ),
            card(
              card_header("Summary by condition grade"),
              DTOutput(paste0("sens_table_", w))
            )
          )
        })
      ))
    )
  )
)

# Server --------------------------------------------------------------------
server <- function(input, output, session) {

  # ===== Home: comparison with prior USACE models =========================
  home_compare_data <- reactive({
    df   <- ee_data()
    desc <- desc_data()
    groups <- unique(df$Asset.Group)
    rows <- lapply(groups, function(g) {
      d  <- df[df$Asset.Group == g, , drop = FALSE]
      f  <- fit_weibull_nls(d$Time.years, d$Value)
      ds <- if (g %in% names(desc)) desc[[g]] else NULL
      pb <- if (is.null(ds)) NA_real_ else ds$prior_beta
      pe <- if (is.null(ds)) NA_real_ else ds$prior_eta
      data.frame(
        id = if (is.null(ds)) NA_real_ else ds$id, group = g,
        beta = f$beta, eta = f$eta, r2 = f$r_squared,
        prior_beta = pb, prior_eta = pe,
        d_beta = f$beta / pb - 1, d_eta = f$eta / pe - 1,
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows)
    out[order(is.na(out$id), out$id, out$group), , drop = FALSE]
  })

  output$home_compare <- renderDT({
    x <- home_compare_data()
    tbl <- data.frame(
      ifelse(is.na(x$id), "", format(x$id)), x$group,
      round(x$beta, 2), round(x$eta, 1), round(x$r2, 2),
      x$prior_beta, x$prior_eta,
      x$d_beta, x$d_eta,
      stringsAsFactors = FALSE
    )
    names(tbl) <- c("ID", "Asset group", "Best-fit \u03b2", "Best-fit \u03b7 (yr)", "R\u00b2",
                    "Prior \u03b2", "Prior \u03b7 (yr)", "\u0394\u03b2", "\u0394\u03b7")
    datatable(tbl, rownames = FALSE,
              options = list(dom = "t", pageLength = nrow(tbl), ordering = TRUE, scrollX = TRUE,
                             columnDefs = list(list(className = "dt-right", targets = c(0, 2:8))))) |>
      formatPercentage(8:9, digits = 0)
  })

  # ===== Tab 1: Weibull Explorer ==========================================
  beta <- link_inputs(input, session, "beta", 0.1, 10, 0.05)
  eta  <- link_inputs(input, session, "eta", 1, 400, 1)

  t_eval <- reactive({
    v <- input$t_eval
    if (is.null(v) || !is.finite(v) || v < 0) 0 else v
  })

  x_max <- reactive({
    if (identical(input$x_mode, "manual") && isTRUE(input$x_max > 0)) return(input$x_max)
    q <- weibull_quantile(0.999, beta(), eta())
    max(min(q, 10 * eta()), 1.5 * eta(), 1.1 * t_eval())
  })

  output$vb_pof  <- renderText(pct(weibull_cdf(t_eval(), beta(), eta())))
  output$vb_rel  <- renderText(pct(weibull_reliability(t_eval(), beta(), eta())))
  output$vb_b10  <- renderText(sprintf("%.1f", weibull_quantile(0.10, beta(), eta())))

  output$explorer_plot <- renderPlotly({
    b <- beta(); e <- eta(); xm <- x_max(); te <- t_eval()
    t  <- seq(0, xm, length.out = 600)
    df <- data.frame(t = t, pof = weibull_cdf(t, b, e))
    pof_te <- weibull_cdf(te, b, e)

    p <- plot_ly() |>
      add_lines(data = df, x = ~t, y = ~pof, name = "F(t)",
                line = list(color = curve_color, width = 2),
                hovertemplate = "t = %{x:.1f} yr<br>PoF = %{y:.1%}<extra></extra>")

    if (te <= xm) {
      p <- p |>
        add_markers(x = te, y = pof_te, name = "Selected time",
                    marker = list(color = accent_color, size = 10,
                                  line = list(color = "white", width = 2)),
                    hovertemplate = "Selected t = %{x:.1f} yr<br>PoF = %{y:.1%}<extra></extra>")
    }

    shapes <- list(
      list(type = "line", x0 = e, x1 = e, y0 = 0, y1 = 1 - exp(-1),
           line = list(color = ref_color, dash = "dash", width = 1)),
      list(type = "line", x0 = 0, x1 = e, y0 = 1 - exp(-1), y1 = 1 - exp(-1),
           line = list(color = ref_color, dash = "dash", width = 1))
    )
    annotations <- list(
      list(x = e, y = 1 - exp(-1), text = sprintf("&eta; = %.1f yr (63.2%%)", e),
           showarrow = FALSE, xanchor = "left", yanchor = "top", xshift = 6,
           font = list(color = "#555", size = 12))
    )
    if (te <= xm) {
      shapes <- c(shapes, list(
        list(type = "line", x0 = te, x1 = te, y0 = 0, y1 = pof_te,
             line = list(color = accent_color, dash = "dot", width = 1))
      ))
      annotations <- c(annotations, list(
        list(x = te, y = pof_te, text = sprintf("t = %.1f yr: PoF = %s", te, pct(pof_te)),
             showarrow = FALSE, xanchor = "right", yanchor = "bottom", xshift = -8, yshift = 4,
             font = list(color = accent_color, size = 12))
      ))
    }

    p |>
      layout(
        xaxis = list(title = "Time (years)", range = c(0, xm), zeroline = FALSE,
                     gridcolor = "#eeeeee"),
        yaxis = list(title = "Cumulative probability of failure", range = c(0, 1.02),
                     tickformat = ".0%", gridcolor = "#eeeeee", zeroline = FALSE),
        shapes = shapes,
        annotations = annotations,
        hovermode = "x unified",
        showlegend = FALSE
      ) |>
      config(displaylogo = FALSE)
  })

  # ===== Tab 2: Expert Elicitation ========================================
  ee_data <- reactive({
    path <- if (!is.null(input$ee_file)) input$ee_file$datapath else default_ee_path
    validate(need(file.exists(path), "Expert elicitation file not found."))
    df <- tryCatch(read_elicitation(path), error = function(e) {
      validate(need(FALSE, paste("Could not read the elicitation file:", conditionMessage(e))))
    })
    validate(need(nrow(df) > 0, "No valid rows in the elicitation file."))
    df
  })

  # Asset group descriptions (ID, prior USACE Weibull, asset types, examples)
  desc_data <- reactive({
    path <- if (!is.null(input$desc_file)) input$desc_file$datapath else default_desc_path
    if (!file.exists(path)) return(list())
    tryCatch(read_asset_descriptions(path), error = function(e) {
      showNotification(paste("Could not read the asset group descriptions:", conditionMessage(e)),
                       type = "error", duration = 8)
      list()
    })
  })
  desc_for <- function(group) {
    d <- desc_data()
    if (!is.null(group) && group %in% names(d)) d[[group]] else NULL
  }
  prior_of <- function(group) {
    d <- desc_for(group)
    if (is.null(d) || !is.finite(d$prior_beta) || !is.finite(d$prior_eta)) NULL
    else c(beta = d$prior_beta, eta = d$prior_eta)
  }

  # Group selectors: labelled "ID · name" and sorted by ID
  observeEvent(list(ee_data(), desc_data()), {
    groups <- unique(ee_data()$Asset.Group)
    desc   <- desc_data()
    ids    <- vapply(groups, function(g) if (g %in% names(desc)) desc[[g]]$id else NA_real_, numeric(1))
    ord    <- order(is.na(ids), ids, groups)
    groups <- groups[ord]; ids <- ids[ord]
    choices <- stats::setNames(groups, ifelse(is.na(ids), groups, paste0(ids, " \u00b7 ", groups)))
    for (id in c("ee_group", "sa_group", "sens_group")) {
      cur <- input[[id]]
      updateSelectInput(session, id, choices = choices,
                        selected = if (isTRUE(cur %in% groups)) cur else groups[1])
    }
  })

  output$ee_group_card   <- renderUI({ req(input$ee_group);   group_card(input$ee_group,   desc_for(input$ee_group)) })
  output$sa_group_card   <- renderUI({ req(input$sa_group);   group_card(input$sa_group,   desc_for(input$sa_group)) })
  output$sens_group_card <- renderUI({ req(input$sens_group); group_card(input$sens_group, desc_for(input$sens_group)) })

  # Shared, cached analysis of one asset group (used by tabs 2, 3 and 4)
  ee_settings <- reactive(list(
    n_it  = min(max(num_or(input$ee_iter, 200), 1), 200),
    seed  = num_or(input$ee_seed, 2026),
    dropf = num_or(input$ee_drop_pct, 20) / 100,
    src   = if (is.null(input$ee_file)) "default" else input$ee_file$datapath
  ))
  ee_cache <- new.env()

  ee_analyze <- function(group) {
    df <- ee_data()
    st <- ee_settings()
    key <- paste(group, st$n_it, st$seed, st$dropf, st$src, sep = "|")
    if (!is.null(ee_cache[[key]])) return(ee_cache[[key]])

    d <- df[df$Asset.Group == group, , drop = FALSE]
    validate(need(nrow(d) >= 3 && length(unique(d$Time.years)) >= 2,
                  "Need at least 3 estimates at 2 or more times to fit a Weibull curve."))
    f <- fit_weibull_nls(d$Time.years, d$Value)
    validate(need(isTRUE(f$converged), "The Weibull fit did not converge for this group."))
    r <- withProgress(message = paste("Resampling expert data:", group), value = 0.5, {
      resample_elicitation(d, n_iter = st$n_it, drop_frac = st$dropf, seed = st$seed)
    })
    ok <- r[r$converged %in% TRUE, , drop = FALSE]
    validate(need(nrow(ok) > 0, "No resampling iterations converged."))
    probs <- c(0.10, 0.50, 0.90)
    pcts <- data.frame(
      Statistic = c("10th percentile", "50th percentile (median)", "90th percentile"),
      beta      = unname(stats::quantile(ok$beta, probs)),
      eta       = unname(stats::quantile(ok$eta, probs)),
      r_squared = unname(stats::quantile(ok$r_squared, probs, na.rm = TRUE)),
      stringsAsFactors = FALSE
    )
    res <- list(data = d, fit = f, iters = r, ok = ok, pcts = pcts)
    assign(key, res, envir = ee_cache)
    res
  }

  # Pick beta/eta: best fit, prior USACE model, or 10th/50th/90th percentile
  params_from <- function(res, src, group = NULL) {
    if (identical(src, "prior")) {
      pr <- prior_of(group)
      validate(need(!is.null(pr), "No prior USACE Weibull parameters are available for this asset group."))
      return(pr)
    }
    i <- switch(src, p10 = 1, p50 = 2, p90 = 3, NA)
    if (is.na(i)) c(beta = res$fit$beta, eta = res$fit$eta)
    else c(beta = res$pcts$beta[i], eta = res$pcts$eta[i])
  }

  # Anchor ages from PoF levels entered in percent
  anchors_from <- function(params, pd, pf) {
    pd <- num_or(pd, NA); pf <- num_or(pf, NA)
    validate(need(is.finite(pd) && is.finite(pf) && pd > 0 && pf < 100 && pd < pf,
                  "D- and F- PoF levels must be between 0% and 100%, with D- below F-."))
    anchor_ages(params[["beta"]], params[["eta"]], pd / 100, pf / 100)
  }

  ee_res        <- reactive({ req(input$ee_group); ee_analyze(input$ee_group) })
  ee_group_data <- reactive(ee_res()$data)
  ee_fit        <- reactive(ee_res()$fit)
  ee_iters      <- reactive(ee_res()$iters)
  ee_ok         <- reactive(ee_res()$ok)
  ee_pcts       <- reactive(ee_res()$pcts)

  output$ee_beta <- renderText(sprintf("%.3f", ee_fit()$beta))
  output$ee_eta  <- renderText(sprintf("%.1f", ee_fit()$eta))
  output$ee_r2   <- renderText(sprintf("%.4f", ee_fit()$r_squared))
  ee_prior <- reactive(prior_of(input$ee_group))
  output$ee_beta_prior <- renderText({
    pr <- ee_prior(); if (is.null(pr)) "Prior USACE: n/a" else sprintf("Prior USACE: %s", format(pr[["beta"]]))
  })
  output$ee_eta_prior <- renderText({
    pr <- ee_prior(); if (is.null(pr)) "Prior USACE: n/a" else sprintf("Prior USACE: %s", format(pr[["eta"]]))
  })
  output$ee_n    <- renderText({
    d <- ee_group_data()
    sprintf("%d (%d experts)", nrow(d), length(unique(d$Expert)))
  })

  output$ee_plot <- renderPlotly({
    d  <- ee_group_data()
    f  <- ee_fit()
    xm <- max(d$Time.years) * 1.2
    tg <- seq(0, xm, length.out = 300)
    experts <- unique(d$Expert)
    cols    <- expert_colors(length(experts))

    p <- plot_ly()
    if (isTRUE(input$ee_band)) {
      r <- ee_ok()
      if (nrow(r) > 1) {
        b <- pof_band(tg, r$beta, r$eta)
        p <- p |>
          add_ribbons(x = b$t, ymin = b$lo, ymax = b$hi, name = "10th to 90th percentile",
                      fillcolor = band_color, line = list(width = 0),
                      customdata = b$hi, text = sprintf("%.1f%%", 100 * b$lo),
                      hovertemplate = "t = %{x:.1f} yr<br>P10 to P90: %{text} to %{customdata:.1%}<extra></extra>")
      }
    }
    for (k in seq_along(experts)) {
      de <- d[d$Expert == experts[k], ]
      de <- de[order(de$Time.years), ]
      p <- p |>
        add_trace(x = de$Time.years, y = de$Value, type = "scatter", mode = "lines+markers",
                  name = experts[k],
                  line = list(color = cols[k], width = 1, dash = "dot"),
                  marker = list(color = cols[k], size = 9, line = list(color = "white", width = 1.5)),
                  opacity = 0.9,
                  hovertemplate = paste0(experts[k], "<br>t = %{x} yr<br>PoF = %{y:.1%}<extra></extra>"))
    }
    pr <- ee_prior()
    if (!is.null(pr)) {
      p <- p |>
        add_lines(x = tg, y = weibull_cdf(tg, pr[["beta"]], pr[["eta"]]), name = "Prior USACE model",
                  line = list(color = prior_color, width = 2.5, dash = "dash"),
                  hovertemplate = "Prior USACE model<br>t = %{x:.1f} yr<br>PoF = %{y:.1%}<extra></extra>")
    }
    p |>
      add_lines(x = tg, y = weibull_cdf(tg, f$beta, f$eta), name = "Best fit (all data)",
                line = list(color = base_color, width = 3),
                hovertemplate = "Best fit<br>t = %{x:.1f} yr<br>PoF = %{y:.1%}<extra></extra>") |>
      layout(
        xaxis = list(title = "Time (years)", range = c(0, xm), gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = "Cumulative probability of failure", range = c(-0.02, 1.02),
                     tickformat = ".0%", gridcolor = "#eeeeee", zeroline = FALSE),
        legend = list(title = list(text = "")),
        annotations = list(list(
          x = 0.02, y = 0.98, xref = "paper", yref = "paper", xanchor = "left", yanchor = "top",
          showarrow = FALSE, font = list(size = 12, color = "#555"),
          text = sprintf("&beta; = %.3f, &eta; = %.1f yr, R<sup>2</sup> = %.4f", f$beta, f$eta, f$r_squared)
        ))
      ) |>
      config(displaylogo = FALSE)
  })

  output$ee_pct_table <- renderDT({
    pc <- ee_pcts()
    f  <- ee_fit()
    tbl <- rbind(
      pc,
      data.frame(Statistic = "Best fit (all data)", beta = f$beta, eta = f$eta,
                 r_squared = f$r_squared, stringsAsFactors = FALSE)
    )
    tbl$beta      <- round(tbl$beta, 3)
    tbl$eta       <- round(tbl$eta, 1)
    tbl$r_squared <- round(tbl$r_squared, 4)
    names(tbl) <- c("Statistic", "Shape (\u03b2)", "Scale (\u03b7, yr)", "R\u00b2")
    datatable(tbl, rownames = FALSE, options = list(dom = "t", ordering = FALSE))
  })

  output$ee_iter_note <- renderText({
    r <- ee_iters()
    sprintf("%d of %d iterations converged. Percentiles of \u03b2 and \u03b7 are computed separately, so a row does not describe a single curve; the PoF band on the plot above shows curve-level uncertainty.",
            sum(r$converged %in% TRUE), nrow(r))
  })

  output$ee_scatter <- renderPlotly({
    r  <- ee_ok()
    f  <- ee_fit()
    pc <- ee_pcts()
    validate(need(nrow(r) > 0, "No converged iterations."))
    lines_at <- function(v, axis) lapply(v, function(x) {
      if (axis == "x") list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, yref = "paper",
                            line = list(color = ref_color, dash = "dot", width = 1))
      else list(type = "line", y0 = x, y1 = x, x0 = 0, x1 = 1, xref = "paper",
                line = list(color = ref_color, dash = "dot", width = 1))
    })
    plot_ly() |>
      add_markers(x = r$beta, y = r$eta, name = "Iterations",
                  text = ifelse(r$experts_dropped == "", "none", r$experts_dropped),
                  marker = list(color = curve_color, size = 8, opacity = 0.45,
                                line = list(color = "white", width = 1)),
                  hovertemplate = "&beta; = %{x:.3f}<br>&eta; = %{y:.1f} yr<br>Dropped: %{text}<extra></extra>") |>
      add_markers(x = f$beta, y = f$eta, name = "Best fit (all data)",
                  marker = list(symbol = "diamond", color = base_color, size = 13,
                                line = list(color = "white", width = 1.5)),
                  hovertemplate = "Best fit<br>&beta; = %{x:.3f}<br>&eta; = %{y:.1f} yr<extra></extra>") |>
      (\(pp) {
        pr <- ee_prior()
        if (is.null(pr)) pp else add_markers(pp, x = pr[["beta"]], y = pr[["eta"]], name = "Prior USACE model",
          marker = list(symbol = "x", color = prior_color, size = 13, line = list(color = prior_color, width = 1)),
          hovertemplate = "Prior USACE model<br>&beta; = %{x}<br>&eta; = %{y} yr<extra></extra>")
      })() |>
      layout(
        xaxis = list(title = "Shape (&beta;)", gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = "Scale (&eta;, years)", gridcolor = "#eeeeee", zeroline = FALSE),
        shapes = c(lines_at(pc$beta[c(1, 3)], "x"), lines_at(pc$eta[c(1, 3)], "y")),
        legend = list(orientation = "h", x = 0, y = 1.08)
      ) |>
      config(displaylogo = FALSE)
  })

  param_hist <- function(v, best, pcs, label, fmt, prior = NULL) {
    prior_shape <- if (is.null(prior)) list() else list(list(
      type = "line", x0 = prior, x1 = prior, y0 = 0, y1 = 1, yref = "paper",
      line = list(color = prior_color, width = 2, dash = "dash")))
    prior_note <- if (is.null(prior)) list() else list(list(
      x = prior, y = 0.80, yref = "paper", xanchor = "left", xshift = 4, showarrow = FALSE,
      text = sprintf(paste0("Prior ", fmt), prior), font = list(size = 11, color = prior_color)))
    plot_ly() |>
      add_histogram(x = v, name = label, nbinsx = 30,
                    marker = list(color = curve_color, line = list(color = "white", width = 1)),
                    hovertemplate = paste0(label, " %{x}<br>Count = %{y}<extra></extra>")) |>
      layout(
        xaxis = list(title = label, gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = "Iterations", gridcolor = "#eeeeee", zeroline = FALSE),
        bargap = 0.05,
        showlegend = FALSE,
        shapes = c(
          lapply(pcs, function(x) list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, yref = "paper",
                                       line = list(color = ref_color, dash = "dot", width = 1.5))),
          list(list(type = "line", x0 = best, x1 = best, y0 = 0, y1 = 1, yref = "paper",
                    line = list(color = base_color, width = 2))),
          prior_shape
        ),
        annotations = c(
          lapply(seq_along(pcs), function(i) list(
            x = pcs[i], y = 1, yref = "paper", yanchor = "bottom", showarrow = FALSE,
            text = c("P10", "P50", "P90")[i], font = list(size = 11, color = "#555"))),
          list(list(x = best, y = 0.92, yref = "paper", xanchor = "left", xshift = 4, showarrow = FALSE,
                    text = sprintf(paste0("Best fit ", fmt), best), font = list(size = 11, color = base_color))),
          prior_note
        )
      ) |>
      config(displaylogo = FALSE)
  }

  output$ee_hist_beta <- renderPlotly(
    param_hist(ee_ok()$beta, ee_fit()$beta, ee_pcts()$beta, "Shape (&beta;)", "%.3f",
               prior = if (is.null(ee_prior())) NULL else ee_prior()[["beta"]])
  )
  output$ee_hist_eta <- renderPlotly(
    param_hist(ee_ok()$eta, ee_fit()$eta, ee_pcts()$eta, "Scale (&eta;, years)", "%.1f",
               prior = if (is.null(ee_prior())) NULL else ee_prior()[["eta"]])
  )

  output$ee_download <- downloadHandler(
    filename = function() paste0("elicitation_resampling_", gsub("[^A-Za-z0-9]+", "_", input$ee_group), ".csv"),
    content = function(file) {
      f <- ee_fit()
      r <- ee_iters()
      r <- cbind(asset_group = input$ee_group, best_fit_beta = f$beta, best_fit_eta = f$eta, r)
      utils::write.csv(r, file, row.names = FALSE)
    }
  )

  # ===== Tab 3: Surrogate Age Analysis ====================================
  sa_params <- reactive({
    req(input$sa_group)
    params_from(ee_analyze(input$sa_group), input$sa_src, input$sa_group)
  })
  sa_anchor <- reactive(anchors_from(sa_params(), input$sa_pd, input$sa_pf))
  sa_table  <- reactive(surrogate_age_table(sa_anchor()[["d_minus"]], sa_anchor()[["f_minus"]]))

  sa_proj <- reactive({
    tb  <- sa_table()
    pr  <- sa_params()
    yrs <- seq(input$sa_years[1], input$sa_years[2], by = 1)
    project_pof(tb$age, tb$grade, yrs, pr[["beta"]], pr[["eta"]])
  })

  output$sa_beta   <- renderText(sprintf("%.3f", sa_params()[["beta"]]))
  output$sa_eta    <- renderText(sprintf("%.1f", sa_params()[["eta"]]))
  output$sa_dminus <- renderText(sprintf("%.1f", sa_anchor()[["d_minus"]]))
  output$sa_fminus <- renderText(sprintf("%.1f", sa_anchor()[["f_minus"]]))

  output$sa_cond_table <- renderDT({
    tb <- sa_table()
    tbl <- data.frame(
      tb$grade, tb$rule,
      ifelse(is.na(tb$multiplier), "", sprintf("%.4f", tb$multiplier)),
      round(tb$age, 1),
      stringsAsFactors = FALSE
    )
    names(tbl) <- c("Grade", "Rule", "Multiplier of D-", "Surrogate age (yr)")
    datatable(tbl, rownames = FALSE,
              options = list(dom = "t", pageLength = nrow(tbl), ordering = FALSE,
                             columnDefs = list(list(className = "dt-right", targets = 2:3)))) |>
      formatStyle("Grade", target = "row",
                  fontWeight = styleEqual(c("D-", "F-"), c("bold", "bold")))
  })

  pof_line_plot <- function(df, value_col, y_title) {
    grades <- levels(df$grade)
    cols   <- grade_colors(length(grades))
    p <- plot_ly()
    for (k in seq_along(grades)) {
      d <- df[df$grade == grades[k], ]
      p <- p |>
        add_lines(x = d$years_ahead, y = d[[value_col]], name = grades[k],
                  line = list(color = cols[k], width = 2),
                  customdata = d$future_age,
                  hovertemplate = paste0("Grade ", grades[k],
                                         "<br>+%{x} yr (age %{customdata:.1f})",
                                         "<br>PoF = %{y:.1%}<extra></extra>"))
    }
    p |>
      layout(
        xaxis = list(title = "Years added to surrogate age", gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = y_title, range = c(0, 1.02), tickformat = ".0%",
                     gridcolor = "#eeeeee", zeroline = FALSE),
        legend = list(title = list(text = "Condition"), traceorder = "normal"),
        hovermode = "closest"
      ) |>
      config(displaylogo = FALSE)
  }

  output$sa_uncond_plot <- renderPlotly(
    pof_line_plot(sa_proj(), "pof_unconditional", "Cumulative probability of failure")
  )
  output$sa_cond_plot <- renderPlotly(
    pof_line_plot(sa_proj(), "pof_conditional", "Conditional probability of failure")
  )

  output$sa_heatmap <- renderPlotly({
    df   <- sa_proj()
    col  <- input$sa_heat_type
    yrs  <- sort(unique(df$years_ahead))
    grds <- levels(df$grade)
    z <- t(sapply(grds, function(g) {
      d <- df[df$grade == g, ]
      d[[col]][match(yrs, d$years_ahead)]
    }))
    if (length(yrs) == 1) z <- matrix(z, ncol = 1)
    label <- if (col == "pof_unconditional") "Unconditional PoF" else "Conditional PoF"

    plot_ly(x = yrs, y = grds, z = z, type = "heatmap",
            colorscale = heat_scale, zmin = 0, zmax = 1, xgap = 1, ygap = 1,
            colorbar = list(title = label, tickformat = ".0%"),
            hovertemplate = paste0("Grade %{y}<br>+%{x} yr<br>", label, " = %{z:.1%}<extra></extra>")) |>
      layout(
        xaxis = list(title = "Years added to surrogate age"),
        yaxis = list(title = "Condition grade", autorange = "reversed",
                     categoryorder = "array", categoryarray = grds, type = "category")
      ) |>
      config(displaylogo = FALSE)
  })

  output$sa_download <- downloadHandler(
    filename = function() paste0("pof_projection_", gsub("[^A-Za-z0-9]+", "_", input$sa_group), ".csv"),
    content = function(file) {
      pr <- sa_params()
      an <- sa_anchor()
      df <- sa_proj()
      df <- cbind(asset_group = input$sa_group, parameter_source = input$sa_src,
                  beta = pr[["beta"]], eta = pr[["eta"]],
                  d_minus_age = an[["d_minus"]], f_minus_age = an[["f_minus"]], df)
      utils::write.csv(df, file, row.names = FALSE)
    }
  )

  # ===== Tab 4: Sensitivity Analysis ======================================
  sens_ee <- reactive({ req(input$sens_group); ee_analyze(input$sens_group) })
  sens_params <- reactive(params_from(sens_ee(), input$sens_src, input$sens_group))
  sens_anchor <- reactive(anchors_from(sens_params(), input$sens_pd, input$sens_pf))
  sens_ages   <- reactive(surrogate_age_table(sens_anchor()[["d_minus"]], sens_anchor()[["f_minus"]]))

  sens_ranges <- reactive({
    ok <- sens_ee()$ok
    if (identical(input$sens_range, "p1090")) {
      list(beta = unname(stats::quantile(ok$beta, c(0.10, 0.90))),
           eta  = unname(stats::quantile(ok$eta,  c(0.10, 0.90))))
    } else {
      list(beta = range(ok$beta), eta = range(ok$eta))
    }
  })

  sens_res <- reactive({
    tb <- sens_ages()
    pr <- sens_params()
    rg <- sens_ranges()
    sensitivity_run(tb$age, tb$grade, pr[["beta"]], pr[["eta"]],
                    beta_range = rg$beta, eta_range = rg$eta, windows = sens_windows)
  })

  output$sens_prior_note <- renderUI({
    pr <- prior_of(input$sens_group)
    if (is.null(pr)) return(NULL)
    rg <- sens_ranges()
    outside <- c(beta = pr[["beta"]] < rg$beta[1] || pr[["beta"]] > rg$beta[2],
                 eta  = pr[["eta"]]  < rg$eta[1]  || pr[["eta"]]  > rg$eta[2])
    msg <- sprintf("Prior USACE model: &beta; = %s (%s the swept range), &eta; = %s yr (%s the swept range).",
                   format(pr[["beta"]]), if (outside[["beta"]]) "<b>outside</b>" else "inside",
                   format(pr[["eta"]]),  if (outside[["eta"]])  "<b>outside</b>" else "inside")
    div(class = paste("alert py-2 px-3 small mb-3", if (any(outside)) "alert-warning" else "alert-light border"),
        HTML(msg))
  })

  output$sens_beta     <- renderText(sprintf("%.3f", sens_params()[["beta"]]))
  output$sens_eta      <- renderText(sprintf("%.1f", sens_params()[["eta"]]))
  output$sens_beta_rng <- renderText(sprintf("%.3f – %.3f", sens_ranges()$beta[1], sens_ranges()$beta[2]))
  output$sens_eta_rng  <- renderText(sprintf("%.1f – %.1f", sens_ranges()$eta[1], sens_ranges()$eta[2]))

  range_chart <- function(sens, w, compact = FALSE, log_x = FALSE) {
    s      <- sensitivity_summary(sens, w)
    grades <- levels(sens$grade)
    offset <- c(beta = -0.18, eta = 0.18)
    p <- plot_ly()
    for (param in c("beta", "eta")) {
      d   <- s[s$parameter == param, ]
      y   <- match(as.character(d$grade), grades) + offset[[param]]
      col <- param_colors[[param]]
      lab <- param_labels[[param]]
      fmt <- if (param == "beta") "%.3f" else "%.1f"
      lo_txt <- sprintf(paste0("Grade %s<br>", lab, " = ", fmt, " (low)"), as.character(d$grade), d$value_low)
      hi_txt <- sprintf(paste0("Grade %s<br>", lab, " = ", fmt, " (high)"), as.character(d$grade), d$value_high)
      p <- p |>
        add_segments(x = d$min_pof, xend = d$max_pof, y = y, yend = y,
                     name = paste(lab, "range"), legendgroup = param,
                     line = list(color = col, width = if (compact) 3 else 5),
                     hoverinfo = "skip") |>
        add_markers(x = d$pof_low, y = y, name = paste(lab, "low"), legendgroup = param,
                    text = lo_txt,
                    marker = list(symbol = "circle-open", size = if (compact) 7 else 10,
                                  color = col, line = list(width = 2, color = col)),
                    hovertemplate = "%{text}<br>PoF = %{x:.2%}<extra></extra>") |>
        add_markers(x = d$pof_high, y = y, name = paste(lab, "high"), legendgroup = param,
                    text = hi_txt,
                    marker = list(symbol = "circle", size = if (compact) 7 else 10, color = col,
                                  line = list(width = 1, color = "white")),
                    hovertemplate = "%{text}<br>PoF = %{x:.2%}<extra></extra>")
    }
    b <- s[s$parameter == "beta", ]
    p |>
      add_markers(x = b$baseline, y = match(as.character(b$grade), grades), name = "Baseline",
                  text = as.character(b$grade),
                  marker = list(symbol = "diamond", size = if (compact) 7 else 10, color = base_color,
                                line = list(width = 1, color = "white")),
                  hovertemplate = "Grade %{text}<br>Baseline PoF = %{x:.2%}<extra></extra>") |>
      layout(
        xaxis = list(title = if (compact) "Conditional PoF" else sprintf("Conditional PoF within %d yr", w),
                     type = if (log_x) "log" else "linear",
                     tickformat = if (log_x) ".1%" else ".0%",
                     gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = if (compact) "" else "Condition grade",
                     tickvals = seq_along(grades), ticktext = grades,
                     autorange = "reversed", gridcolor = "#f5f5f5", zeroline = FALSE),
        showlegend = !compact,
        legend = list(orientation = "h", x = 0, y = 1.06),
        margin = list(l = 50, r = 10, t = if (compact) 10 else 40, b = 50)
      ) |>
      config(displaylogo = FALSE)
  }

  response_chart <- function(sens, w, param, base_value) {
    d      <- sens[sens$window == w & sens$parameter == param, ]
    grades <- levels(sens$grade)
    cols   <- grade_colors(length(grades))
    lab    <- param_labels[[param]]
    xfmt   <- if (param == "beta") ".3f" else ".1f"
    p <- plot_ly()
    for (k in seq_along(grades)) {
      dk <- d[d$grade == grades[k], ]
      dk <- dk[order(dk$value), ]
      p <- p |>
        add_lines(x = dk$value, y = dk$cond_pof, name = grades[k],
                  line = list(color = cols[k], width = 2),
                  customdata = dk$rel_change,
                  hovertemplate = paste0("Grade ", grades[k], "<br>", lab, " = %{x:", xfmt,
                                         "} (%{customdata:+.1%} vs baseline)",
                                         "<br>PoF = %{y:.2%}<extra></extra>"))
    }
    p |>
      layout(
        xaxis = list(title = if (param == "beta") lab else paste0(lab, ", years"),
                     gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = sprintf("Conditional PoF within %d yr", w), tickformat = ".0%",
                     gridcolor = "#eeeeee", zeroline = FALSE),
        shapes = list(list(type = "line", x0 = base_value, x1 = base_value, y0 = 0, y1 = 1, yref = "paper",
                           line = list(color = ref_color, dash = "dash", width = 1))),
        annotations = list(list(x = base_value, y = 1, yref = "paper", yanchor = "bottom",
                                showarrow = FALSE, text = "Baseline",
                                font = list(size = 11, color = "#555"))),
        legend = list(title = list(text = "Condition")),
        hovermode = "closest"
      ) |>
      config(displaylogo = FALSE)
  }

  for (w in sens_windows) local({
    ww <- w
    output[[paste0("sens_grid_", ww)]] <- renderPlotly(range_chart(sens_res(), ww, compact = TRUE, log_x = isTRUE(input$sens_log)))
    output[[paste0("sens_range_", ww)]] <- renderPlotly(range_chart(sens_res(), ww, compact = FALSE, log_x = isTRUE(input$sens_log)))
    output[[paste0("sens_resp_beta_", ww)]] <- renderPlotly(response_chart(sens_res(), ww, "beta", sens_params()[["beta"]]))
    output[[paste0("sens_resp_eta_", ww)]]  <- renderPlotly(response_chart(sens_res(), ww, "eta", sens_params()[["eta"]]))
    output[[paste0("sens_table_", ww)]] <- renderDT({
      s <- sensitivity_summary(sens_res(), ww)
      tbl <- data.frame(
        as.character(s$grade),
        unname(param_labels[s$parameter]),
        ifelse(s$parameter == "beta", sprintf("%.3f", s$value_low), sprintf("%.1f", s$value_low)),
        ifelse(s$parameter == "beta", sprintf("%.3f", s$value_high), sprintf("%.1f", s$value_high)),
        s$baseline, s$pof_low, s$pof_high,
        s$min_pof, s$max_pof, s$range_pp,
        s$rel_low, s$rel_high,
        stringsAsFactors = FALSE
      )
      names(tbl) <- c("Grade", "Parameter", "Low value", "High value",
                      "Baseline PoF", "PoF at low", "PoF at high", "Min PoF", "Max PoF",
                      "Range (pct. points)", "Rel. change at low", "Rel. change at high")
      datatable(tbl, rownames = FALSE,
                options = list(dom = "t", pageLength = nrow(tbl), ordering = FALSE, scrollX = TRUE)) |>
        formatPercentage(names(tbl)[5:10], digits = 2) |>
        formatPercentage(names(tbl)[11:12], digits = 1)
    })
  })

  output$sens_download <- downloadHandler(
    filename = function() paste0("pof_sensitivity_", gsub("[^A-Za-z0-9]+", "_", input$sens_group), ".csv"),
    content = function(file) {
      pr <- sens_params()
      an <- sens_anchor()
      df <- sens_res()
      df <- cbind(asset_group = input$sens_group, parameter_source = input$sens_src,
                  sweep_range = input$sens_range,
                  baseline_beta = pr[["beta"]], baseline_eta = pr[["eta"]],
                  d_minus_age = an[["d_minus"]], f_minus_age = an[["f_minus"]], df)
      utils::write.csv(df, file, row.names = FALSE)
    }
  )
}

shinyApp(ui, server)
