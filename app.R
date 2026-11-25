# Infrastructure Probability of Failure (PoF) - Weibull Curves
# ---------------------------------------------------------------------------
# Tab 1: Weibull Explorer          - interactively explore a 2-parameter Weibull
# Tab 2: Expert Elicitation        - fit Weibull to expert PoF estimates (NLS) and
#                                    bracket parameter uncertainty by resampling
# Tab 3: Surrogate Age Analysis    - fit Weibull to condition-based surrogate ages
#                                    (median-rank regression) and project PoF
# Tab 4: Sensitivity Analysis      - one-at-a-time sensitivity of conditional PoF
#                                    to beta and eta (+/-20%) over six windows
# ---------------------------------------------------------------------------

library(shiny)
library(bslib)
library(plotly)
library(readxl)
library(DT)

source(file.path("R", "weibull_functions.R"), local = TRUE)

default_data_path <- file.path("data", "SurrogateAgeDemo.xlsx")
default_ee_path   <- file.path("data", "ExpertElicitation.csv")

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
# Categorical palette for experts (fixed order; experts beyond 8 drawn in gray)
expert_palette <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
expert_colors  <- function(n) c(expert_palette, rep("#a3a39e", max(0, n - length(expert_palette))))[seq_len(n)]

# Sensitivity analysis settings
sens_windows <- c(1, 3, 5, 10, 20, 50)
param_colors <- c(beta = "#2a78d6", eta = "#eb6834")
param_labels <- c(beta = "Shape (\u03b2)", eta = "Scale (\u03b7)")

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
        selectInput("ee_group", "Asset group", choices = NULL),
        hr(),
        h5("Resampling"),
        numericInput("ee_iter", "Iterations (max 500)", value = 500, min = 50, max = 500, step = 50),
        sliderInput("ee_drop_pct", "Share of remaining points dropped", min = 0, max = 40,
                    value = 20, step = 5, post = "%"),
        numericInput("ee_seed", "Random seed", value = 2026, step = 1),
        helpText("Each iteration drops 1 or 2 experts at random, then drops the share of ",
                 "remaining points above, and refits."),
        checkboxInput("ee_band", "Show 10th to 90th percentile PoF band", value = TRUE),
        hr(),
        downloadButton("ee_download", "Download iterations (CSV)")
      ),
      layout_column_wrap(
        width = 1 / 4,
        value_box(HTML("Shape (&beta;)"), textOutput("ee_beta")),
        value_box(HTML("Scale (&eta;, years)"), textOutput("ee_eta")),
        value_box(HTML("R<sup>2</sup> (PoF scale)"), textOutput("ee_r2")),
        value_box("Estimates used", textOutput("ee_n"))
      ),
      card(
        card_header("Best-fit Weibull curve and expert estimates"),
        plotlyOutput("ee_plot", height = "500px"),
        card_footer(HTML("Fit by nonlinear least squares on the PoF scale using all estimates for the group. ",
                         "Colored points and faint lines are individual experts; the shaded band is the ",
                         "10th to 90th percentile PoF across resampling iterations."))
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
        fileInput("sa_file", "Surrogate age workbook (.xlsx)", accept = ".xlsx",
                  placeholder = "SurrogateAgeDemo.xlsx"),
        helpText("Optional. Leave blank to use the bundled demo workbook. ",
                 "First column = asset group; remaining columns = condition grades, best to worst."),
        selectInput("sa_group", "Asset group", choices = NULL),
        sliderInput("sa_years", "Years added to surrogate age", min = 0, max = 50, value = c(0, 50), step = 1),
        hr(),
        downloadButton("sa_download", "Download projections (CSV)")
      ),
      layout_column_wrap(
        width = 1 / 4,
        value_box(HTML("Shape (&beta;)"), textOutput("sa_beta")),
        value_box(HTML("Scale (&eta;, years)"), textOutput("sa_eta")),
        value_box(HTML("R<sup>2</sup>"), textOutput("sa_r2")),
        value_box("B10 life (years)", textOutput("sa_b10"))
      ),
      layout_column_wrap(
        width = 1 / 2,
        card(
          card_header("Median-rank regression fit"),
          DTOutput("sa_fit_table")
        ),
        card(
          card_header("Weibull probability plot"),
          plotlyOutput("sa_prob_plot", height = "420px"),
          card_footer("Points: Bernard's median ranks, (i - 0.3) / (n + 0.4). Line: fitted Weibull.")
        )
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
        helpText(HTML("Baseline &beta; and &eta; come from the median-rank fit (as on the ",
                      "Surrogate Age Analysis tab). Each run varies one parameter from ",
                      "&minus;20% to +20% in 1% steps while holding the other at baseline.")),
        checkboxInput("sens_log", "Log scale for PoF axis on range charts", value = FALSE),
        hr(),
        downloadButton("sens_download", "Download all results (CSV)")
      ),
      layout_column_wrap(
        width = 1 / 2,
        value_box(HTML("Baseline shape (&beta;)"), textOutput("sens_beta")),
        value_box(HTML("Baseline scale (&eta;, years)"), textOutput("sens_eta"))
      ),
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
                 "Open circle = &minus;20%, filled circle = +20%, dark diamond = baseline. ",
                 "Each panel has its own PoF axis."))
        )),
        lapply(sens_windows, function(w) {
          nav_panel(
            sprintf("%d yr", w),
            card(
              card_header(sprintf("Range of conditional PoF within %d year%s, by condition grade",
                                  w, if (w == 1) "" else "s")),
              plotlyOutput(paste0("sens_range_", w), height = "560px"),
              card_footer(HTML("Bars span the minimum to maximum conditional PoF across the &plusmn;20% sweep. ",
                               "Open circle = &minus;20%, filled circle = +20%, diamond = baseline."))
            ),
            layout_column_wrap(
              width = 1 / 2,
              card(card_header(HTML("Response to change in shape (&beta;)")),
                   plotlyOutput(paste0("sens_resp_beta_", w), height = "420px")),
              card(card_header(HTML("Response to change in scale (&eta;)")),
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

  observeEvent(ee_data(), {
    groups <- unique(ee_data()$Asset.Group)
    sel <- if (isTRUE(input$ee_group %in% groups)) input$ee_group else groups[1]
    updateSelectInput(session, "ee_group", choices = groups, selected = sel)
  })

  ee_group_data <- reactive({
    req(input$ee_group)
    d <- ee_data()
    d <- d[d$Asset.Group == input$ee_group, , drop = FALSE]
    validate(need(nrow(d) >= 3 && length(unique(d$Time.years)) >= 2,
                  "Need at least 3 estimates at 2 or more times to fit a Weibull curve."))
    d
  })

  ee_fit <- reactive({
    d <- ee_group_data()
    f <- fit_weibull_nls(d$Time.years, d$Value)
    validate(need(isTRUE(f$converged), "The Weibull fit did not converge for this group."))
    f
  })

  ee_iters <- reactive({
    d     <- ee_group_data()
    n_it  <- min(max(num_or(input$ee_iter, 500), 1), 500)
    seed  <- num_or(input$ee_seed, 2026)
    dropf <- num_or(input$ee_drop_pct, 20) / 100
    withProgress(message = "Resampling expert data", value = 0.5, {
      resample_elicitation(d, n_iter = n_it, drop_frac = dropf, seed = seed)
    })
  })

  ee_ok <- reactive({
    r <- ee_iters()
    r[r$converged %in% TRUE, , drop = FALSE]
  })

  ee_pcts <- reactive({
    r <- ee_ok()
    validate(need(nrow(r) > 0, "No resampling iterations converged."))
    probs <- c(0.10, 0.50, 0.90)
    data.frame(
      Statistic = c("10th percentile", "50th percentile (median)", "90th percentile"),
      beta      = unname(stats::quantile(r$beta, probs)),
      eta       = unname(stats::quantile(r$eta, probs)),
      r_squared = unname(stats::quantile(r$r_squared, probs, na.rm = TRUE)),
      stringsAsFactors = FALSE
    )
  })

  output$ee_beta <- renderText(sprintf("%.3f", ee_fit()$beta))
  output$ee_eta  <- renderText(sprintf("%.1f", ee_fit()$eta))
  output$ee_r2   <- renderText(sprintf("%.4f", ee_fit()$r_squared))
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
      layout(
        xaxis = list(title = "Shape (&beta;)", gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = "Scale (&eta;, years)", gridcolor = "#eeeeee", zeroline = FALSE),
        shapes = c(lines_at(pc$beta[c(1, 3)], "x"), lines_at(pc$eta[c(1, 3)], "y")),
        legend = list(orientation = "h", x = 0, y = 1.08)
      ) |>
      config(displaylogo = FALSE)
  })

  param_hist <- function(v, best, pcs, label, fmt) {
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
                    line = list(color = base_color, width = 2)))
        ),
        annotations = c(
          lapply(seq_along(pcs), function(i) list(
            x = pcs[i], y = 1, yref = "paper", yanchor = "bottom", showarrow = FALSE,
            text = c("P10", "P50", "P90")[i], font = list(size = 11, color = "#555"))),
          list(list(x = best, y = 0.92, yref = "paper", xanchor = "left", xshift = 4, showarrow = FALSE,
                    text = sprintf(paste0("Best fit ", fmt), best), font = list(size = 11, color = base_color)))
        )
      ) |>
      config(displaylogo = FALSE)
  }

  output$ee_hist_beta <- renderPlotly(
    param_hist(ee_ok()$beta, ee_fit()$beta, ee_pcts()$beta, "Shape (&beta;)", "%.3f")
  )
  output$ee_hist_eta <- renderPlotly(
    param_hist(ee_ok()$eta, ee_fit()$eta, ee_pcts()$eta, "Scale (&eta;, years)", "%.1f")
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
  sa_data <- reactive({
    path <- if (!is.null(input$sa_file)) input$sa_file$datapath else default_data_path
    validate(need(file.exists(path), "Surrogate age workbook not found."))
    read_surrogate_ages(path)
  })

  observeEvent(sa_data(), {
    groups <- sa_data()$Asset.Group
    sel <- if (isTRUE(input$sa_group %in% groups)) input$sa_group else groups[1]
    updateSelectInput(session, "sa_group", choices = groups, selected = sel)
  })

  sa_ages <- reactive({
    req(input$sa_group)
    df  <- sa_data()
    row <- df[df$Asset.Group == input$sa_group, , drop = FALSE]
    req(nrow(row) == 1)
    ages <- unlist(row[1, -1, drop = TRUE])
    ages <- ages[is.finite(ages) & ages > 0]
    validate(need(length(ages) >= 3, "Need at least 3 positive surrogate ages to fit a Weibull curve."))
    ages
  })

  sa_fit <- reactive(fit_weibull_mrr(sa_ages(), names(sa_ages())))

  sa_proj <- reactive({
    f <- sa_fit()
    yrs <- seq(input$sa_years[1], input$sa_years[2], by = 1)
    project_pof(f$points$age, f$points$grade, yrs, f$beta, f$eta)
  })

  output$sa_beta <- renderText(sprintf("%.3f", sa_fit()$beta))
  output$sa_eta  <- renderText(sprintf("%.1f", sa_fit()$eta))
  output$sa_r2   <- renderText(sprintf("%.4f", sa_fit()$r_squared))
  output$sa_b10  <- renderText(sprintf("%.1f", weibull_quantile(0.10, sa_fit()$beta, sa_fit()$eta)))

  output$sa_fit_table <- renderDT({
    pts <- sa_fit()$points
    tbl <- data.frame(
      Grade               = pts$grade,
      `Surrogate age (yr)` = round(pts$age, 2),
      Rank                = pts$rank,
      `Median rank`       = round(pts$median_rank, 4),
      `Fitted PoF`        = round(pts$fitted_pof, 4),
      check.names = FALSE
    )
    datatable(tbl, rownames = FALSE,
              options = list(dom = "t", pageLength = nrow(tbl), ordering = FALSE)) |>
      formatPercentage(c("Median rank", "Fitted PoF"), digits = 1)
  })

  output$sa_prob_plot <- renderPlotly({
    f   <- sa_fit()
    pts <- f$points
    lin <- function(p) log(-log(1 - p))
    t_line <- exp(seq(log(min(pts$age) * 0.8), log(max(pts$age) * 1.2), length.out = 100))
    p_ticks <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.632, 0.8, 0.9, 0.95, 0.99)

    plot_ly() |>
      add_lines(x = t_line, y = lin(weibull_cdf(t_line, f$beta, f$eta)), name = "Fitted Weibull",
                line = list(color = curve_color, width = 2),
                customdata = weibull_cdf(t_line, f$beta, f$eta),
                hovertemplate = "Age = %{x:.1f} yr<br>Fitted PoF = %{customdata:.1%}<extra></extra>") |>
      add_markers(x = pts$age, y = lin(pts$median_rank), name = "Median ranks",
                  text = pts$grade, customdata = pts$median_rank,
                  marker = list(color = accent_color, size = 9, line = list(color = "white", width = 2)),
                  hovertemplate = "Grade %{text}<br>Age = %{x:.1f} yr<br>Median rank = %{customdata:.1%}<extra></extra>") |>
      layout(
        xaxis = list(title = "Surrogate age (years, log scale)", type = "log", gridcolor = "#eeeeee"),
        yaxis = list(title = "Cumulative probability of failure (Weibull scale)",
                     tickvals = lin(p_ticks), ticktext = c("1%", "2%", "5%", "10%", "20%", "30%", "50%", "63.2%", "80%", "90%", "95%", "99%"),
                     gridcolor = "#eeeeee", zeroline = FALSE),
        legend = list(orientation = "h", x = 0, y = 1.08),
        annotations = list(list(
          x = 0.98, y = 0.04, xref = "paper", yref = "paper", xanchor = "right", showarrow = FALSE,
          text = sprintf("&beta; = %.3f, &eta; = %.1f, R<sup>2</sup> = %.4f", f$beta, f$eta, f$r_squared),
          font = list(size = 12, color = "#555")
        ))
      ) |>
      config(displaylogo = FALSE)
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
      f  <- sa_fit()
      df <- sa_proj()
      df <- cbind(asset_group = input$sa_group, beta = f$beta, eta = f$eta, df)
      utils::write.csv(df, file, row.names = FALSE)
    }
  )

  # ===== Tab 4: Sensitivity Analysis ======================================
  observeEvent(sa_data(), {
    groups <- sa_data()$Asset.Group
    sel <- if (isTRUE(input$sens_group %in% groups)) input$sens_group else groups[1]
    updateSelectInput(session, "sens_group", choices = groups, selected = sel)
  })

  sens_fit <- reactive({
    req(input$sens_group)
    df  <- sa_data()
    row <- df[df$Asset.Group == input$sens_group, , drop = FALSE]
    req(nrow(row) == 1)
    ages <- unlist(row[1, -1, drop = TRUE])
    ages <- ages[is.finite(ages) & ages > 0]
    validate(need(length(ages) >= 3, "Need at least 3 positive surrogate ages to fit a Weibull curve."))
    fit_weibull_mrr(ages, names(ages))
  })

  sens_res <- reactive({
    f <- sens_fit()
    sensitivity_run(f$points$age, f$points$grade, f$beta, f$eta, windows = sens_windows)
  })

  output$sens_beta <- renderText(sprintf("%.3f", sens_fit()$beta))
  output$sens_eta  <- renderText(sprintf("%.1f", sens_fit()$eta))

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
      p <- p |>
        add_segments(x = d$min_pof, xend = d$max_pof, y = y, yend = y,
                     name = paste(lab, "range"), legendgroup = param,
                     line = list(color = col, width = if (compact) 3 else 5),
                     hoverinfo = "skip") |>
        add_markers(x = d$pof_minus20, y = y, name = paste(lab, "\u221220%"), legendgroup = param,
                    text = as.character(d$grade),
                    marker = list(symbol = "circle-open", size = if (compact) 7 else 10,
                                  color = col, line = list(width = 2, color = col)),
                    hovertemplate = paste0("Grade %{text}<br>", lab, " \u221220%<br>PoF = %{x:.2%}<extra></extra>")) |>
        add_markers(x = d$pof_plus20, y = y, name = paste(lab, "+20%"), legendgroup = param,
                    text = as.character(d$grade),
                    marker = list(symbol = "circle", size = if (compact) 7 else 10, color = col,
                                  line = list(width = 1, color = "white")),
                    hovertemplate = paste0("Grade %{text}<br>", lab, " +20%<br>PoF = %{x:.2%}<extra></extra>"))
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

  response_chart <- function(sens, w, param) {
    d      <- sens[sens$window == w & sens$parameter == param, ]
    grades <- levels(sens$grade)
    cols   <- grade_colors(length(grades))
    lab    <- param_labels[[param]]
    p <- plot_ly()
    for (k in seq_along(grades)) {
      dk <- d[d$grade == grades[k], ]
      p <- p |>
        add_lines(x = dk$pct_change, y = dk$cond_pof, name = grades[k],
                  line = list(color = cols[k], width = 2),
                  hovertemplate = paste0("Grade ", grades[k], "<br>", lab,
                                         " change = %{x:+.0%}<br>PoF = %{y:.2%}<extra></extra>"))
    }
    p |>
      layout(
        xaxis = list(title = paste("Change in", lab, "from baseline"), tickformat = "+.0%",
                     gridcolor = "#eeeeee", zeroline = FALSE),
        yaxis = list(title = sprintf("Conditional PoF within %d yr", w), tickformat = ".0%",
                     gridcolor = "#eeeeee", zeroline = FALSE),
        shapes = list(list(type = "line", x0 = 0, x1 = 0, y0 = 0, y1 = 1, yref = "paper",
                           line = list(color = ref_color, dash = "dash", width = 1))),
        legend = list(title = list(text = "Condition")),
        hovermode = "closest"
      ) |>
      config(displaylogo = FALSE)
  }

  for (w in sens_windows) local({
    ww <- w
    output[[paste0("sens_grid_", ww)]] <- renderPlotly(range_chart(sens_res(), ww, compact = TRUE, log_x = isTRUE(input$sens_log)))
    output[[paste0("sens_range_", ww)]] <- renderPlotly(range_chart(sens_res(), ww, compact = FALSE, log_x = isTRUE(input$sens_log)))
    output[[paste0("sens_resp_beta_", ww)]] <- renderPlotly(response_chart(sens_res(), ww, "beta"))
    output[[paste0("sens_resp_eta_", ww)]]  <- renderPlotly(response_chart(sens_res(), ww, "eta"))
    output[[paste0("sens_table_", ww)]] <- renderDT({
      s <- sensitivity_summary(sens_res(), ww)
      tbl <- data.frame(
        as.character(s$grade),
        unname(param_labels[s$parameter]),
        s$baseline, s$pof_minus20, s$pof_plus20,
        s$min_pof, s$max_pof, s$range_pp,
        s$rel_minus20, s$rel_plus20,
        stringsAsFactors = FALSE
      )
      names(tbl) <- c("Grade", "Parameter", "Baseline",
                      "PoF at \u221220%", "PoF at +20%", "Min PoF", "Max PoF",
                      "Range (pct. points)",
                      "Rel. change at \u221220%", "Rel. change at +20%")
      datatable(tbl, rownames = FALSE,
                options = list(dom = "t", pageLength = nrow(tbl), ordering = FALSE)) |>
        formatPercentage(names(tbl)[3:8], digits = 2) |>
        formatPercentage(names(tbl)[9:10], digits = 1)
    })
  })

  output$sens_download <- downloadHandler(
    filename = function() paste0("pof_sensitivity_", gsub("[^A-Za-z0-9]+", "_", input$sens_group), ".csv"),
    content = function(file) {
      f  <- sens_fit()
      df <- sens_res()
      df <- cbind(asset_group = input$sens_group, baseline_beta = f$beta, baseline_eta = f$eta, df)
      utils::write.csv(df, file, row.names = FALSE)
    }
  )
}

shinyApp(ui, server)
