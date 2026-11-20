# Infrastructure Probability of Failure (PoF) - Weibull Curves
# ---------------------------------------------------------------------------
# Tab 1: Weibull Explorer          - interactively explore a 2-parameter Weibull
# Tab 2: Surrogate Age Analysis    - fit Weibull to condition-based surrogate ages
#                                    (median-rank regression) and project PoF
# Tab 3: Sensitivity Analysis      - placeholder
# ---------------------------------------------------------------------------

library(shiny)
library(bslib)
library(plotly)
library(readxl)
library(DT)

source(file.path("R", "weibull_functions.R"), local = TRUE)

default_data_path <- file.path("data", "SurrogateAgeDemo.xlsx")

# Palette -------------------------------------------------------------------
# Ordinal blue ramp for condition grades (best = lighter, worst = darker)
grade_ramp   <- c("#86b6ef", "#5598e7", "#3987e5", "#256abf", "#1c5cab", "#104281", "#0d366b")
# Sequential blue ramp for heatmaps (near zero recedes toward the surface)
heat_ramp    <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
heat_scale   <- lapply(seq_along(heat_ramp), function(i) list((i - 1) / (length(heat_ramp) - 1), heat_ramp[i]))
curve_color  <- "#256abf"
accent_color <- "#d1495b"
ref_color    <- "#8a8a85"

grade_colors <- function(n) grDevices::colorRampPalette(grade_ramp)(n)

pct <- function(x, digits = 1) sprintf(paste0("%.", digits, "f%%"), 100 * x)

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
        width = 1 / 4,
        value_box("PoF at selected time", textOutput("vb_pof")),
        value_box("Reliability at selected time", textOutput("vb_rel")),
        value_box("B10 life (years)", textOutput("vb_b10")),
        value_box("Mean life (years)", textOutput("vb_mean"))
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

  # ---- Tab 2: Surrogate Age Analysis ----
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

  # ---- Tab 3: Sensitivity Analysis (placeholder) ----
  nav_panel(
    "Sensitivity Analysis",
    card(
      card_header("Sensitivity Analysis"),
      p("Coming soon. This tab will hold a sensitivity analysis of the Weibull curves.")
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
  output$vb_mean <- renderText(sprintf("%.1f", weibull_mean(beta(), eta())))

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

  # ===== Tab 2: Surrogate Age Analysis ====================================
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
}

shinyApp(ui, server)
