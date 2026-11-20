# Weibull helper functions -------------------------------------------------
# Two-parameter Weibull: shape = beta, scale = eta.

# Cumulative probability of failure F(t) = 1 - exp(-(t / eta)^beta)
weibull_cdf <- function(t, beta, eta) {
  1 - exp(-(pmax(t, 0) / eta)^beta)
}

# Reliability (survival) R(t) = 1 - F(t)
weibull_reliability <- function(t, beta, eta) {
  exp(-(pmax(t, 0) / eta)^beta)
}

# Age at which a given cumulative PoF p is reached (e.g. p = 0.10 -> B10 life)
weibull_quantile <- function(p, beta, eta) {
  eta * (-log(1 - p))^(1 / beta)
}

# Mean life (MTTF)
weibull_mean <- function(beta, eta) {
  eta * gamma(1 + 1 / beta)
}

# Conditional PoF: probability of failing within the next `delta` years,
# given survival to age t.  [F(t + delta) - F(t)] / [1 - F(t)]
weibull_conditional_pof <- function(t, delta, beta, eta) {
  f_t  <- weibull_cdf(t, beta, eta)
  f_td <- weibull_cdf(t + delta, beta, eta)
  ifelse(f_t >= 1, 1, (f_td - f_t) / (1 - f_t))
}

# Bernard's approximation of median ranks
bernard_median_rank <- function(i, n) {
  (i - 0.3) / (n + 0.4)
}

# Median-rank regression (rank regression of Y on X)
#   x = ln(t),  y = ln(-ln(1 - F))
#   y = beta * x - beta * ln(eta)
# Returns a list with beta, eta, r_squared and the plotting-position table.
fit_weibull_mrr <- function(ages, labels = names(ages)) {
  ok <- is.finite(ages) & ages > 0
  ages <- ages[ok]
  if (is.null(labels)) labels <- seq_along(ages) else labels <- labels[ok]

  n   <- length(ages)
  ord <- order(ages)
  i   <- integer(n)
  i[ord] <- seq_len(n)

  F_rank <- bernard_median_rank(i, n)
  x <- log(ages)
  y <- log(-log(1 - F_rank))

  fit  <- stats::lm(y ~ x)
  beta <- unname(stats::coef(fit)[2])
  eta  <- unname(exp(-stats::coef(fit)[1] / beta))
  r2   <- summary(fit)$r.squared

  points <- data.frame(
    grade        = labels,
    rank         = i,
    age          = ages,
    median_rank  = F_rank,
    fitted_pof   = weibull_cdf(ages, beta, eta),
    stringsAsFactors = FALSE
  )

  list(beta = beta, eta = eta, r_squared = r2, n = n, points = points)
}

# Read the surrogate-age workbook into a wide data frame.
# First column = asset group; remaining columns = condition grades (best -> worst).
read_surrogate_ages <- function(path) {
  df <- readxl::read_excel(path, .name_repair = "minimal")
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  names(df)[1] <- "Asset.Group"
  df$Asset.Group <- trimws(as.character(df$Asset.Group))
  df <- df[!is.na(df$Asset.Group) & df$Asset.Group != "", , drop = FALSE]
  grade_cols <- names(df)[-1]
  df[grade_cols] <- lapply(df[grade_cols], function(v) suppressWarnings(as.numeric(v)))
  df
}

# Project PoF for each condition grade over a range of additional years.
# Returns a long data frame: grade, surrogate_age, years_ahead, future_age,
# pof_unconditional, pof_conditional.
project_pof <- function(ages, grades, years_ahead, beta, eta) {
  grid <- expand.grid(g = seq_along(ages), years_ahead = years_ahead)
  t0   <- ages[grid$g]
  data.frame(
    grade             = factor(grades[grid$g], levels = grades),
    surrogate_age     = t0,
    years_ahead       = grid$years_ahead,
    future_age        = t0 + grid$years_ahead,
    pof_unconditional = weibull_cdf(t0 + grid$years_ahead, beta, eta),
    pof_conditional   = weibull_conditional_pof(t0, grid$years_ahead, beta, eta),
    stringsAsFactors  = FALSE
  )
}

# One-at-a-time sensitivity of conditional PoF ------------------------------
# Varies beta (eta fixed) and eta (beta fixed) by `pct_changes` around the
# baseline, for each analysis window (years ahead) and each condition grade.
# Returns a long data frame: parameter, pct_change, window, grade, age,
# beta_used, eta_used, cond_pof.
sensitivity_run <- function(ages, grades, beta, eta,
                            windows = c(1, 3, 5, 10, 20, 50),
                            pct_changes = seq(-0.20, 0.20, by = 0.01)) {
  pct_changes <- round(pct_changes, 4)
  one_param <- function(param) {
    grid <- expand.grid(g = seq_along(ages), pct_change = pct_changes, window = windows)
    b <- if (param == "beta") beta * (1 + grid$pct_change) else rep(beta, nrow(grid))
    e <- if (param == "eta")  eta  * (1 + grid$pct_change) else rep(eta,  nrow(grid))
    data.frame(
      parameter  = param,
      pct_change = grid$pct_change,
      window     = grid$window,
      grade      = factor(grades[grid$g], levels = grades),
      age        = ages[grid$g],
      beta_used  = b,
      eta_used   = e,
      cond_pof   = weibull_conditional_pof(ages[grid$g], grid$window, b, e),
      stringsAsFactors = FALSE
    )
  }
  rbind(one_param("beta"), one_param("eta"))
}

# Per-grade summary of a sensitivity run for one window.
sensitivity_summary <- function(sens, window) {
  d <- sens[sens$window == window, ]
  out <- lapply(split(d, list(d$parameter, d$grade), drop = TRUE), function(x) {
    base <- x$cond_pof[x$pct_change == 0]
    lo   <- x$cond_pof[which.min(x$pct_change)]
    hi   <- x$cond_pof[which.max(x$pct_change)]
    data.frame(
      grade       = x$grade[1],
      parameter   = x$parameter[1],
      baseline    = base,
      pof_minus20 = lo,
      pof_plus20  = hi,
      min_pof     = min(x$cond_pof),
      max_pof     = max(x$cond_pof),
      range_pp    = max(x$cond_pof) - min(x$cond_pof),
      rel_minus20 = if (base > 0) lo / base - 1 else NA_real_,
      rel_plus20  = if (base > 0) hi / base - 1 else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  out[order(out$grade, out$parameter), , drop = FALSE]
}
