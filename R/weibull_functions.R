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
