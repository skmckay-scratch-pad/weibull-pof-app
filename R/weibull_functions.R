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

# Condition grade -> surrogate age ----------------------------------------
# Two anchor ages: D- and F-.
#   A .. C   : k/12 x D-  (k = 3..9)
#   C- .. D  : k/16 x D-  (k = 13..15)
#   D-       : anchor 1
#   F+, F    : D- + 1/3 and 2/3 of (F- - D-)
#   F-       : anchor 2
#   CF       : F- + 1/3 (F- - D-)
condition_grades <- c("A", "A-", "B+", "B", "B-", "C+", "C", "C-", "D+", "D", "D-",
                      "F+", "F", "F-", "CF")

condition_rules <- function() {
  data.frame(
    grade = condition_grades,
    rule  = c("3/12 × D-", "4/12 × D-", "5/12 × D-", "6/12 × D-", "7/12 × D-",
              "8/12 × D-", "9/12 × D-", "13/16 × D-", "14/16 × D-", "15/16 × D-",
              "Anchor: age at D- PoF level",
              "D- + ⅓ (F- − D-)", "D- + ⅔ (F- − D-)",
              "Anchor: age at F- PoF level",
              "F- + ⅓ (F- − D-)"),
    # age = m_d * D- + m_f * F-
    m_d = c(3/12, 4/12, 5/12, 6/12, 7/12, 8/12, 9/12, 13/16, 14/16, 15/16, 1,
            2/3, 1/3, 0, -1/3),
    m_f = c(rep(0, 11), 1/3, 2/3, 1, 4/3),
    stringsAsFactors = FALSE
  )
}

# Surrogate age table from the two anchor ages
surrogate_age_table <- function(d_minus, f_minus) {
  r <- condition_rules()
  r$multiplier <- ifelse(r$m_f == 0, r$m_d, NA_real_)
  r$age <- r$m_d * d_minus + r$m_f * f_minus
  r
}

# Anchor ages from a Weibull curve and the PoF levels that define D- and F-
anchor_ages <- function(beta, eta, p_dminus = 1 - exp(-1), p_fminus = 0.99) {
  c(d_minus = weibull_quantile(p_dminus, beta, eta),
    f_minus = weibull_quantile(p_fminus, beta, eta))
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
# Sweeps beta over [beta_range] (eta at baseline) and eta over [eta_range]
# (beta at baseline) in `n_steps` evenly spaced values, plus the baseline value.
# Surrogate ages are held fixed.  Returns a long data frame: parameter, value,
# rel_change, is_baseline, is_low, is_high, window, grade, age, cond_pof.
sensitivity_run <- function(ages, grades, beta, eta, beta_range, eta_range,
                            windows = c(1, 3, 5, 10, 20, 50), n_steps = 41) {
  sweep_vals <- function(rng, base) {
    v <- seq(rng[1], rng[2], length.out = n_steps)
    sort(unique(c(v, base)))
  }
  one_param <- function(param) {
    base <- if (param == "beta") beta else eta
    rng  <- if (param == "beta") beta_range else eta_range
    vals <- sweep_vals(rng, base)
    grid <- expand.grid(g = seq_along(ages), v = seq_along(vals), window = windows)
    val  <- vals[grid$v]
    b <- if (param == "beta") val else rep(beta, nrow(grid))
    e <- if (param == "eta")  val else rep(eta,  nrow(grid))
    data.frame(
      parameter   = param,
      value       = val,
      rel_change  = val / base - 1,
      is_baseline = val == base,
      is_low      = grid$v == which.min(abs(vals - rng[1])),
      is_high     = grid$v == which.min(abs(vals - rng[2])),
      window      = grid$window,
      grade       = factor(grades[grid$g], levels = grades),
      age         = ages[grid$g],
      cond_pof    = weibull_conditional_pof(ages[grid$g], grid$window, b, e),
      stringsAsFactors = FALSE
    )
  }
  rbind(one_param("beta"), one_param("eta"))
}

# Per-grade summary of a sensitivity run for one window.
sensitivity_summary <- function(sens, window) {
  d <- sens[sens$window == window, ]
  out <- lapply(split(d, list(d$parameter, d$grade), drop = TRUE), function(x) {
    base <- x$cond_pof[x$is_baseline][1]
    lo   <- x$cond_pof[x$is_low][1]
    hi   <- x$cond_pof[x$is_high][1]
    data.frame(
      grade       = x$grade[1],
      parameter   = x$parameter[1],
      value_low   = x$value[x$is_low][1],
      value_high  = x$value[x$is_high][1],
      baseline    = base,
      pof_low     = lo,
      pof_high    = hi,
      min_pof     = min(x$cond_pof),
      max_pof     = max(x$cond_pof),
      range_pp    = max(x$cond_pof) - min(x$cond_pof),
      rel_low     = if (isTRUE(base > 0)) lo / base - 1 else NA_real_,
      rel_high    = if (isTRUE(base > 0)) hi / base - 1 else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  out[order(out$grade, out$parameter), , drop = FALSE]
}

# Expert elicitation -------------------------------------------------------

# Read expert-elicitation CSV: Asset.Group, Expert, Time.years, Value (PoF 0-1)
read_elicitation <- function(path) {
  df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE)
  need <- c("Asset.Group", "Expert", "Time.years", "Value")
  missing <- setdiff(need, names(df))
  if (length(missing)) stop("Missing column(s): ", paste(missing, collapse = ", "))
  df <- df[need]
  df$Asset.Group <- trimws(as.character(df$Asset.Group))
  df$Expert      <- trimws(as.character(df$Expert))
  df$Time.years  <- suppressWarnings(as.numeric(df$Time.years))
  df$Value       <- suppressWarnings(as.numeric(df$Value))
  df <- df[!is.na(df$Asset.Group) & df$Asset.Group != "" &
           is.finite(df$Time.years) & df$Time.years > 0 &
           is.finite(df$Value) & df$Value >= 0 & df$Value <= 1, , drop = FALSE]
  df
}

# Fit a 2-parameter Weibull CDF to (t, F) points by nonlinear least squares on
# the PoF scale.  Values of exactly 0 or 1 are used as-is.  Starting values come
# from a Weibull-plot regression with F clipped to [0.001, 0.999].
fit_weibull_nls <- function(t, F_obs) {
  ok <- is.finite(t) & t > 0 & is.finite(F_obs)
  t <- t[ok]; F_obs <- F_obs[ok]
  fail <- list(beta = NA_real_, eta = NA_real_, r_squared = NA_real_, sse = NA_real_,
               n = length(t), converged = FALSE)
  if (length(t) < 3 || length(unique(t)) < 2) return(fail)

  # Starting values
  Fc <- pmin(pmax(F_obs, 0.001), 0.999)
  x  <- log(t); y <- log(-log(1 - Fc))
  st <- tryCatch({
    cf <- stats::coef(stats::lm(y ~ x))
    b0 <- unname(cf[2]); e0 <- unname(exp(-cf[1] / cf[2]))
    if (!is.finite(b0) || b0 <= 0 || !is.finite(e0) || e0 <= 0) stop("bad start")
    c(log(b0), log(e0))
  }, error = function(e) c(log(2), log(stats::median(t))))

  sse_fn <- function(p) {
    f <- weibull_cdf(t, exp(p[1]), exp(p[2]))
    s <- sum((F_obs - f)^2)
    if (!is.finite(s)) 1e10 else s
  }

  # Nelder-Mead from the regression start, then polish with BFGS
  o1 <- tryCatch(stats::optim(st, sse_fn, method = "Nelder-Mead",
                              control = list(maxit = 2000, reltol = 1e-12)),
                 error = function(e) NULL)
  if (is.null(o1)) return(fail)
  o2 <- tryCatch(stats::optim(o1$par, sse_fn, method = "BFGS", control = list(maxit = 500)),
                 error = function(e) o1)
  o  <- if (o2$value <= o1$value) o2 else o1

  beta <- exp(o$par[1]); eta <- exp(o$par[2])
  sst  <- sum((F_obs - mean(F_obs))^2)
  list(beta = beta, eta = eta,
       r_squared = if (sst > 0) 1 - o$value / sst else NA_real_,
       sse = o$value, n = length(t),
       converged = is.finite(beta) && is.finite(eta) && beta > 0 && eta > 0)
}

# Resampling to bracket parameter uncertainty.  Each iteration drops 1-2
# experts at random (always keeping at least 2), then drops a random
# `drop_frac` share of the remaining points, and refits.
resample_elicitation <- function(d, n_iter = 200, drop_experts = 1:2,
                                 drop_frac = 0.20, seed = 2026) {
  n_iter  <- min(max(1, round(n_iter)), 200)
  experts <- unique(d$Expert)
  ne      <- length(experts)
  set.seed(seed)
  res <- vector("list", n_iter)
  for (it in seq_len(n_iter)) {
    k <- if (length(drop_experts) > 1) sample(drop_experts, 1) else drop_experts
    k <- max(0, min(k, ne - 2))
    dropped <- if (k > 0) sample(experts, k) else character(0)
    di <- d[!d$Expert %in% dropped, , drop = FALSE]
    n_drop <- round(drop_frac * nrow(di))
    if (n_drop > 0 && nrow(di) - n_drop >= 3) {
      di <- di[-sample(nrow(di), n_drop), , drop = FALSE]
    }
    f <- fit_weibull_nls(di$Time.years, di$Value)
    res[[it]] <- data.frame(
      iteration       = it,
      experts_dropped = paste(dropped, collapse = "; "),
      n_points        = nrow(di),
      beta            = f$beta,
      eta             = f$eta,
      r_squared       = f$r_squared,
      converged       = f$converged,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, res)
}

# Pointwise PoF percentiles across a set of (beta, eta) pairs
pof_band <- function(t, betas, etas, probs = c(0.10, 0.50, 0.90)) {
  m <- vapply(seq_along(betas), function(i) weibull_cdf(t, betas[i], etas[i]), numeric(length(t)))
  if (is.null(dim(m))) m <- matrix(m, nrow = length(t))
  q <- t(apply(m, 1, stats::quantile, probs = probs, na.rm = TRUE))
  data.frame(t = t, lo = q[, 1], mid = q[, 2], hi = q[, 3])
}

# Asset group descriptions --------------------------------------------------
# CSV columns: Asset.Group, ID, Weibull.Shape, Weibull.Scale, Asset.Type, Example
# Returns a named list (by asset group) of:
#   id, prior_beta, prior_eta, types = named list (asset type -> examples)
read_asset_descriptions <- function(path) {
  df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                        strip.white = TRUE, na.strings = c("", "NA"))
  need <- c("Asset.Group", "ID", "Weibull.Shape", "Weibull.Scale", "Asset.Type", "Example")
  missing <- setdiff(need, names(df))
  if (length(missing)) stop("Missing column(s): ", paste(missing, collapse = ", "))
  df$Asset.Group <- trimws(as.character(df$Asset.Group))
  df <- df[!is.na(df$Asset.Group) & df$Asset.Group != "", , drop = FALSE]
  groups <- unique(df$Asset.Group)
  out <- lapply(groups, function(g) {
    d <- df[df$Asset.Group == g, , drop = FALSE]
    num1 <- function(v) { v <- suppressWarnings(as.numeric(v)); v <- v[is.finite(v)]; if (length(v)) v[1] else NA_real_ }
    types <- unique(trimws(d$Asset.Type[!is.na(d$Asset.Type)]))
    list(
      id         = num1(d$ID),
      prior_beta = num1(d$Weibull.Shape),
      prior_eta  = num1(d$Weibull.Scale),
      types      = stats::setNames(lapply(types, function(t) {
        ex <- trimws(d$Example[!is.na(d$Asset.Type) & trimws(d$Asset.Type) == t])
        unique(ex[!is.na(ex) & ex != "" & tolower(ex) != "none"])
      }), types)
    )
  })
  stats::setNames(out, groups)
}
