library(fixest)
library(dbreg)

# ============================================================================
# Poisson (PPML) with fixed effects - compare with fepois
# ============================================================================

data("trade", package = "fixest")

trade_fml = Euros ~ dist_km | Origin + Destination

mod_dbglm = dbglm(
  trade_fml,
  family = poisson(),
  data = trade
)

mod_fepois = fepois(
  trade_fml,
  data = trade,
  lean = TRUE
)

fepois_coefs = row.names(mod_fepois$coeftable)

# Coefficients
expect_equal(
  coef(mod_dbglm)[fepois_coefs],
  coef(mod_fepois),
  tolerance = 1e-5
)

# Check convergence
expect_true(mod_dbglm$converged)

# ============================================================================
# Poisson without FE - compare with base glm
# ============================================================================

set.seed(42)
n = 500
sim_dat = data.frame(
  x1 = rnorm(n),
  x2 = rnorm(n)
)
sim_dat$y = rpois(n, exp(1 + 0.5 * sim_dat$x1 - 0.3 * sim_dat$x2))

mod_dbglm_nofe = dbglm(
  y ~ x1 + x2,
  family = poisson(),
  data = sim_dat
)

mod_glm = glm(y ~ x1 + x2, family = poisson(), data = sim_dat)

# Compare coefficients
expect_equal(
  coef(mod_dbglm_nofe),
  coef(mod_glm),
  tolerance = 1e-5
)

# Check convergence
expect_true(mod_dbglm_nofe$converged)

# ============================================================================
# Gamma(log) with FE - compare with feglm
# ============================================================================

aq = airquality[complete.cases(airquality), ]
# Gamma needs positive outcomes
aq$Temp_pos = aq$Temp

mod_gamma = dbglm(
  Temp_pos ~ Wind | Month,
  family = Gamma(link = "log"),
  data = aq
)

mod_gamma_fixest = feglm(
  Temp_pos ~ Wind | Month,
  family = Gamma(link = "log"),
  data = aq,
  lean = TRUE
)

gamma_coefs = row.names(mod_gamma_fixest$coeftable)

expect_equal(
  coef(mod_gamma)[gamma_coefs],
  coef(mod_gamma_fixest),
  tolerance = 1e-5
)

expect_true(mod_gamma$converged)

# ============================================================================
# Gaussian(log) with FE - compare with feglm
# ============================================================================

mod_gauss = dbglm(
  Temp_pos ~ Wind | Month,
  family = gaussian(link = "log"),
  data = aq
)

mod_gauss_fixest = feglm(
  Temp_pos ~ Wind | Month,
  family = gaussian(link = "log"),
  data = aq,
  lean = TRUE
)

gauss_coefs = row.names(mod_gauss_fixest$coeftable)

expect_equal(
  coef(mod_gauss)[gauss_coefs],
  coef(mod_gauss_fixest),
  tolerance = 1e-5
)

expect_true(mod_gauss$converged)

# ============================================================================
# Robust SEs (HC1) - compare with fixest
# ============================================================================

mod_hc1 = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  vcov = "hc1"
)

mod_fepois_hc1 = fepois(
  trade_fml,
  data = trade,
  vcov = "hc1",
  lean = TRUE
)

expect_equal(
  coef(mod_hc1)[fepois_coefs],
  coef(mod_fepois_hc1),
  tolerance = 1e-5
)

# SEs
expect_equal(
  mod_hc1$coeftable[fepois_coefs, "std.error"],
  mod_fepois_hc1$coeftable[fepois_coefs, "Std. Error"],
  tolerance = 1e-4
)

# ============================================================================
# Clustered SEs - compare with fixest
# ============================================================================

mod_cluster = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  vcov = ~Destination
)

mod_fepois_cluster = fepois(
  trade_fml,
  data = trade,
  vcov = ~Destination,
  ssc = ssc(fixef.K = "full"),
  lean = TRUE
)

expect_equal(
  coef(mod_cluster)[fepois_coefs],
  coef(mod_fepois_cluster),
  tolerance = 1e-5
)

expect_equal(
  mod_cluster$coeftable[fepois_coefs, "std.error"],
  mod_fepois_cluster$coeftable[fepois_coefs, "Std. Error"],
  tolerance = 1e-3
)

# ============================================================================
# Interaction terms
# ============================================================================

trade2 = trade
trade2$Year = factor(trade2$Year)

mod_interact = dbglm(
  Euros ~ dist_km:Year | Origin + Destination,
  family = poisson(),
  data = trade2
)

expect_true(mod_interact$converged)
expect_true(length(coef(mod_interact)) > 1)

# ============================================================================
# Separation detection (Poisson)
# ============================================================================

# Create data with separation: one FE group has all-zero y
sep_dat = data.frame(
  y = c(0, 0, 1, 2, 3, 4),
  x = c(1, 2, 1, 2, 1, 2),
  g = c("a", "a", "b", "b", "c", "c")
)

mod_sep = dbglm(
  y ~ x | g,
  family = poisson(),
  data = sep_dat,
  separation = TRUE
)

# Group "a" should be dropped (all y=0)
expect_true(mod_sep$nobs_orig < 6)
expect_true(mod_sep$converged)

# ============================================================================
# S3 methods
# ============================================================================

# coef
cf = coef(mod_dbglm)
expect_true(is.numeric(cf))
expect_true(length(cf) == length(fepois_coefs))

# vcov
v = vcov(mod_dbglm)
expect_true(is.matrix(v))
expect_true(nrow(v) == ncol(v))

# confint (uses z-quantiles)
ci = confint(mod_dbglm)
expect_true(is.matrix(ci))
expect_true(ncol(ci) == 2)
expect_true(all(ci[, 1] < ci[, 2]))

# predict
pred_response = predict(mod_dbglm, type = "response")
expect_true(is.numeric(pred_response))
expect_true(all(pred_response > 0))

pred_link = predict(mod_dbglm, type = "link")
expect_true(is.numeric(pred_link))

# tidy
td = tidy(mod_dbglm)
expect_true(is.data.frame(td))
expect_true("term" %in% names(td))
expect_true("estimate" %in% names(td))

td_ci = tidy(mod_dbglm, conf.int = TRUE)
expect_true("conf.low" %in% names(td_ci))
expect_true("conf.high" %in% names(td_ci))

# glance
gl = glance(mod_dbglm)
expect_true(is.data.frame(gl))
expect_true("deviance" %in% names(gl))
expect_true("pseudo.r.squared" %in% names(gl))
expect_true("family" %in% names(gl))
expect_true("converged" %in% names(gl))

# print
expect_silent(capture.output(print(mod_dbglm)))

# gof
gof_vals = gof(mod_dbglm)
expect_true("deviance" %in% names(gof_vals))
expect_true("pseudo_r2" %in% names(gof_vals))

# ============================================================================
# Error handling
# ============================================================================

# Unsupported family
expect_error(
  dbglm(y ~ x, family = binomial(), data = sim_dat),
  "not supported"
)

# gaussian(identity) → error pointing to dbreg
expect_error(
  dbglm(y ~ x, family = gaussian(link = "identity"), data = sim_dat),
  "dbreg"
)

# ============================================================================
# sql_only / data_only modes
# ============================================================================

invisible(capture.output({
  sql_str = dbglm(
    trade_fml,
    family = poisson(),
    data = trade,
    sql_only = TRUE
  )
}))
expect_true(is.character(sql_str))
expect_true(grepl("GROUP BY", sql_str))

dat_only = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  data_only = TRUE
)
expect_true(inherits(dat_only, "data.frame"))
expect_true("n_cell" %in% names(dat_only))
expect_true("sum_y" %in% names(dat_only))
