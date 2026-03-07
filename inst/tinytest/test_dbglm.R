library(fixest)
library(dbreg)

expect_abs_diff = function(x, y, tol) {
  expect_true(max(abs(as.numeric(x) - as.numeric(y))) < tol)
}

# ============================================================================
# Benchmarks
# ============================================================================

data("trade", package = "fixest")
trade_fml = Euros ~ dist_km | Origin + Destination

aq = airquality[complete.cases(airquality), ]
aq$Temp_pos = aq$Temp

# ============================================================================
# Poisson (PPML) with FE - compare coefficients and deviance with fixest
# ============================================================================

mod_dbglm = dbglm(
  trade_fml,
  family = poisson(),
  data = trade
)

mod_fepois = fepois(
  trade_fml,
  data = trade,
  lean = FALSE
)

fepois_coefs = row.names(mod_fepois$coeftable)

expect_abs_diff(coef(mod_dbglm)[fepois_coefs], coef(mod_fepois), 1e-6)

expect_equal(
  mod_dbglm$deviance / deviance(mod_fepois),
  1,
  tolerance = 1e-8
)

expect_true(mod_dbglm$converged)
expect_true(length(coef(mod_dbglm, fe = TRUE)) > length(coef(mod_dbglm)))

mod_dbglm_duck = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  engine = "duckdb"
)

expect_true(mod_dbglm_duck$converged)
expect_abs_diff(coef(mod_dbglm_duck)[fepois_coefs], coef(mod_fepois), 1e-6)
expect_equal(
  mod_dbglm_duck$deviance / deviance(mod_fepois),
  1,
  tolerance = 1e-8
)
expect_abs_diff(
  mod_dbglm$coeftable[fepois_coefs, "std.error"],
  mod_dbglm_duck$coeftable[fepois_coefs, "std.error"],
  1e-6
)

mod_dbglm_hybrid = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  engine = "hybrid"
)

expect_true(mod_dbglm_hybrid$converged)
expect_equal(mod_dbglm_hybrid$engine, "hybrid")
expect_equal(mod_dbglm_hybrid$hybrid_mode, "materialized")
expect_abs_diff(coef(mod_dbglm_hybrid)[fepois_coefs], coef(mod_fepois), 1e-6)
expect_equal(
  mod_dbglm_hybrid$deviance / deviance(mod_fepois),
  1,
  tolerance = 1e-8
)
expect_abs_diff(
  mod_dbglm_hybrid$coeftable[fepois_coefs, "std.error"],
  mod_dbglm_duck$coeftable[fepois_coefs, "std.error"],
  1e-6
)
expect_true(isTRUE(mod_dbglm_hybrid$fe_materialized))
expect_true(length(coef(mod_dbglm_hybrid, fe = TRUE)) > length(coef(mod_dbglm_hybrid)))

old_hybrid_limit = getOption("dbreg.hybrid_materialize_fe_limit")
options(dbreg.hybrid_materialize_fe_limit = 0L)
mod_dbglm_hybrid_nomap = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  engine = "hybrid"
)
options(dbreg.hybrid_materialize_fe_limit = old_hybrid_limit)
expect_false(isTRUE(mod_dbglm_hybrid_nomap$fe_materialized))
expect_error(
  coef(mod_dbglm_hybrid_nomap, fe = TRUE),
  "do not materialize FE coefficients"
)

# ============================================================================
# Poisson without FE - compare exactly with base glm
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

expect_abs_diff(coef(mod_dbglm_nofe), coef(mod_glm), 1e-8)

expect_abs_diff(
  mod_dbglm_nofe$coeftable[names(coef(mod_glm)), "std.error"],
  coef(summary(mod_glm))[names(coef(mod_glm)), "Std. Error"],
  1e-8
)

expect_equal(mod_dbglm_nofe$deviance, deviance(mod_glm), tolerance = 1e-8)
expect_equal(mod_dbglm_nofe$null_deviance, mod_glm$null.deviance, tolerance = 1e-8)
expect_true(mod_dbglm_nofe$converged)

# ============================================================================
# Gamma(log) and Gaussian(log) with FE - compare coefficients and deviance
# ============================================================================

mod_gamma = dbglm(
  Temp_pos ~ Wind | Month,
  family = Gamma(link = "log"),
  data = aq
)

mod_gamma_fixest = feglm(
  Temp_pos ~ Wind | Month,
  family = Gamma(link = "log"),
  data = aq,
  lean = FALSE
)

gamma_coefs = row.names(mod_gamma_fixest$coeftable)

expect_abs_diff(coef(mod_gamma)[gamma_coefs], coef(mod_gamma_fixest), 1e-6)

expect_equal(
  mod_gamma$deviance / deviance(mod_gamma_fixest),
  1,
  tolerance = 1e-8
)

expect_true(mod_gamma$converged)

mod_gauss = dbglm(
  Temp_pos ~ Wind | Month,
  family = gaussian(link = "log"),
  data = aq
)

mod_gauss_fixest = feglm(
  Temp_pos ~ Wind | Month,
  family = gaussian(link = "log"),
  data = aq,
  lean = FALSE
)

gauss_coefs = row.names(mod_gauss_fixest$coeftable)

expect_abs_diff(coef(mod_gauss)[gauss_coefs], coef(mod_gauss_fixest), 1e-6)

expect_equal(
  mod_gauss$deviance / deviance(mod_gauss_fixest),
  1,
  tolerance = 1e-8
)

expect_true(mod_gauss$converged)

# ============================================================================
# Robust and clustered vcov comparisons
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

expect_abs_diff(
  mod_hc1$coeftable[fepois_coefs, "std.error"],
  mod_fepois_hc1$coeftable[fepois_coefs, "Std. Error"],
  1e-6
)

mod_hc1_duck = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  vcov = "hc1",
  engine = "duckdb"
)

expect_abs_diff(
  mod_hc1_duck$coeftable[fepois_coefs, "std.error"],
  mod_fepois_hc1$coeftable[fepois_coefs, "Std. Error"],
  1e-6
)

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

expect_abs_diff(
  mod_cluster$coeftable[fepois_coefs, "std.error"],
  mod_fepois_cluster$coeftable[fepois_coefs, "Std. Error"],
  1e-4
)

mod_cluster_duck = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  vcov = ~Destination,
  engine = "duckdb"
)

expect_abs_diff(
  mod_cluster_duck$coeftable[fepois_coefs, "std.error"],
  mod_fepois_cluster$coeftable[fepois_coefs, "Std. Error"],
  1e-4
)

mod_gamma_hc1 = dbglm(
  Temp_pos ~ Wind | Month,
  family = Gamma(link = "log"),
  data = aq,
  vcov = "hc1"
)

mod_gamma_fixest_hc1 = feglm(
  Temp_pos ~ Wind | Month,
  family = Gamma(link = "log"),
  data = aq,
  vcov = "hetero",
  lean = TRUE
)

expect_abs_diff(
  mod_gamma_hc1$coeftable[gamma_coefs, "std.error"],
  mod_gamma_fixest_hc1$coeftable[gamma_coefs, "Std. Error"],
  1e-5
)

mod_gauss_hc1 = dbglm(
  Temp_pos ~ Wind | Month,
  family = gaussian(link = "log"),
  data = aq,
  vcov = "hc1"
)

mod_gauss_fixest_hc1 = feglm(
  Temp_pos ~ Wind | Month,
  family = gaussian(link = "log"),
  data = aq,
  vcov = "hetero",
  lean = TRUE
)

expect_abs_diff(
  mod_gauss_hc1$coeftable[gauss_coefs, "std.error"],
  mod_gauss_fixest_hc1$coeftable[gauss_coefs, "Std. Error"],
  1e-5
)

# ============================================================================
# Interaction terms and separation detection
# ============================================================================

trade2 = trade
trade2$Year = factor(trade2$Year)

mod_interact = dbglm(
  Euros ~ dist_km:Year | Origin + Destination,
  family = poisson(),
  data = trade2
)
mod_interact_fixest = fepois(
  Euros ~ dist_km:Year | Origin + Destination,
  data = trade2,
  lean = FALSE
)

expect_true(mod_interact$converged)
expect_true(length(coef(mod_interact)) > 1)
expect_false(any(grepl("^Origin|^Destination", rownames(vcov(mod_interact)))))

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

expect_true(mod_sep$nobs_orig < 6)
expect_true(mod_sep$converged)

# ============================================================================
# S3 methods
# ============================================================================

cf = coef(mod_dbglm)
expect_true(is.numeric(cf))
expect_true(length(cf) == length(fepois_coefs))

cf_all = coef(mod_dbglm, fe = TRUE)
expect_true(length(cf_all) > length(cf))

v = vcov(mod_dbglm)
expect_true(is.matrix(v))
expect_true(nrow(v) == ncol(v))
expect_equal(rownames(v), colnames(v))

ci = confint(mod_dbglm)
expect_true(is.matrix(ci))
expect_true(ncol(ci) == 2)
expect_true(all(ci[, 1] < ci[, 2]))

ci_fe = confint(mod_dbglm, fe = TRUE)
expect_true(anyNA(ci_fe))

pred_response = predict(mod_dbglm, type = "response")
expect_true(is.numeric(pred_response))
expect_true(all(pred_response > 0))

pred_link = predict(mod_dbglm, type = "link")
expect_true(is.numeric(pred_link))
expect_equal(pred_link, log(pred_response), tolerance = 1e-10)

pred_newdata = trade[1:5, c("dist_km", "Origin", "Destination")]
expect_abs_diff(
  predict(mod_dbglm, newdata = pred_newdata, type = "link"),
  predict(mod_fepois, newdata = pred_newdata, type = "link"),
  5e-5
)
expect_abs_diff(
  predict(mod_dbglm, newdata = pred_newdata, type = "response"),
  predict(mod_fepois, newdata = pred_newdata, type = "response"),
  150
)

expect_abs_diff(
  predict(mod_dbglm_duck, newdata = pred_newdata, type = "link"),
  predict(mod_fepois, newdata = pred_newdata, type = "link"),
  5e-5
)
expect_abs_diff(
  predict(mod_dbglm_duck, newdata = pred_newdata, type = "response"),
  predict(mod_fepois, newdata = pred_newdata, type = "response"),
  150
)

expect_abs_diff(
  predict(mod_dbglm_hybrid, newdata = pred_newdata, type = "link"),
  predict(mod_fepois, newdata = pred_newdata, type = "link"),
  5e-5
)
expect_abs_diff(
  predict(mod_dbglm_hybrid, newdata = pred_newdata, type = "response"),
  predict(mod_fepois, newdata = pred_newdata, type = "response"),
  150
)
expect_error(
  predict(mod_dbglm_hybrid_nomap, newdata = pred_newdata, type = "link"),
  "do not support `predict\\(newdata"
)

expect_abs_diff(
  predict(mod_dbglm_duck, data = pred_newdata, type = "link"),
  predict(mod_fepois, newdata = pred_newdata, type = "link"),
  5e-5
)
expect_abs_diff(
  predict(mod_dbglm_duck, data = pred_newdata, type = "response"),
  predict(mod_fepois, newdata = pred_newdata, type = "response"),
  150
)

pred_csv = tempfile(fileext = ".csv")
utils::write.csv(pred_newdata, pred_csv, row.names = FALSE)
on.exit(unlink(pred_csv), add = TRUE)
pred_sql = predict(
  mod_dbglm_duck,
  path = sprintf("read_csv_auto('%s')", gsub("\\\\", "/", pred_csv)),
  type = "link",
  sql_only = TRUE
)
expect_true(is.character(pred_sql))
expect_true(grepl("AS prediction", pred_sql))

pred_out_sql = predict(
  mod_dbglm_duck,
  path = sprintf("read_csv_auto('%s')", gsub("\\\\", "/", pred_csv)),
  type = "link",
  output_table = "pred_out_sql",
  sql_only = TRUE
)
expect_true(grepl("CREATE TABLE", pred_out_sql))
expect_true(grepl("pred_out_sql", pred_out_sql))

expect_error(
  predict(mod_dbglm_duck, data = pred_newdata, type = "link", output_table = "pred_temp"),
  "persistent database connection"
)

pred_interact_newdata = trade2[1:5, c("dist_km", "Year", "Origin", "Destination")]
expect_abs_diff(
  predict(mod_interact, newdata = pred_interact_newdata, type = "link"),
  predict(mod_interact_fixest, newdata = pred_interact_newdata, type = "link"),
  5e-5
)
expect_abs_diff(
  predict(mod_interact, newdata = pred_interact_newdata, type = "response"),
  predict(mod_interact_fixest, newdata = pred_interact_newdata, type = "response"),
  150
)

set.seed(123)
fac_dat = data.frame(
  x = rnorm(300),
  g = factor(sample(c("a", "b", "c"), 300, replace = TRUE))
)
g_effect = c(a = 0, b = 0.25, c = -0.10)
fac_dat$y = rpois(300, exp(0.4 + 0.3 * fac_dat$x + g_effect[as.character(fac_dat$g)]))

mod_factor = dbglm(
  y ~ x + g,
  family = poisson(),
  data = fac_dat
)
mod_factor_glm = glm(
  y ~ x + g,
  family = poisson(),
  data = fac_dat
)
pred_factor_newdata = data.frame(
  x = c(-0.5, 0.25, 0.75),
  g = factor(c("a", "b", "c"), levels = levels(fac_dat$g))
)
expect_abs_diff(
  predict(mod_factor, newdata = pred_factor_newdata, type = "link"),
  predict(mod_factor_glm, newdata = pred_factor_newdata, type = "link"),
  1e-8
)
expect_abs_diff(
  predict(mod_factor, newdata = pred_factor_newdata, type = "response"),
  predict(mod_factor_glm, newdata = pred_factor_newdata, type = "response"),
  1e-8
)

expect_error(
  predict(mod_dbglm, newdata = pred_newdata["dist_km"]),
  "missing required variables"
)

td = tidy(mod_dbglm)
expect_true(is.data.frame(td))
expect_true("term" %in% names(td))
expect_true("estimate" %in% names(td))

td_ci = tidy(mod_dbglm, conf.int = TRUE)
expect_true("conf.low" %in% names(td_ci))
expect_true("conf.high" %in% names(td_ci))

gl = glance(mod_dbglm)
expect_true(is.data.frame(gl))
expect_true("deviance" %in% names(gl))
expect_true("pseudo.r.squared" %in% names(gl))
expect_true("family" %in% names(gl))
expect_true("converged" %in% names(gl))

expect_silent(capture.output(print(mod_dbglm)))
expect_silent(capture.output(print(mod_dbglm, fe = TRUE)))

gof_vals = gof(mod_dbglm)
expect_true("deviance" %in% names(gof_vals))
expect_true("pseudo_r2" %in% names(gof_vals))

# ============================================================================
# Error handling
# ============================================================================

expect_error(
  dbglm(y ~ x1, family = binomial(), data = sim_dat),
  "not supported"
)

expect_error(
  dbglm(y ~ x1, family = gaussian(link = "identity"), data = sim_dat),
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
expect_true(grepl("sum_y_sq", sql_str, ignore.case = TRUE))
expect_true(grepl("sum_y_log_y", sql_str, ignore.case = TRUE))

dat_only = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  data_only = TRUE
)

expect_true(inherits(dat_only, "data.frame"))
expect_true("n_cell" %in% names(dat_only))
expect_true("sum_y" %in% names(dat_only))
expect_true("sum_y_sq" %in% names(dat_only))
expect_true("sum_y_log_y" %in% names(dat_only))

# ============================================================================
# Pre-fit diagnostics
# ============================================================================

diag_glm = dbglm_diagnostics(
  trade_fml,
  family = poisson(),
  data = trade
)

expect_true(inherits(diag_glm, "dbglm_diagnostics"))
expect_equal(diag_glm$compressed_rows, 210)
expect_equal(diag_glm$original_rows, nrow(trade))
expect_equal(diag_glm$compression_ratio, 210 / nrow(trade), tolerance = 1e-12)
expect_equal(diag_glm$p_slope, 2)
expect_equal(diag_glm$p_fe, 28)
expect_equal(diag_glm$p_total, 30)
expect_true(is.data.frame(diag_glm$fe_levels))
expect_equal(diag_glm$fe_levels$n_levels, c(15L, 15L))
expect_true(diag_glm$dense_dummy_gib > diag_glm$dense_slope_gib)
expect_true(grepl("COUNT\\(\\*\\) AS compressed_rows", diag_glm$diagnostic_query))
expect_equal(diag_glm$backend, "duckdb")
expect_equal(diag_glm$recommended_engine, "r")
expect_silent(capture.output(print(diag_glm)))

mod_auto = dbglm(
  trade_fml,
  family = poisson(),
  data = trade,
  engine = "auto"
)
expect_equal(mod_auto$engine, "r")
expect_abs_diff(coef(mod_auto)[fepois_coefs], coef(mod_dbglm)[fepois_coefs], 1e-8)

auto_verbose_out = capture.output(
  mod_auto_verbose <- dbglm(
    trade_fml,
    family = poisson(),
    data = trade,
    engine = "auto",
    verbose = TRUE
  ),
  type = "message"
)
expect_equal(mod_auto_verbose$engine, "r")
expect_true(any(grepl("\\[dbglm\\] Pre-fit diagnostics", auto_verbose_out)))
expect_true(any(grepl("Observations: 38,325 \\(original\\) \\| 210 \\(compressed\\)", auto_verbose_out)))
expect_true(any(grepl("Compression ratio: 0\\.005479", auto_verbose_out)))
expect_true(any(grepl("Parameters: slope=2 \\| FE=28 \\| total=30", auto_verbose_out)))
expect_true(any(grepl("Selected engine: r", auto_verbose_out)))

r_verbose_out = capture.output(
  mod_r_verbose <- dbglm(
    trade_fml,
    family = poisson(),
    data = trade,
    engine = "r",
    verbose = TRUE
  ),
  type = "message"
)
expect_equal(mod_r_verbose$engine, "r")
expect_true(any(grepl("\\[dbglm\\] Pre-fit diagnostics", r_verbose_out)))
expect_true(any(grepl("Selected engine: r", r_verbose_out)))
expect_false(any(grepl("Recommended engine:", r_verbose_out)))
expect_true(any(grepl("\\[dbglm\\]\\[r\\] iter=", r_verbose_out)))
expect_true(any(grepl("beta=\\{", r_verbose_out)))
expect_true(any(grepl("timings\\[", r_verbose_out)))

duck_verbose_out = capture.output(
  mod_duck_verbose <- dbglm(
    trade_fml,
    family = poisson(),
    data = trade,
    engine = "duckdb",
    verbose = TRUE
  ),
  type = "message"
)
expect_equal(mod_duck_verbose$engine, "duckdb")
expect_true(any(grepl("\\[dbglm\\] Pre-fit diagnostics", duck_verbose_out)))
expect_true(any(grepl("Selected engine: duckdb", duck_verbose_out)))
expect_true(any(grepl("Recommended engine: r", duck_verbose_out)))
expect_true(any(grepl("\\[dbglm\\]\\[duckdb\\] iter=", duck_verbose_out)))
expect_true(any(grepl("beta=\\{", duck_verbose_out)))
expect_true(any(grepl("timings\\[", duck_verbose_out)))
