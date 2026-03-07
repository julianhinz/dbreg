#' Run a GLM on a database backend
#'
#' @md
#' @description
#' Leverages database backends to run generalized linear models (GLM) on very
#' large datasets, using compressed data (SQL GROUP BY) and iteratively
#' reweighted least squares (IRLS). Supports Poisson, Gamma, and Gaussian
#' families with log link. Fixed effects are updated via closed-form
#' first-order conditions at each IRLS step.
#'
#' @param fml A \code{\link[stats]{formula}} representing the relation to be
#' estimated. Fixed effects should be included after a pipe, e.g
#' `fml = y ~ x1 + x2 | fe1 + fe2`. Interaction terms are supported using
#' standard R syntax.
#' @param family A \code{\link[stats]{family}} object specifying the GLM family
#' and link function. Supported: `poisson(link = "log")`,
#' `Gamma(link = "log")`, `gaussian(link = "log")`.
#' @param conn Database connection. See \code{\link{dbreg}} for details.
#' @param table,data,path Data source arguments. See \code{\link{dbreg}}.
#' @param vcov Character string or formula for variance-covariance type.
#' Options: `"iid"` (default), `"hc1"`, or a one-sided formula like
#' `~cluster_var` for cluster-robust standard errors.
#' @param cluster Optional clustering variable. See \code{\link{dbreg}}.
#' @param engine Character string controlling where the compressed GLM is
#' solved. \code{"r"} (default) pulls the compressed table into R and runs IRLS
#' there. \code{"duckdb"} keeps the compressed problem in DuckDB. \code{"auto"}
#' runs pre-fit diagnostics and chooses between the two engines.
#' @param tolerance Convergence tolerance for IRLS. Default is `1e-8`.
#' @param max_iterations Maximum IRLS iterations. Default is `250`.
#' @param separation Logical. If `TRUE` (default), detect and handle
#' separation in Poisson models by dropping fixed effect groups with all-zero
#' outcomes.
#' @param drop_missings Logical. Drop incomplete cases? Default is `TRUE`.
#' @param sql_only Logical. Return the SQL query string only? Default is `FALSE`.
#' @param data_only Logical. Return the compressed dataset only? Default is `FALSE`.
#' @param verbose Logical. Print progress messages? Default is `FALSE`.
#'
#' @return A list of class `"dbglm"` containing coefficients, variance-covariance
#' matrix, deviance, and other model information.
#'
#' @importFrom stats pnorm qnorm poisson Gamma gaussian family
#'
#' @examples
#' data("trade", package = "fixest")
#' # Poisson (PPML) with fixed effects
#' mod = dbglm(Euros ~ dist_km | Origin + Destination, family = poisson(), data = trade)
#' mod
#' coef(mod)
#' @export
dbglm = function(
  fml,
  family = poisson(),
  conn = NULL,
  table = NULL,
  data = NULL,
  path = NULL,
  vcov = "iid",
  cluster = NULL,
  engine = c("r", "duckdb", "hybrid", "auto"),
  tolerance = 1e-8,
  max_iterations = 250L,
  separation = TRUE,
  drop_missings = TRUE,
  sql_only = FALSE,
  data_only = FALSE,
  verbose = getOption("dbreg.verbose", FALSE)
) {

  verbose = isTRUE(verbose)
  engine = match.arg(engine)

  # Validate family
  fam_info = validate_family(family)

  # Parse vcov/cluster
  vcov_parsed = parse_vcov_args(vcov, cluster)
  vcov_type = vcov_parsed$vcov_type
  cluster_var = vcov_parsed$cluster_var

  # Set up DB connection
  db_setup = setup_db_connection(conn, table, data, path, caller = "dbglm")
  conn = db_setup$conn
  own_conn = db_setup$own_conn
  from_statement = db_setup$from_statement

  on.exit({
    if (own_conn && DBI::dbIsValid(conn)) DBI::dbDisconnect(conn)
  })

  # Parse formula
  fml_parsed = parse_regression_formula(fml)
  fml = fml_parsed$fml
  yvar = fml_parsed$yvar
  xvars = fml_parsed$xvars
  term_labels = fml_parsed$term_labels
  has_interactions = fml_parsed$has_interactions
  fe = fml_parsed$fe

  # Filter missings
  if (isTRUE(drop_missings)) {
    if (grepl("WHERE|LIMIT|ORDER\\s+BY|GROUP\\s+BY|HAVING", from_statement, ignore.case = TRUE)) {
      from_statement = glue("FROM (SELECT * {from_statement}) AS subq")
    }
    from_statement = glue(
      "{from_statement}\n",
      "WHERE {yvar} IS NOT NULL\n",
      "AND {paste(xvars, collapse = ' IS NOT NULL AND ')} IS NOT NULL"
    )
    if (!is.null(fe)) {
      from_statement = glue(
        "{from_statement}\n",
        "AND {paste(fe, collapse = ' IS NOT NULL AND ')} IS NOT NULL"
      )
    }
  }

  diagnostics = NULL
  if (!(sql_only || data_only) && (verbose || engine == "auto")) {
    diagnostics = collect_dbglm_diagnostics(
      conn = conn,
      from_statement = from_statement,
      fml = fml,
      yvar = yvar,
      xvars = xvars,
      term_labels = term_labels,
      has_interactions = has_interactions,
      fe = fe,
      fam_info = fam_info,
      verbose = verbose
    )
  }

  if (!is.null(diagnostics) && verbose) {
    selected_engine = if (engine == "auto") diagnostics$recommended_engine else engine
    emit_dbglm_prefit_diagnostics(
      diagnostics = diagnostics,
      selected_engine = selected_engine
    )
  }

  if (engine == "auto" && !(sql_only || data_only)) {
    engine = diagnostics$recommended_engine
  }

  if (engine == "duckdb" && !(sql_only || data_only)) {
    return(dbglm_duckdb(
      fml = fml,
      fam_info = fam_info,
      conn = conn,
      from_statement = from_statement,
      data = data,
      yvar = yvar,
      xvars = xvars,
      term_labels = term_labels,
      has_interactions = has_interactions,
      fe = fe,
      vcov_type = vcov_type,
      cluster_var = cluster_var,
      tolerance = tolerance,
      max_iterations = max_iterations,
      separation = separation,
      verbose = verbose
    ))
  }

  if (engine == "hybrid" && !(sql_only || data_only)) {
    return(dbglm_hybrid(
      fml = fml,
      fam_info = fam_info,
      conn = conn,
      from_statement = from_statement,
      data = data,
      yvar = yvar,
      xvars = xvars,
      term_labels = term_labels,
      has_interactions = has_interactions,
      fe = fe,
      vcov_type = vcov_type,
      cluster_var = cluster_var,
      tolerance = tolerance,
      max_iterations = max_iterations,
      separation = separation,
      verbose = verbose
    ))
  }

  # Compress via SQL
  compressed = compress_for_glm(
    from_statement = from_statement,
    conn = conn,
    yvar = yvar,
    xvars = xvars,
    term_labels = term_labels,
    has_interactions = has_interactions,
    fe = fe,
    fml = fml,
    fam_info = fam_info,
    sql_only = sql_only,
    verbose = verbose
  )

  if (sql_only) {
    cat(compressed)
    return(invisible(compressed))
  }

  compressed_dat = compressed$data
  query_string = compressed$query_string
  xvar_names = compressed$xvar_names
  nobs_orig = sum(compressed_dat$n_cell)
  nobs_comp = nrow(compressed_dat)

  if (data_only) return(compressed_dat)

  

  # Factorize FE columns
  if (length(fe)) {
    for (f in fe) {
      compressed_dat[[f]] = factor(compressed_dat[[f]])
    }
  }

  prediction_spec = prepare_dbglm_prediction_spec(
    fml = fml,
    fe = fe,
    data = data,
    compressed_dat = compressed_dat
  )

  # Separation detection (Poisson only)
  if (isTRUE(separation) && fam_info$family == "poisson" && length(fe)) {
    sep_result = detect_separation(compressed_dat, fe, fam_info)
    if (sep_result$n_separated > 0) {
      if (verbose) {
        message(sprintf(
          "[dbglm] %d observation(s) removed due to separation (%d FE group(s))",
          sep_result$n_removed, sep_result$n_separated
        ))
      }
      compressed_dat = sep_result$data
      nobs_orig = nobs_orig - sep_result$n_removed
      nobs_comp = nrow(compressed_dat)
    }
  }

  # Guard: no data left after separation
  if (nrow(compressed_dat) == 0) {
    stop("[dbglm] No observations remaining after separation detection. All FE groups have zero outcomes.", call. = FALSE)
  }

  # Build the slope design. Fixed effects are concentrated out everywhere else.
  design_vars = if (has_interactions) xvar_names else xvars
  X = build_glm_design(compressed_dat, design_vars)

  # Detect and handle collinearity after absorbing fixed effects from the slope design.
  X_abs_prelim = absorb_matrix_by_fe(
    M = X,
    compressed_dat = compressed_dat,
    fe = fe,
    weights = compressed_dat$n_cell
  )$residual
  XtX_prelim = crossprod(X_abs_prelim * sqrt(compressed_dat$n_cell))
  Xty_prelim = crossprod(X_abs_prelim, compressed_dat$sum_y)
  collin = detect_collinearity(XtX_prelim, Xty_prelim, verbose = verbose)
  if (length(collin$drop_names)) {
    keep_idx = match(collin$keep_names, colnames(X))
    X = X[, keep_idx, drop = FALSE]
  }
  collin_vars = collin$drop_names

  # Run IRLS
  irls_result = irls_on_compressed(
    compressed_dat = compressed_dat,
    X = X,
    fam_info = fam_info,
    fe = fe,
    tolerance = tolerance,
    max_iterations = max_iterations,
    verbose = verbose,
    nobs_orig = nobs_orig
  )

  normalized = normalize_glm_parameters(
    betahat = irls_result$betahat,
    alpha = irls_result$alpha,
    compressed_dat = compressed_dat,
    fe = fe
  )
  betahat_std = normalized$betahat
  fe_vector = normalized$fe_vector
  coef_full = normalized$coef_full
  p_full = compute_glm_parameter_count(X, compressed_dat, fe)

  # Compute vcov
  vcov_result = compute_glm_vcov(
    vcov_type = vcov_type,
    X = X,
    compressed_dat = compressed_dat,
    fam_info = fam_info,
    mu = irls_result$mu,
    nobs_orig = nobs_orig,
    df_res = max(nobs_orig - p_full, 1),
    deviance = irls_result$deviance,
    W_diag = irls_result$W_diag,
    conn = conn,
    from_statement = from_statement,
    fe = fe,
    xvar_names = xvar_names,
    has_interactions = has_interactions,
    cluster_var = cluster_var,
    yvar = yvar
  )

  vcov_mat = vcov_result$vcov_mat

  # Coefficient table with z-values
  coefs = as.numeric(betahat_std)
  names(coefs) = rownames(betahat_std)
  ses = sqrt(diag(vcov_mat))
  zvals = coefs / ses
  pvals = 2 * pnorm(-abs(zvals))
  coeftable = cbind(
    estimate = coefs, std.error = ses, statistic = zvals, p.values = pvals
  )
  rownames(coeftable) = names(coefs)

  # Coefficient names for xvars (excluding intercept and FE dummies)
  all_coef_names = rownames(coeftable)
  all_coef_names = all_coef_names[all_coef_names != "(Intercept)"]
  design_pattern = paste0("^(", paste(standardize_coef_names(design_vars), collapse = "|"), ")")
  coef_names = all_coef_names[grepl(design_pattern, all_coef_names)]

  if (length(fe)) {
    if (length(fe_vector)) {
      fe_ct = cbind(
        estimate = as.numeric(fe_vector),
        std.error = rep(NA_real_, length(fe_vector)),
        statistic = rep(NA_real_, length(fe_vector)),
        p.values = rep(NA_real_, length(fe_vector))
      )
      rownames(fe_ct) = names(fe_vector)
      colnames(fe_ct) = colnames(coeftable)
      coeftable = rbind(coeftable, fe_ct)
    }
  }

  # Null deviance (intercept-only model)
  null_deviance = compute_null_deviance(compressed_dat, fam_info, nobs_orig)

  # Pseudo R2 (McFadden)
  pseudo_r2 = 1 - irls_result$deviance / null_deviance

  result = list(
    coeftable = coeftable,
    vcov = vcov_mat,
    family = fam_info,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvars),
    fe = fe,
    nobs = nobs_comp,
    nobs_orig = nobs_orig,
    df_residual = max(nobs_orig - p_full, 1),
    deviance = irls_result$deviance,
    null_deviance = null_deviance,
    pseudo_r2 = pseudo_r2,
    n_iter = irls_result$n_iter,
    converged = irls_result$converged,
    query_string = query_string,
    compression_ratio = nobs_comp / max(nobs_orig, 1),
    data = compressed_dat,
    mu = irls_result$mu,
    eta = irls_result$eta,
    betahat = betahat_std,
    coef_full = coef_full,
    alpha = normalized$alpha,
    predict_formula = prediction_spec$formula,
    predict_slope_formula = prediction_spec$slope_formula,
    predict_xlevels = prediction_spec$xlevels,
    predict_contrasts = prediction_spec$contrasts,
    collin.var = standardize_coef_names(collin_vars),
    coef_names = coef_names,
    engine = "r"
  )

  class(result) = c("dbglm", class(result))
  result
}


#' Diagnose a database-backed GLM before fitting
#'
#' @description
#' Computes pre-fit diagnostics for a prospective `dbglm()` call without
#' running IRLS. The helper reports the compressed row count, fixed-effect
#' cardinalities, the absorbed parameter count, and rough dense-matrix memory
#' equivalents.
#'
#' @param fml A \code{\link[stats]{formula}} for the GLM, including optional
#' fixed effects after `|`.
#' @param family A \code{\link[stats]{family}} object. Must be supported by
#' \code{\link{dbglm}}.
#' @param conn Database connection. See \code{\link{dbreg}}.
#' @param table,data,path Data source arguments. See \code{\link{dbreg}}.
#' @param drop_missings Logical. Drop incomplete cases before diagnostics?
#' Default is `TRUE`.
#' @param verbose Logical. Print progress messages? Default is `FALSE`.
#'
#' @return A list of class `"dbglm_diagnostics"`.
#' @export
dbglm_diagnostics = function(
  fml,
  family = poisson(),
  conn = NULL,
  table = NULL,
  data = NULL,
  path = NULL,
  drop_missings = TRUE,
  verbose = getOption("dbreg.verbose", FALSE)
) {
  verbose = isTRUE(verbose)
  fam_info = validate_family(family)

  db_setup = setup_db_connection(conn, table, data, path, caller = "dbglm_diagnostics")
  conn = db_setup$conn
  own_conn = db_setup$own_conn
  from_statement = db_setup$from_statement

  on.exit({
    if (own_conn && DBI::dbIsValid(conn)) DBI::dbDisconnect(conn)
  })

  fml_parsed = parse_regression_formula(fml)
  fml = fml_parsed$fml
  yvar = fml_parsed$yvar
  xvars = fml_parsed$xvars
  term_labels = fml_parsed$term_labels
  fe = fml_parsed$fe

  if (isTRUE(drop_missings)) {
    if (grepl("WHERE|LIMIT|ORDER\\s+BY|GROUP\\s+BY|HAVING", from_statement, ignore.case = TRUE)) {
      from_statement = glue("FROM (SELECT * {from_statement}) AS subq")
    }
    from_statement = glue(
      "{from_statement}\n",
      "WHERE {yvar} IS NOT NULL\n",
      "AND {paste(xvars, collapse = ' IS NOT NULL AND ')} IS NOT NULL"
    )
    if (!is.null(fe)) {
      from_statement = glue(
        "{from_statement}\n",
        "AND {paste(fe, collapse = ' IS NOT NULL AND ')} IS NOT NULL"
      )
    }
  }

  result = collect_dbglm_diagnostics(
    conn = conn,
    from_statement = from_statement,
    fml = fml,
    yvar = yvar,
    xvars = xvars,
    term_labels = term_labels,
    has_interactions = fml_parsed$has_interactions,
    fe = fe,
    fam_info = fam_info,
    verbose = verbose
  )

  class(result) = c("dbglm_diagnostics", class(result))
  result
}


#' Collect pre-fit dbglm diagnostics
#' @keywords internal
collect_dbglm_diagnostics = function(
  conn,
  from_statement,
  fml,
  yvar,
  xvars,
  term_labels,
  has_interactions,
  fe,
  fam_info,
  verbose
) {
  compression_query = compress_for_glm(
    from_statement = from_statement,
    conn = conn,
    yvar = yvar,
    xvars = xvars,
    term_labels = term_labels,
    has_interactions = has_interactions,
    fe = fe,
    fml = fml,
    fam_info = fam_info,
    sql_only = TRUE,
    verbose = verbose
  )

  diag_select = c(
    "COUNT(*) AS compressed_rows",
    "SUM(n_cell) AS original_rows"
  )
  if (length(fe)) {
    fe_select = vapply(
      fe,
      function(f) sprintf("COUNT(DISTINCT %s) AS n_levels__%s", f, f),
      character(1)
    )
    diag_select = c(diag_select, fe_select)
  }
  diagnostic_query = paste0(
    "SELECT\n  ",
    paste(diag_select, collapse = ",\n  "),
    "\nFROM (\n",
    compression_query,
    "\n) AS compressed"
  )

  if (verbose) message("[dbglm] Executing diagnostics SQL\n")
  diag_df = DBI::dbGetQuery(conn, diagnostic_query)

  compressed_rows = as.numeric(diag_df$compressed_rows[[1]])
  original_rows = as.numeric(diag_df$original_rows[[1]])
  compression_ratio = compressed_rows / max(original_rows, 1)

  fe_levels = data.frame(
    fe = if (is.null(fe)) character(0) else fe,
    n_levels = integer(length(fe)),
    stringsAsFactors = FALSE
  )
  if (length(fe)) {
    fe_levels$n_levels = vapply(
      fe,
      function(f) as.integer(diag_df[[paste0("n_levels__", f)]][[1]]),
      integer(1)
    )
  }

  rhs_formula = formula(fml, lhs = 0, rhs = 1)
  rhs_terms = terms(rhs_formula)
  slope_design = sql_model_matrix(
    rhs_formula,
    conn = conn,
    table = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE),
    expand = "all",
    fe_vars = fe
  )

  p_slope = attr(rhs_terms, "intercept") + length(slope_design$col_names)
  p_fe = if (nrow(fe_levels)) sum(pmax(fe_levels$n_levels - 1L, 0L)) else 0L
  p_total = p_slope + p_fe

  dense_slope_bytes = compressed_rows * p_slope * 8
  dense_dummy_bytes = compressed_rows * p_total * 8
  backend = detect_backend(conn)$name
  recommendation = recommend_dbglm_engine(
    backend = backend,
    compressed_rows = compressed_rows,
    compression_ratio = compression_ratio,
    dense_slope_gib = dense_slope_bytes / 1024^3
  )

  list(
    family = fam_info,
    fml = fml,
    yvar = yvar,
    xvars = xvars,
    fe = fe,
    backend = backend,
    original_rows = original_rows,
    compressed_rows = compressed_rows,
    compression_ratio = compression_ratio,
    fe_levels = fe_levels,
    p_slope = p_slope,
    p_fe = p_fe,
    p_total = p_total,
    dense_slope_bytes = dense_slope_bytes,
    dense_slope_gib = dense_slope_bytes / 1024^3,
    dense_dummy_bytes = dense_dummy_bytes,
    dense_dummy_gib = dense_dummy_bytes / 1024^3,
    compression_query = compression_query,
    diagnostic_query = diagnostic_query,
    recommended_engine = recommendation$engine,
    recommended_reason = recommendation$reason
  )
}


#' Recommend a dbglm engine from pre-fit diagnostics
#' @keywords internal
recommend_dbglm_engine = function(backend, compressed_rows, compression_ratio, dense_slope_gib) {
  if (!identical(backend, "duckdb")) {
    return(list(
      engine = "r",
      reason = "DuckDB engine is only available on DuckDB connections."
    ))
  }

  if (!is.finite(compressed_rows) || compressed_rows <= 0) {
    return(list(
      engine = "r",
      reason = "Compressed problem is empty."
    ))
  }

  if (dense_slope_gib >= 1 || compressed_rows >= 2e7) {
    return(list(
      engine = "duckdb",
      reason = sprintf(
        "compressed problem is large (%.0f rows, %.3f GiB dense slope equivalent).",
        compressed_rows,
        dense_slope_gib
      )
    ))
  }

  list(
    engine = "r",
    reason = "Compressed problem is small enough that the in-R engine should be faster."
  )
}


#' Emit a concise pre-fit dbglm diagnostics summary
#' @keywords internal
emit_dbglm_prefit_diagnostics = function(diagnostics, selected_engine = NULL) {
  lines = c(
    "[dbglm] Pre-fit diagnostics",
    sprintf(
      "[dbglm] Observations: %s (original) | %s (compressed)",
      prettyNum(diagnostics$original_rows, big.mark = ","),
      prettyNum(diagnostics$compressed_rows, big.mark = ",")
    ),
    sprintf("[dbglm] Compression ratio: %.6f", diagnostics$compression_ratio),
    sprintf(
      "[dbglm] Parameters: slope=%s | FE=%s | total=%s",
      prettyNum(diagnostics$p_slope, big.mark = ","),
      prettyNum(diagnostics$p_fe, big.mark = ","),
      prettyNum(diagnostics$p_total, big.mark = ",")
    )
  )

  if (!is.null(selected_engine)) {
    lines = c(lines, sprintf("[dbglm] Selected engine: %s", selected_engine))
    if (!is.null(diagnostics$recommended_engine) && nzchar(diagnostics$recommended_engine)) {
      if (identical(selected_engine, diagnostics$recommended_engine)) {
        lines[[length(lines)]] = sprintf(
          "[dbglm] Selected engine: %s (%s)",
          selected_engine,
          diagnostics$recommended_reason
        )
      } else {
        lines = c(
          lines,
          sprintf(
            "[dbglm] Recommended engine: %s (%s)",
            diagnostics$recommended_engine,
            diagnostics$recommended_reason
          )
        )
      }
    }
  }

  message(paste(lines, collapse = "\n"))
  invisible(diagnostics)
}


#' Format slope coefficients for dbglm verbose iteration logs
#' @keywords internal
format_dbglm_coef_log = function(beta, max_terms = 5L) {
  beta_names = names(beta)
  beta = as.numeric(beta)
  if (is.null(beta_names)) {
    beta_names = paste0("b", seq_along(beta))
  }

  keep = seq_len(min(length(beta), max_terms))
  pieces = vapply(
    keep,
    function(i) sprintf("%s=%s", beta_names[[i]], formatC(beta[[i]], digits = 6, format = "fg", flag = "-")),
    character(1)
  )
  if (length(beta) > max_terms) {
    pieces = c(pieces, sprintf("...(+%d)", length(beta) - max_terms))
  }
  paste(pieces, collapse = ", ")
}


#' Emit one dbglm IRLS iteration log line
#' @keywords internal
emit_dbglm_iteration_log = function(engine, iter, deviance, rel_change, beta, step_times, fe_sweeps = 0L) {
  rel_str = if (is.finite(rel_change)) {
    formatC(rel_change, digits = 6, format = "e")
  } else {
    "NA"
  }
  time_str = paste(
    sprintf(
      "%s=%ss",
      names(step_times),
      formatC(as.numeric(step_times), digits = 3, format = "f")
    ),
    collapse = ", "
  )

  message(sprintf(
    "[dbglm][%s] iter=%d dev=%s rel_change=%s fe_sweeps=%d beta={%s} timings[%s]",
    engine,
    iter,
    formatC(deviance, digits = 10, format = "e"),
    rel_str,
    as.integer(fe_sweeps),
    format_dbglm_coef_log(beta),
    time_str
  ))
  invisible(NULL)
}


#' Map supported GLM families to compact integer codes
#' @keywords internal
glm_family_code = function(fam_info) {
  switch(
    fam_info$family,
    "poisson" = 1L,
    "Gamma" = 2L,
    "gaussian" = 3L,
    stop("Unsupported family for hybrid GLM engine.", call. = FALSE)
  )
}


#' Default chunk size for hybrid dbglm streaming
#' @keywords internal
dbglm_chunk_size = function() {
  as.integer(getOption("dbreg.glm_chunk_size", 100000L))
}


#' Stream a DuckDB query in chunks
#' @keywords internal
duckdb_stream_query = function(conn, query, chunk_size, callback) {
  res = DBI::dbSendQuery(conn, query)
  on.exit(DBI::dbClearResult(res), add = TRUE)

  repeat {
    chunk = DBI::dbFetch(res, n = chunk_size)
    if (!nrow(chunk)) {
      break
    }
    callback(chunk)
  }

  invisible(NULL)
}


#' Convert a chunk of FE id columns to an integer matrix
#' @keywords internal
chunk_fe_id_matrix = function(chunk, fe_id_cols) {
  if (!length(fe_id_cols)) {
    return(matrix(integer(0), nrow = nrow(chunk), ncol = 0L))
  }
  mat = do.call(cbind, lapply(chunk[fe_id_cols], as.integer))
  if (is.null(dim(mat))) {
    dim(mat) = c(length(mat), 1L)
  }
  storage.mode(mat) = "integer"
  mat
}


#' Fetch ordered FE level labels from DuckDB level tables
#' @keywords internal
duckdb_fetch_fe_levels_from_tables = function(conn, level_tables) {
  levels = setNames(vector("list", length(level_tables)), names(level_tables))
  for (f in names(level_tables)) {
    dat = DBI::dbGetQuery(
      conn,
      sprintf("SELECT level FROM %s ORDER BY fe_id", level_tables[[f]])
    )
    levels[[f]] = as.character(dat$level)
  }
  levels
}


#' Normalize hybrid GLM slope/intercept parameters without FE materialization
#' @keywords internal
normalize_glm_parameters_hybrid = function(betahat, alpha, fe) {
  betahat = as.matrix(betahat)
  rownames(betahat) = standardize_coef_names(rownames(betahat))
  alpha_norm = alpha

  if (length(fe)) {
    intercept_idx = match("(Intercept)", rownames(betahat))
    if (!is.na(intercept_idx)) {
      for (f in fe) {
        if (!length(alpha_norm[[f]])) next
        shift = alpha_norm[[f]][[1]]
        alpha_norm[[f]] = alpha_norm[[f]] - shift
        betahat[intercept_idx, 1] = betahat[intercept_idx, 1] + shift
      }
    }
  }

  list(
    betahat = betahat,
    alpha = alpha_norm,
    fe_vector = setNames(numeric(0), character(0)),
    coef_full = betahat
  )
}


#' Decide whether hybrid FE coefficients should be materialized
#' @keywords internal
should_materialize_hybrid_fe = function(fe_counts) {
  total_levels = sum(as.numeric(fe_counts))
  total_levels <= as.numeric(getOption("dbreg.hybrid_materialize_fe_limit", 1e6))
}


#' Estimate the size of a materialized hybrid working set
#' @keywords internal
estimate_hybrid_working_set_gib = function(n_rows, p_slope, n_fe, fam_info) {
  aux_cols = switch(
    fam_info$family,
    "poisson" = 1L,
    "Gamma" = 2L,
    "gaussian" = 1L
  )
  raw_bytes = n_rows * (
    p_slope * 8 +
      n_fe * 4 +
      (2L + aux_cols) * 8
  )
  # Materialization passes through a data.frame before becoming compact matrices.
  (raw_bytes * 2.5) / 1024^3
}


#' Decide whether hybrid should materialize the compressed problem in memory
#' @keywords internal
should_materialize_hybrid_working_set = function(n_rows, p_slope, n_fe, fam_info) {
  gib = estimate_hybrid_working_set_gib(
    n_rows = n_rows,
    p_slope = p_slope,
    n_fe = n_fe,
    fam_info = fam_info
  )
  row_limit = as.numeric(getOption("dbreg.hybrid_rows_limit", 5e6))
  gib_limit = as.numeric(getOption("dbreg.hybrid_working_gib_limit", 1.25))
  list(
    use_materialized = is.finite(gib) && n_rows <= row_limit && gib <= gib_limit,
    estimated_gib = gib,
    row_limit = row_limit,
    gib_limit = gib_limit
  )
}


#' Materialize the compact hybrid working set from DuckDB
#' @keywords internal
materialize_hybrid_payload = function(conn, table_name, design_cols_sql, fe_id_cols, fam_info) {
  query = build_hybrid_chunk_query(
    table_name = table_name,
    design_cols_sql = design_cols_sql,
    fe_id_cols = fe_id_cols,
    fam_info = fam_info,
    include_aux = TRUE
  )
  dat = DBI::dbGetQuery(conn, query)
  on.exit(rm(dat), add = TRUE)
  payload = extract_hybrid_chunk(dat, design_cols_sql, fe_id_cols, fam_info)
  payload
}


#' Initialize hybrid beta on a materialized working set
#' @keywords internal
hybrid_initialize_beta_materialized = function(payload, fam_info, design_cols_sql) {
  p = length(design_cols_sql)
  if (!p) {
    return(setNames(numeric(0), character(0)))
  }

  mu_init = pmax(payload$sum_y / payload$n_cell, 1e-2)
  z_init = log(mu_init)
  w_init = pmax(as.numeric(irls_weight(payload$n_cell, mu_init, fam_info)), 1e-10)

  Xw = payload$X * sqrt(w_init)
  XtWX = crossprod(Xw)
  XtWz = crossprod(payload$X * w_init, z_init)
  beta_init = tryCatch(
    as.numeric(solve_with_fallback(XtWX, XtWz)$betahat),
    error = function(e) rep(0, p)
  )
  setNames(beta_init, design_cols_sql)
}


#' Compute hybrid iid vcov on a materialized working set
#' @keywords internal
compute_glm_vcov_hybrid_iid_materialized = function(
  payload,
  result_names,
  fam_info,
  beta,
  alpha,
  deviance,
  df_res
) {
  p = length(result_names)
  if (!ncol(payload$fe_ids)) {
    info = cpp_glm_materialized_moments(
      X = payload$X,
      sum_y = payload$sum_y,
      n_cell = payload$n_cell,
      aux1 = payload$aux1,
      aux2 = payload$aux2,
      beta = beta,
      offset = numeric(length(payload$sum_y)),
      family_code = glm_family_code(fam_info)
    )
    XtWX_inv = solve_with_fallback(info$XtWX, diag(p))$XtX_inv
  } else {
    absorb = cpp_glm_materialized_absorbed_xtwx(
      X = payload$X,
      n_cell = payload$n_cell,
      fe_ids = payload$fe_ids,
      beta = beta,
      alpha_list = alpha,
      family_code = glm_family_code(fam_info),
      tolerance = 1e-8,
      max_iterations = 500L
    )
    XtWX_inv = solve_with_fallback(absorb$XtWX, diag(p))$XtX_inv
  }

  phi = switch(
    fam_info$family,
    "poisson" = 1,
    "Gamma" = deviance / df_res,
    "gaussian" = deviance / df_res
  )
  vcov_mat = phi * XtWX_inv
  attr(vcov_mat, "type") = "iid"
  dimnames(vcov_mat) = list(result_names, result_names)
  list(vcov_mat = vcov_mat)
}


#' Create a DuckDB design table with integer-coded FE ids for the hybrid engine
#' @keywords internal
create_duckdb_hybrid_design_table = function(conn, comp_table, design_table, fml, fe, fam_info, token) {
  rhs_formula = formula(fml, lhs = 0, rhs = 1)
  rhs_terms = terms(rhs_formula)
  intercept = attr(rhs_terms, "intercept") == 1

  sql_design = sql_model_matrix(
    rhs_formula,
    conn = conn,
    table = comp_table,
    expand = "all",
    fe_vars = fe
  )

  slope_select = character(0)
  result_names = character(0)
  sql_names = character(0)

  if (intercept) {
    slope_select = c(slope_select, "1.0 AS __dbglm_intercept")
    result_names = c(result_names, "(Intercept)")
    sql_names = c(sql_names, "__dbglm_intercept")
  }
  if (length(sql_design$col_names)) {
    slope_select = c(
      slope_select,
      paste0(sql_design$select_exprs, " AS ", sql_design$col_names)
    )
    result_names = c(result_names, standardize_coef_names(sql_design$col_names))
    sql_names = c(sql_names, sql_design$col_names)
  }

  level_tables = setNames(vector("character", length(fe)), fe)
  fe_id_cols = character(length(fe))
  fe_counts = integer(length(fe))
  join_sql = character(0)
  fe_select = character(0)

  for (i in seq_along(fe)) {
    f = fe[[i]]
    lvl_tbl = paste0("__dbglm_hlvl_", gsub("[^A-Za-z0-9]", "_", f), "_", token)
    drop_temp_table_safe(conn, lvl_tbl)
    create_temp_table_as(
      conn = conn,
      table_name = lvl_tbl,
      select_sql = paste0(
        "WITH levs AS (\n",
        "  SELECT DISTINCT ", f, " AS level FROM ", comp_table, "\n",
        ")\n",
        "SELECT CAST(ROW_NUMBER() OVER (ORDER BY level) - 1 AS INTEGER) AS fe_id,\n",
        "       level\n",
        "FROM levs"
      ),
      backend = "duckdb"
    )
    level_tables[[f]] = lvl_tbl
    fe_counts[[i]] = as.integer(DBI::dbGetQuery(
      conn,
      sprintf("SELECT COUNT(*) AS n FROM %s", lvl_tbl)
    )$n[[1]])

    alias = paste0("lf", i)
    fe_id_cols[[i]] = paste0("__dbglm_feid_", i)
    join_sql = c(join_sql, sprintf("LEFT JOIN %s %s ON c.%s = %s.level", lvl_tbl, alias, f, alias))
    fe_select = c(fe_select, sprintf("%s.fe_id AS %s", alias, fe_id_cols[[i]]))
  }
  names(fe_counts) = fe

  stats_cols = c("c.cell_id", "c.n_cell", "c.sum_y", "c.sum_y_sq")
  if (fam_info$family == "poisson") {
    stats_cols = c(stats_cols, "c.sum_y_log_y")
  } else if (fam_info$family == "Gamma") {
    stats_cols = c(stats_cols, "c.sum_log_y")
  }

  create_temp_table_as(
    conn = conn,
    table_name = design_table,
    select_sql = paste0(
      "SELECT ",
      paste(c(stats_cols, fe_select, slope_select), collapse = ", "),
      "\nFROM ", comp_table, " c\n",
      paste(join_sql, collapse = "\n")
    ),
    backend = "duckdb"
  )

  list(
    sql_names = sql_names,
    result_names = result_names,
    fe_id_cols = fe_id_cols,
    fe_counts = fe_counts,
    level_tables = level_tables
  )
}


#' Build a SELECT statement for hybrid chunk streaming
#' @keywords internal
build_hybrid_chunk_query = function(table_name, design_cols_sql, fe_id_cols, fam_info, include_aux = TRUE) {
  cols = c("n_cell", "sum_y")
  if (isTRUE(include_aux)) {
    if (fam_info$family == "poisson") {
      cols = c(cols, "sum_y_log_y")
    } else if (fam_info$family == "Gamma") {
      cols = c(cols, "sum_y_sq", "sum_log_y")
    } else {
      cols = c(cols, "sum_y_sq")
    }
  }
  cols = c(cols, design_cols_sql, fe_id_cols)
  paste0(
    "SELECT ",
    paste(cols, collapse = ", "),
    " FROM ",
    table_name
  )
}


#' Extract a hybrid streaming chunk into numeric matrices/vectors
#' @keywords internal
extract_hybrid_chunk = function(chunk, design_cols_sql, fe_id_cols, fam_info) {
  X = as.matrix(chunk[, design_cols_sql, drop = FALSE])
  storage.mode(X) = "double"

  aux1 = numeric(0)
  aux2 = numeric(0)
  if (fam_info$family == "poisson") {
    aux1 = as.numeric(chunk$sum_y_log_y)
  } else if (fam_info$family == "Gamma") {
    aux1 = as.numeric(chunk$sum_y_sq)
    aux2 = as.numeric(chunk$sum_log_y)
  } else {
    aux1 = as.numeric(chunk$sum_y_sq)
  }

  list(
    X = X,
    sum_y = as.numeric(chunk$sum_y),
    n_cell = as.numeric(chunk$n_cell),
    aux1 = aux1,
    aux2 = aux2,
    fe_ids = chunk_fe_id_matrix(chunk, fe_id_cols)
  )
}


#' Initialize hybrid slope coefficients from one streamed WLS step
#' @keywords internal
hybrid_initialize_beta = function(conn, table_name, design_cols_sql, fe_id_cols, fam_info, chunk_size) {
  p = length(design_cols_sql)
  if (!p) {
    return(setNames(numeric(0), character(0)))
  }

  query = build_hybrid_chunk_query(
    table_name = table_name,
    design_cols_sql = design_cols_sql,
    fe_id_cols = fe_id_cols,
    fam_info = fam_info,
    include_aux = FALSE
  )

  XtWX = matrix(0, p, p, dimnames = list(design_cols_sql, design_cols_sql))
  XtWz = matrix(0, p, 1, dimnames = list(design_cols_sql, NULL))

  duckdb_stream_query(conn, query, chunk_size, function(chunk) {
    payload = extract_hybrid_chunk(chunk, design_cols_sql, fe_id_cols, fam_info)
    mu_init = pmax(payload$sum_y / payload$n_cell, 1e-2)
    z_init = log(mu_init)
    w_init = pmax(as.numeric(irls_weight(payload$n_cell, mu_init, fam_info)), 1e-10)

    Xw = payload$X * sqrt(w_init)
    XtWX <<- XtWX + crossprod(Xw)
    XtWz <<- XtWz + crossprod(payload$X * w_init, z_init)
  })

  beta_init = tryCatch(
    as.numeric(solve_with_fallback(XtWX, XtWz)$betahat),
    error = function(e) rep(0, p)
  )
  setNames(beta_init, design_cols_sql)
}


#' Stream one FE FOC update pass for the hybrid engine
#' @keywords internal
hybrid_update_fe_foc = function(
  conn,
  table_name,
  design_cols_sql,
  fe_id_cols,
  fe_counts,
  fam_info,
  beta,
  alpha,
  chunk_size,
  tolerance = 1e-10,
  max_iterations = 100L
) {
  if (!length(fe_id_cols)) {
    return(list(alpha = alpha, converged = TRUE, n_iter = 0L, max_change = 0))
  }

  family_code = glm_family_code(fam_info)
  query = build_hybrid_chunk_query(
    table_name = table_name,
    design_cols_sql = design_cols_sql,
    fe_id_cols = fe_id_cols,
    fam_info = fam_info,
    include_aux = FALSE
  )
  converged = FALSE
  iter = 0L
  max_change = Inf

  for (iter in seq_len(max_iterations)) {
    max_change = 0

    for (f in seq_along(fe_id_cols)) {
      num = numeric(fe_counts[[f]])
      den = numeric(fe_counts[[f]])

      duckdb_stream_query(conn, query, chunk_size, function(chunk) {
        payload = extract_hybrid_chunk(chunk, design_cols_sql, fe_id_cols, fam_info)
        acc = cpp_glm_fe_chunk_accum(
          X = payload$X,
          sum_y = payload$sum_y,
          n_cell = payload$n_cell,
          fe_ids = payload$fe_ids,
          beta = beta,
          alpha_list = alpha,
          target_fe = f - 1L,
          family_code = family_code
        )
        num <<- num + acc$num
        den <<- den + acc$den
      })

      alpha_new = switch(
        fam_info$family,
        "poisson" = log(num / den),
        "Gamma" = log(num / den),
        "gaussian" = log(num / den)
      )
      alpha_new[!is.finite(alpha_new)] = 0
      max_change = max(max_change, max(abs(alpha_new - alpha[[f]])))
      alpha[[f]] = alpha_new
    }

    if (max_change < tolerance) {
      converged = TRUE
      break
    }
  }

  list(alpha = alpha, converged = converged, n_iter = iter, max_change = max_change)
}


#' Stream IRLS moments for the hybrid engine
#' @keywords internal
hybrid_query_moments = function(conn, table_name, design_cols_sql, fe_id_cols, fam_info, beta, alpha, chunk_size) {
  family_code = glm_family_code(fam_info)
  query = build_hybrid_chunk_query(
    table_name = table_name,
    design_cols_sql = design_cols_sql,
    fe_id_cols = fe_id_cols,
    fam_info = fam_info,
    include_aux = TRUE
  )
  p = length(design_cols_sql)
  XtWX = matrix(0, p, p, dimnames = list(design_cols_sql, design_cols_sql))
  XtWz = matrix(0, p, 1, dimnames = list(design_cols_sql, NULL))
  deviance = 0

  duckdb_stream_query(conn, query, chunk_size, function(chunk) {
    payload = extract_hybrid_chunk(chunk, design_cols_sql, fe_id_cols, fam_info)
    res = cpp_glm_moment_chunk(
      X = payload$X,
      sum_y = payload$sum_y,
      n_cell = payload$n_cell,
      aux1 = payload$aux1,
      aux2 = payload$aux2,
      fe_ids = payload$fe_ids,
      beta = beta,
      alpha_list = alpha,
      family_code = family_code
    )
    XtWX <<- XtWX + res$XtWX
    XtWz <<- XtWz + matrix(res$XtWz, ncol = 1, dimnames = list(design_cols_sql, NULL))
    deviance <<- deviance + res$deviance
  })

  list(XtWX = XtWX, XtWz = XtWz, deviance = deviance)
}


#' Stream absorbed slope Hessian for hybrid iid vcov
#' @keywords internal
compute_glm_vcov_hybrid_iid = function(
  conn,
  table_name,
  design_cols_sql,
  result_names,
  fe_id_cols,
  fe_counts,
  fam_info,
  beta,
  alpha,
  deviance,
  df_res,
  chunk_size
) {
  p = length(design_cols_sql)
  if (!length(fe_id_cols)) {
    info = hybrid_query_moments(
      conn = conn,
      table_name = table_name,
      design_cols_sql = design_cols_sql,
      fe_id_cols = fe_id_cols,
      fam_info = fam_info,
      beta = beta,
      alpha = alpha,
      chunk_size = chunk_size
    )
    XtWX_inv = solve_with_fallback(info$XtWX, diag(p))$XtX_inv
  } else {
    family_code = glm_family_code(fam_info)
    query = build_hybrid_chunk_query(
      table_name = table_name,
      design_cols_sql = design_cols_sql,
      fe_id_cols = fe_id_cols,
      fam_info = fam_info,
      include_aux = FALSE
    )
    effects = lapply(fe_counts, function(n) matrix(0, nrow = n, ncol = p))
    names(effects) = names(fe_counts)
    converged = FALSE

    absorb_tolerance = 1e-8
    for (iter in seq_len(500L)) {
      max_change = 0
      for (f in seq_along(fe_id_cols)) {
        num = matrix(0, nrow = fe_counts[[f]], ncol = p)
        den = numeric(fe_counts[[f]])

        duckdb_stream_query(conn, query, chunk_size, function(chunk) {
          payload = extract_hybrid_chunk(chunk, design_cols_sql, fe_id_cols, fam_info)
          res = cpp_glm_absorb_chunk_accum(
            X = payload$X,
            n_cell = payload$n_cell,
            fe_ids = payload$fe_ids,
            effects = effects,
            target_fe = f - 1L,
            beta = beta,
            alpha_list = alpha,
            family_code = family_code
          )
          num <<- num + res$num
          den <<- den + res$den
        })

        new_eff = num
        nz = den > 0
        if (any(nz)) {
          new_eff[nz, ] = new_eff[nz, , drop = FALSE] / den[nz]
        }
        if (nrow(new_eff)) {
          new_eff[1, ] = 0
        }
        max_change = max(max_change, max(abs(new_eff - effects[[f]])))
        effects[[f]] = new_eff
      }
      if (max_change < absorb_tolerance) {
        converged = TRUE
        break
      }
    }
    if (!converged && isTRUE(getOption("dbreg.verbose", FALSE))) {
      message("[dbglm] Hybrid vcov absorption hit the iteration cap; using the last absorbed Hessian approximation.")
    }

    XtWX = matrix(0, p, p, dimnames = list(result_names, result_names))
    duckdb_stream_query(conn, query, chunk_size, function(chunk) {
      payload = extract_hybrid_chunk(chunk, design_cols_sql, fe_id_cols, fam_info)
      XtWX <<- XtWX + cpp_glm_absorb_chunk_xtx(
        X = payload$X,
        n_cell = payload$n_cell,
        fe_ids = payload$fe_ids,
        effects = effects,
        beta = beta,
        alpha_list = alpha,
        family_code = family_code
      )
    })
    XtWX_inv = solve_with_fallback(XtWX, diag(p))$XtX_inv
  }

  phi = switch(
    fam_info$family,
    "poisson" = 1,
    "Gamma" = deviance / df_res,
    "gaussian" = deviance / df_res
  )
  vcov_mat = phi * XtWX_inv
  attr(vcov_mat, "type") = "iid"
  dimnames(vcov_mat) = list(result_names, result_names)
  list(vcov_mat = vcov_mat)
}


#' Fit dbglm with a DuckDB-streamed hybrid engine
#' @keywords internal
dbglm_hybrid = function(
  fml,
  fam_info,
  conn,
  from_statement,
  data,
  yvar,
  xvars,
  term_labels,
  has_interactions,
  fe,
  vcov_type,
  cluster_var,
  tolerance,
  max_iterations,
  separation,
  verbose
) {
  if (!identical(detect_backend(conn)$name, "duckdb")) {
    stop("engine = 'hybrid' currently requires a DuckDB connection.", call. = FALSE)
  }
  if (!identical(vcov_type, "iid")) {
    stop("engine = 'hybrid' currently supports vcov = 'iid' only.", call. = FALSE)
  }
  if (!length(fe)) {
    stop("engine = 'hybrid' is only useful for FE GLMs. Use engine = 'r' instead.", call. = FALSE)
  }

  compression = build_glm_compression_query(
    from_statement = from_statement,
    conn = conn,
    yvar = yvar,
    xvars = xvars,
    term_labels = term_labels,
    has_interactions = has_interactions,
    fe = fe,
    fml = fml,
    fam_info = fam_info,
    verbose = verbose
  )
  query_string = compression$query_string
  xvar_names = compression$xvar_names

  token = make_dbglm_temp_token()
  comp_table = paste0("__dbglm_hcomp_", token)
  design_table = paste0("__dbglm_hdesign_", token)

  on.exit({
    drop_temp_table_safe(conn, design_table)
    drop_temp_table_safe(conn, comp_table)
  }, add = TRUE)

  create_temp_table_as(
    conn = conn,
    table_name = comp_table,
    select_sql = paste0(
      "SELECT ROW_NUMBER() OVER () AS cell_id, comp.* FROM (\n",
      query_string,
      "\n) AS comp"
    ),
    backend = "duckdb"
  )

  if (isTRUE(separation) && fam_info$family == "poisson" && length(fe)) {
    separation_stats = apply_duckdb_poisson_separation(conn, comp_table, fe)
    if (separation_stats$n_removed > 0 && verbose) {
      message(sprintf(
        "[dbglm] %d observation(s) removed due to separation (%d compressed row(s))",
        separation_stats$n_removed, separation_stats$n_separated
      ))
    }
  }

  counts = duckdb_fetch_compact_counts(conn, comp_table)
  nobs_orig = counts$original_rows
  nobs_comp = counts$compressed_rows
  if (nobs_comp == 0) {
    stop("[dbglm] No observations remaining after separation detection. All FE groups have zero outcomes.", call. = FALSE)
  }

  design_info = create_duckdb_hybrid_design_table(
    conn = conn,
    comp_table = comp_table,
    design_table = design_table,
    fml = fml,
    fe = fe,
    fam_info = fam_info,
    token = token
  )
  on.exit({
    for (tbl in design_info$level_tables) drop_temp_table_safe(conn, tbl)
  }, add = TRUE)

  design_cols_sql = design_info$sql_names
  design_cols = design_info$result_names
  fe_id_cols = design_info$fe_id_cols
  fe_counts = design_info$fe_counts

  materialize_decision = should_materialize_hybrid_working_set(
    n_rows = nobs_comp,
    p_slope = length(design_cols_sql),
    n_fe = length(fe_id_cols),
    fam_info = fam_info
  )
  use_materialized = materialize_decision$use_materialized
  if (verbose) {
    if (use_materialized) {
      message(sprintf(
        "[dbglm] Hybrid mode: materialized (estimated working set %.3f GiB)",
        materialize_decision$estimated_gib
      ))
    } else {
      message(sprintf(
        "[dbglm] Hybrid mode: streamed fallback (estimated working set %.3f GiB exceeds %.3f GiB or %.0f rows)",
        materialize_decision$estimated_gib,
        materialize_decision$gib_limit,
        materialize_decision$row_limit
      ))
    }
  }

  alpha = setNames(lapply(fe_counts, function(n) numeric(n)), names(fe_counts))
  dev_old = Inf
  converged = FALSE
  iter = 0L
  hybrid_mode = if (use_materialized) "materialized" else "streamed"

  if (use_materialized) {
    payload = materialize_hybrid_payload(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      fe_id_cols = fe_id_cols,
      fam_info = fam_info
    )

    prelim_moments = cpp_glm_materialized_precollin(
      X = payload$X,
      y = payload$sum_y,
      weights = payload$n_cell,
      fe_ids = payload$fe_ids,
      tolerance = 1e-8,
      max_iterations = 500L
    )
    collin = detect_collinearity(prelim_moments$XtX, prelim_moments$Xty, verbose = verbose)
    if (length(collin$drop_names)) {
      keep_idx = match(collin$keep_names, design_cols)
      design_cols = design_cols[keep_idx]
      design_cols_sql = design_cols_sql[keep_idx]
      payload$X = payload$X[, keep_idx, drop = FALSE]
    }
    collin_vars = collin$drop_names

    beta = hybrid_initialize_beta_materialized(
      payload = payload,
      fam_info = fam_info,
      design_cols_sql = design_cols_sql
    )
    names(beta) = design_cols

    for (iter in seq_len(max_iterations)) {
      iter_start = proc.time()[["elapsed"]]

      fe_start = proc.time()[["elapsed"]]
      fe_result = cpp_glm_materialized_update_fe(
        X = payload$X,
        sum_y = payload$sum_y,
        n_cell = payload$n_cell,
        fe_ids = payload$fe_ids,
        beta = beta,
        alpha_list = alpha,
        family_code = glm_family_code(fam_info),
        tolerance = max(tolerance, 1e-10),
        max_iterations = 100L
      )
      alpha = setNames(fe_result$alpha, names(fe_counts))
      offset = fe_result$offset
      fe_time = proc.time()[["elapsed"]] - fe_start

      moments_start = proc.time()[["elapsed"]]
      moments = cpp_glm_materialized_moments(
        X = payload$X,
        sum_y = payload$sum_y,
        n_cell = payload$n_cell,
        aux1 = payload$aux1,
        aux2 = payload$aux2,
        beta = beta,
        offset = offset,
        family_code = glm_family_code(fam_info)
      )
      moments_time = proc.time()[["elapsed"]] - moments_start

      solve_start = proc.time()[["elapsed"]]
      beta_new = tryCatch(
        as.numeric(solve_with_fallback(moments$XtWX, moments$XtWz)$betahat),
        error = function(e) beta
      )
      names(beta_new) = design_cols
      solve_time = proc.time()[["elapsed"]] - solve_start

      rel_change = NA_real_
      if (is.finite(dev_old) && is.finite(moments$deviance)) {
        rel_change = abs(dev_old - moments$deviance) / (abs(moments$deviance) + 0.1)
      }

      if (verbose) {
        emit_dbglm_iteration_log(
          engine = "hybrid",
          iter = iter,
          deviance = moments$deviance,
          rel_change = rel_change,
          beta = beta_new,
          step_times = c(
            fe = fe_time,
            moments = moments_time,
            solve = solve_time,
            total = proc.time()[["elapsed"]] - iter_start
          ),
          fe_sweeps = fe_result$n_iter
        )
      }

      if (is.finite(rel_change) && rel_change < tolerance) {
        beta = beta_new
        converged = TRUE
        if (verbose) {
          message(sprintf("[dbglm] Converged at iteration %d (dev = %.6f)", iter, moments$deviance))
        }
        break
      }

      beta = beta_new
      dev_old = moments$deviance
    }

    if (!converged) {
      warning(sprintf("[dbglm] Did not converge after %d iterations (dev = %.6f)", max_iterations, moments$deviance))
    }

    final_fe = cpp_glm_materialized_update_fe(
      X = payload$X,
      sum_y = payload$sum_y,
      n_cell = payload$n_cell,
      fe_ids = payload$fe_ids,
      beta = beta,
      alpha_list = alpha,
      family_code = glm_family_code(fam_info),
      tolerance = max(tolerance, 1e-10),
      max_iterations = 100L
    )
    alpha = setNames(final_fe$alpha, names(fe_counts))
    final_offset = final_fe$offset

    final_moments = cpp_glm_materialized_moments(
      X = payload$X,
      sum_y = payload$sum_y,
      n_cell = payload$n_cell,
      aux1 = payload$aux1,
      aux2 = payload$aux2,
      beta = beta,
      offset = final_offset,
      family_code = glm_family_code(fam_info)
    )
  } else {
    collin_abs = duckdb_absorb_matrix(
      conn = conn,
      table_name = design_table,
      fe = fe_id_cols,
      column_names = design_cols_sql,
      weight_col = "n_cell",
      prefix = paste0("hybrid_precollin_", token)
    )
    on.exit(drop_temp_table_safe(conn, collin_abs$residual_table), add = TRUE)
    for (tbl in collin_abs$effect_tables) {
      on.exit(drop_temp_table_safe(conn, tbl), add = TRUE)
    }

    prelim_moments = duckdb_query_residual_moments(
      conn = conn,
      residual_table = collin_abs$residual_table,
      base_table = design_table,
      column_names = design_cols_sql,
      result_names = design_cols,
      weight_col = "n_cell",
      rhs_col = "sum_y"
    )
    collin = detect_collinearity(prelim_moments$XtX, prelim_moments$Xty, verbose = verbose)
    if (length(collin$drop_names)) {
      keep_idx = match(collin$keep_names, design_cols)
      design_cols = design_cols[keep_idx]
      design_cols_sql = design_cols_sql[keep_idx]
    }
    collin_vars = collin$drop_names

    chunk_size = dbglm_chunk_size()
    beta = hybrid_initialize_beta(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      fe_id_cols = fe_id_cols,
      fam_info = fam_info,
      chunk_size = chunk_size
    )
    names(beta) = design_cols

    for (iter in seq_len(max_iterations)) {
      iter_start = proc.time()[["elapsed"]]

      fe_start = proc.time()[["elapsed"]]
      fe_result = hybrid_update_fe_foc(
        conn = conn,
        table_name = design_table,
        design_cols_sql = design_cols_sql,
        fe_id_cols = fe_id_cols,
        fe_counts = fe_counts,
        fam_info = fam_info,
        beta = beta,
        alpha = alpha,
        chunk_size = chunk_size,
        tolerance = max(tolerance, 1e-10)
      )
      alpha = fe_result$alpha
      fe_time = proc.time()[["elapsed"]] - fe_start

      moments_start = proc.time()[["elapsed"]]
      moments = hybrid_query_moments(
        conn = conn,
        table_name = design_table,
        design_cols_sql = design_cols_sql,
        fe_id_cols = fe_id_cols,
        fam_info = fam_info,
        beta = beta,
        alpha = alpha,
        chunk_size = chunk_size
      )
      moments_time = proc.time()[["elapsed"]] - moments_start

      solve_start = proc.time()[["elapsed"]]
      beta_new = tryCatch(
        as.numeric(solve_with_fallback(moments$XtWX, moments$XtWz)$betahat),
        error = function(e) beta
      )
      names(beta_new) = design_cols
      solve_time = proc.time()[["elapsed"]] - solve_start

      rel_change = NA_real_
      if (is.finite(dev_old) && is.finite(moments$deviance)) {
        rel_change = abs(dev_old - moments$deviance) / (abs(moments$deviance) + 0.1)
      }

      if (verbose) {
        emit_dbglm_iteration_log(
          engine = "hybrid",
          iter = iter,
          deviance = moments$deviance,
          rel_change = rel_change,
          beta = beta_new,
          step_times = c(
            fe = fe_time,
            moments = moments_time,
            solve = solve_time,
            total = proc.time()[["elapsed"]] - iter_start
          ),
          fe_sweeps = fe_result$n_iter
        )
      }

      if (is.finite(rel_change) && rel_change < tolerance) {
        beta = beta_new
        converged = TRUE
        if (verbose) {
          message(sprintf("[dbglm] Converged at iteration %d (dev = %.6f)", iter, moments$deviance))
        }
        break
      }

      beta = beta_new
      dev_old = moments$deviance
    }

    if (!converged) {
      warning(sprintf("[dbglm] Did not converge after %d iterations (dev = %.6f)", max_iterations, moments$deviance))
    }

    final_fe = hybrid_update_fe_foc(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      fe_id_cols = fe_id_cols,
      fe_counts = fe_counts,
      fam_info = fam_info,
      beta = beta,
      alpha = alpha,
      chunk_size = chunk_size,
      tolerance = max(tolerance, 1e-10)
    )
    alpha = final_fe$alpha

    final_moments = hybrid_query_moments(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      fe_id_cols = fe_id_cols,
      fam_info = fam_info,
      beta = beta,
      alpha = alpha,
      chunk_size = chunk_size
    )
  }

  betahat = matrix(beta, ncol = 1, dimnames = list(design_cols, NULL))
  p_full = length(design_cols) + sum(pmax(fe_counts - 1L, 0L))
  materialize_fe = should_materialize_hybrid_fe(fe_counts)

  if (materialize_fe) {
    fe_levels = duckdb_fetch_fe_levels_from_tables(conn, design_info$level_tables)
    fe_frame = make_glm_levels_frame(fe_levels)
    alpha_named = setNames(
      lapply(names(fe_levels), function(f) setNames(alpha[[f]], fe_levels[[f]])),
      names(fe_levels)
    )
    normalized = normalize_glm_parameters(
      betahat = betahat,
      alpha = alpha_named,
      compressed_dat = fe_frame,
      fe = fe
    )
    prediction_spec = prepare_dbglm_prediction_spec(
      fml = fml,
      fe = fe,
      data = data,
      compressed_dat = fe_frame
    )
    alpha_out = normalized$alpha
    fe_vector = normalized$fe_vector
    coef_full = normalized$coef_full
  } else {
    normalized = normalize_glm_parameters_hybrid(
      betahat = betahat,
      alpha = alpha,
      fe = fe
    )
    prediction_spec = list(formula = NULL, slope_formula = formula(fml, lhs = 0, rhs = 1), xlevels = list(), contrasts = NULL)
    alpha_out = NULL
    fe_vector = normalized$fe_vector
    coef_full = normalized$coef_full
  }
  betahat_std = normalized$betahat

  vcov_alpha = if (materialize_fe) {
    setNames(lapply(fe, function(f) unname(alpha_out[[f]])), fe)
  } else {
    normalized$alpha
  }
  vcov_result = if (use_materialized) {
    compute_glm_vcov_hybrid_iid_materialized(
      payload = payload,
      result_names = design_cols,
      fam_info = fam_info,
      beta = as.numeric(betahat_std[, 1]),
      alpha = vcov_alpha,
      deviance = final_moments$deviance,
      df_res = max(nobs_orig - p_full, 1)
    )
  } else {
    compute_glm_vcov_hybrid_iid(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      result_names = design_cols,
      fe_id_cols = fe_id_cols,
      fe_counts = fe_counts,
      fam_info = fam_info,
      beta = as.numeric(betahat_std[, 1]),
      alpha = vcov_alpha,
      deviance = final_moments$deviance,
      df_res = max(nobs_orig - p_full, 1),
      chunk_size = chunk_size
    )
  }
  vcov_mat = vcov_result$vcov_mat

  coefs = as.numeric(betahat_std)
  names(coefs) = rownames(betahat_std)
  ses = sqrt(diag(vcov_mat))
  zvals = coefs / ses
  pvals = 2 * pnorm(-abs(zvals))
  coeftable = cbind(
    estimate = coefs,
    std.error = ses,
    statistic = zvals,
    p.values = pvals
  )
  rownames(coeftable) = names(coefs)

  all_coef_names = rownames(coeftable)
  all_coef_names = all_coef_names[all_coef_names != "(Intercept)"]
  design_pattern = paste0("^(", paste(standardize_coef_names(if (has_interactions) xvar_names else xvars), collapse = "|"), ")")
  coef_names = all_coef_names[grepl(design_pattern, all_coef_names)]

  if (materialize_fe && length(fe_vector)) {
    fe_ct = cbind(
      estimate = as.numeric(fe_vector),
      std.error = rep(NA_real_, length(fe_vector)),
      statistic = rep(NA_real_, length(fe_vector)),
      p.values = rep(NA_real_, length(fe_vector))
    )
    rownames(fe_ct) = names(fe_vector)
    colnames(fe_ct) = colnames(coeftable)
    coeftable = rbind(coeftable, fe_ct)
  }

  null_deviance = compute_null_deviance_duckdb(conn, comp_table, fam_info)
  pseudo_r2 = 1 - final_moments$deviance / null_deviance

  result = list(
    coeftable = coeftable,
    vcov = vcov_mat,
    family = fam_info,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvars),
    fe = fe,
    nobs = nobs_comp,
    nobs_orig = nobs_orig,
    df_residual = max(nobs_orig - p_full, 1),
    deviance = final_moments$deviance,
    null_deviance = null_deviance,
    pseudo_r2 = pseudo_r2,
    n_iter = iter,
    converged = converged,
    query_string = query_string,
    compression_ratio = nobs_comp / max(nobs_orig, 1),
    data = NULL,
    mu = NULL,
    eta = NULL,
    betahat = betahat_std,
    coef_full = coef_full,
    alpha = alpha_out,
    alpha_unmaterialized = if (!materialize_fe) normalized$alpha else NULL,
    fe_materialized = materialize_fe,
    predict_formula = prediction_spec$formula,
    predict_slope_formula = prediction_spec$slope_formula,
    predict_xlevels = prediction_spec$xlevels,
    predict_contrasts = prediction_spec$contrasts,
    collin.var = standardize_coef_names(collin_vars),
    coef_names = coef_names,
    hybrid_mode = hybrid_mode,
    engine = "hybrid"
  )

  class(result) = c("dbglm", class(result))
  result
}


#' Fit dbglm with DuckDB as the IRLS engine
#' @keywords internal
dbglm_duckdb = function(
  fml,
  fam_info,
  conn,
  from_statement,
  data,
  yvar,
  xvars,
  term_labels,
  has_interactions,
  fe,
  vcov_type,
  cluster_var,
  tolerance,
  max_iterations,
  separation,
  verbose
) {
  backend = detect_backend(conn)
  if (backend$name != "duckdb") {
    stop("engine = 'duckdb' currently requires a DuckDB connection.", call. = FALSE)
  }

  compression = build_glm_compression_query(
    from_statement = from_statement,
    conn = conn,
    yvar = yvar,
    xvars = xvars,
    term_labels = term_labels,
    has_interactions = has_interactions,
    fe = fe,
    fml = fml,
    fam_info = fam_info,
    verbose = verbose
  )
  query_string = compression$query_string
  xvar_names = compression$xvar_names
  group_cols = compression$group_cols

  token = make_dbglm_temp_token()
  comp_table = paste0("__dbglm_comp_", token)
  design_table = paste0("__dbglm_design_", token)
  state_table = paste0("__dbglm_state_", token)

  on.exit({
    drop_temp_table_safe(conn, state_table)
    drop_temp_table_safe(conn, design_table)
    drop_temp_table_safe(conn, comp_table)
  }, add = TRUE)

  create_temp_table_as(
    conn = conn,
    table_name = comp_table,
    select_sql = paste0(
      "SELECT ROW_NUMBER() OVER () AS cell_id, comp.* FROM (\n",
      query_string,
      "\n) AS comp"
    ),
    backend = backend$name
  )

  if (isTRUE(separation) && fam_info$family == "poisson" && length(fe)) {
    separation_stats = apply_duckdb_poisson_separation(conn, comp_table, fe)
    if (separation_stats$n_removed > 0 && verbose) {
      message(sprintf(
        "[dbglm] %d observation(s) removed due to separation (%d FE group(s))",
        separation_stats$n_removed, separation_stats$n_separated
      ))
    }
  } else {
    separation_stats = list(n_removed = 0, n_separated = 0L)
  }

  counts = duckdb_fetch_compact_counts(conn, comp_table)
  nobs_orig = counts$original_rows
  nobs_comp = counts$compressed_rows
  if (nobs_comp == 0) {
    stop("[dbglm] No observations remaining after separation detection. All FE groups have zero outcomes.", call. = FALSE)
  }

  fe_levels = duckdb_fetch_fe_levels(conn, comp_table, fe)
  fe_frame = make_glm_levels_frame(fe_levels)

  prediction_spec = prepare_dbglm_prediction_spec(
    fml = fml,
    fe = fe,
    data = data,
    compressed_dat = fe_frame
  )

  design_info = create_duckdb_design_table(
    conn = conn,
    comp_table = comp_table,
    design_table = design_table,
    fml = fml,
    fe = fe,
    fam_info = fam_info,
    group_cols = group_cols
  )
  design_cols_sql = design_info$sql_names
  design_cols = design_info$result_names
  state_group_cols = design_info$state_group_cols

  collin_abs = duckdb_absorb_matrix(
    conn = conn,
    table_name = design_table,
    fe = fe,
    column_names = design_cols_sql,
    weight_col = "n_cell",
    prefix = paste0("precollin_", token)
  )
  on.exit(drop_temp_table_safe(conn, collin_abs$residual_table), add = TRUE)
  for (tbl in collin_abs$effect_tables) {
    on.exit(drop_temp_table_safe(conn, tbl), add = TRUE)
  }

  prelim_moments = duckdb_query_residual_moments(
    conn = conn,
    residual_table = collin_abs$residual_table,
    base_table = design_table,
    column_names = design_cols_sql,
    result_names = design_cols,
    weight_col = "n_cell",
    rhs_col = "sum_y"
  )
  collin = detect_collinearity(
    prelim_moments$XtX,
    prelim_moments$Xty,
    verbose = verbose
  )
  if (length(collin$drop_names)) {
    keep_idx = match(collin$keep_names, design_cols)
    design_cols = design_cols[keep_idx]
    design_cols_sql = design_cols_sql[keep_idx]
  }
  collin_vars = collin$drop_names

  alpha_tables = duckdb_initialize_alpha_tables(conn, comp_table, fe, token)
  on.exit({
    for (tbl in alpha_tables) drop_temp_table_safe(conn, tbl)
  }, add = TRUE)

  beta = rep(0, length(design_cols_sql))
  names(beta) = design_cols
  dev_old = Inf
  converged = FALSE
  iter = 0L

  for (iter in seq_len(max_iterations)) {
    iter_start = proc.time()[["elapsed"]]

    fe_start = proc.time()[["elapsed"]]
    fe_result = duckdb_update_fe_foc(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      fe = fe,
      fam_info = fam_info,
      beta = beta,
      alpha_tables = alpha_tables,
      tolerance = max(tolerance, 1e-10)
    )
    fe_time = proc.time()[["elapsed"]] - fe_start

    moments_start = proc.time()[["elapsed"]]
    state_moments = duckdb_query_state_moments(
      conn = conn,
      table_name = design_table,
      design_cols_sql = design_cols_sql,
      result_names = design_cols,
      fe = fe,
      fam_info = fam_info,
      beta = beta,
      alpha_tables = alpha_tables
    )
    moments_time = proc.time()[["elapsed"]] - moments_start

    solve_start = proc.time()[["elapsed"]]
    beta_new = tryCatch(
      as.numeric(solve_with_fallback(state_moments$XtWX, state_moments$XtWz)$betahat),
      error = function(e) beta
    )
    names(beta_new) = design_cols
    solve_time = proc.time()[["elapsed"]] - solve_start

    dev = state_moments$deviance
    rel_change = NA_real_
    if (is.finite(dev_old) && is.finite(dev)) {
      rel_change = abs(dev_old - dev) / (abs(dev) + 0.1)
    }

    if (verbose) {
      emit_dbglm_iteration_log(
        engine = "duckdb",
        iter = iter,
        deviance = dev,
        rel_change = rel_change,
        beta = beta_new,
        step_times = c(
          fe = fe_time,
          moments = moments_time,
          solve = solve_time,
          total = proc.time()[["elapsed"]] - iter_start
        ),
        fe_sweeps = fe_result$n_iter
      )
    }

    if (is.finite(rel_change)) {
      if (rel_change < tolerance) {
        beta = beta_new
        converged = TRUE
        if (verbose) {
          message(sprintf("[dbglm] Converged at iteration %d (dev = %.6f)", iter, dev))
        }
        break
      }
    }

    beta = beta_new
    dev_old = dev
  }

  if (!converged) {
    warning(sprintf("[dbglm] Did not converge after %d iterations (dev = %.6f)", max_iterations, dev))
  }

  duckdb_update_fe_foc(
    conn = conn,
    table_name = design_table,
    design_cols_sql = design_cols_sql,
    fe = fe,
    fam_info = fam_info,
    beta = beta,
    alpha_tables = alpha_tables,
    tolerance = max(tolerance, 1e-10)
  )
  duckdb_build_state_table(
    conn = conn,
    table_name = design_table,
    state_table = state_table,
    design_cols_sql = design_cols_sql,
    group_cols = state_group_cols,
    fe = fe,
    fam_info = fam_info,
    beta = beta,
    alpha_tables = alpha_tables,
    include_score_sq = vcov_type == "hc1",
    include_mu = vcov_type == "cluster"
  )

  final_state = duckdb_query_state_moments(
    conn = conn,
    table_name = design_table,
    design_cols_sql = design_cols_sql,
    result_names = design_cols,
    fe = fe,
    fam_info = fam_info,
    beta = beta,
    alpha_tables = alpha_tables
  )
  alpha = duckdb_fetch_alpha(conn, alpha_tables)
  betahat = matrix(beta, ncol = 1, dimnames = list(design_cols, NULL))

  normalized = normalize_glm_parameters(
    betahat = betahat,
    alpha = alpha,
    compressed_dat = fe_frame,
    fe = fe
  )
  betahat_std = normalized$betahat
  fe_vector = normalized$fe_vector
  coef_full = normalized$coef_full
  p_full = compute_glm_parameter_count(
    X = matrix(0, nrow = 0, ncol = length(design_cols), dimnames = list(NULL, design_cols)),
    compressed_dat = fe_frame,
    fe = fe
  )

  vcov_result = compute_glm_vcov_duckdb(
    conn = conn,
    state_table = state_table,
    design_cols_sql = design_cols_sql,
    result_names = design_cols,
    fe = fe,
    fam_info = fam_info,
    vcov_type = vcov_type,
    nobs_orig = nobs_orig,
    df_res = max(nobs_orig - p_full, 1),
    deviance = final_state$deviance,
    token = token,
    from_statement = from_statement,
    group_cols = group_cols,
    cluster_var = cluster_var,
    yvar = yvar
  )
  vcov_mat = vcov_result$vcov_mat

  coefs = as.numeric(betahat_std)
  names(coefs) = rownames(betahat_std)
  ses = sqrt(diag(vcov_mat))
  zvals = coefs / ses
  pvals = 2 * pnorm(-abs(zvals))
  coeftable = cbind(
    estimate = coefs,
    std.error = ses,
    statistic = zvals,
    p.values = pvals
  )
  rownames(coeftable) = names(coefs)

  all_coef_names = rownames(coeftable)
  all_coef_names = all_coef_names[all_coef_names != "(Intercept)"]
  design_pattern = paste0("^(", paste(standardize_coef_names(if (has_interactions) xvar_names else xvars), collapse = "|"), ")")
  coef_names = all_coef_names[grepl(design_pattern, all_coef_names)]

  if (length(fe) && length(fe_vector)) {
    fe_ct = cbind(
      estimate = as.numeric(fe_vector),
      std.error = rep(NA_real_, length(fe_vector)),
      statistic = rep(NA_real_, length(fe_vector)),
      p.values = rep(NA_real_, length(fe_vector))
    )
    rownames(fe_ct) = names(fe_vector)
    colnames(fe_ct) = colnames(coeftable)
    coeftable = rbind(coeftable, fe_ct)
  }

  null_deviance = compute_null_deviance_duckdb(conn, comp_table, fam_info)
  pseudo_r2 = 1 - final_state$deviance / null_deviance

  result = list(
    coeftable = coeftable,
    vcov = vcov_mat,
    family = fam_info,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvars),
    fe = fe,
    nobs = nobs_comp,
    nobs_orig = nobs_orig,
    df_residual = max(nobs_orig - p_full, 1),
    deviance = final_state$deviance,
    null_deviance = null_deviance,
    pseudo_r2 = pseudo_r2,
    n_iter = iter,
    converged = converged,
    query_string = query_string,
    compression_ratio = nobs_comp / max(nobs_orig, 1),
    data = NULL,
    mu = NULL,
    eta = NULL,
    betahat = betahat_std,
    coef_full = coef_full,
    alpha = normalized$alpha,
    predict_formula = prediction_spec$formula,
    predict_slope_formula = prediction_spec$slope_formula,
    predict_xlevels = prediction_spec$xlevels,
    predict_contrasts = prediction_spec$contrasts,
    collin.var = standardize_coef_names(collin_vars),
    coef_names = coef_names,
    engine = "duckdb"
  )

  class(result) = c("dbglm", class(result))
  result
}


#' Generate a unique temp token for dbglm helpers
#' @keywords internal
make_dbglm_temp_token = function() {
  gsub("[^0-9]", "", format(Sys.time(), "%Y%m%d%H%M%OS6"))
}


#' Drop a temp table if it exists
#' @keywords internal
drop_temp_table_safe = function(conn, table_name) {
  try(DBI::dbExecute(conn, sprintf("DROP TABLE IF EXISTS %s", table_name)), silent = TRUE)
  invisible(NULL)
}


#' Convert numeric scalar to a SQL literal
#' @keywords internal
sql_num = function(x) {
  if (any(!is.finite(x))) {
    stop("Non-finite values cannot be embedded in SQL literals.", call. = FALSE)
  }
  format(x, digits = 17, scientific = FALSE, trim = TRUE)
}


#' Build a linear predictor expression for DuckDB
#' @keywords internal
duckdb_linear_predictor_expr = function(beta, design_cols_sql, table_alias = "d") {
  if (!length(beta)) {
    return("0.0")
  }
  terms = paste0(sql_num(beta), " * ", table_alias, ".", design_cols_sql)
  paste(terms, collapse = " + ")
}


#' Build FE alpha join clauses for DuckDB
#' @keywords internal
duckdb_alpha_join_sql = function(alpha_tables, fe, exclude = NULL, table_alias = "d") {
  keep_fe = setdiff(fe, exclude)
  if (!length(keep_fe)) {
    return(list(join_sql = "", offset_expr = "0.0"))
  }

  alias_map = setNames(paste0("a", seq_along(keep_fe)), keep_fe)
  join_sql = paste(vapply(
    keep_fe,
    function(f) sprintf("LEFT JOIN %s %s ON %s.%s = %s.level", alpha_tables[[f]], alias_map[[f]], table_alias, f, alias_map[[f]]),
    character(1)
  ), collapse = "\n")
  offset_expr = paste(sprintf("COALESCE(%s.alpha, 0.0)", alias_map), collapse = " + ")
  list(join_sql = join_sql, offset_expr = offset_expr)
}


#' Build reusable DuckDB state expressions for GLM IRLS
#' @keywords internal
duckdb_state_expressions = function(
  design_cols_sql,
  fe,
  fam_info,
  beta,
  alpha_tables,
  table_alias = "d"
) {
  joins = duckdb_alpha_join_sql(alpha_tables, fe, table_alias = table_alias)
  xb_expr = duckdb_linear_predictor_expr(beta, design_cols_sql, table_alias = table_alias)
  fe_offset_expr = joins$offset_expr
  eta_expr = paste0("(", xb_expr, ") + (", fe_offset_expr, ")")
  mu_expr = paste0("EXP(", eta_expr, ")")
  mean_y_expr = paste0(table_alias, ".sum_y / ", table_alias, ".n_cell")
  z_minus_fe_expr = paste0("(", xb_expr, ") + ((", mean_y_expr, ") - (", mu_expr, ")) / (", mu_expr, ")")
  w_expr = switch(
    fam_info$family,
    "poisson" = paste0(table_alias, ".n_cell * (", mu_expr, ")"),
    "Gamma" = paste0(table_alias, ".n_cell"),
    "gaussian" = paste0(table_alias, ".n_cell * (", mu_expr, ") * (", mu_expr, ")")
  )
  score_sq_expr = switch(
    fam_info$family,
    "poisson" = paste0("GREATEST(", table_alias, ".sum_y_sq - 2 * (", mu_expr, ") * ", table_alias, ".sum_y + ", table_alias, ".n_cell * (", mu_expr, ") * (", mu_expr, "), 0.0)"),
    "Gamma" = paste0("GREATEST((", table_alias, ".sum_y_sq / (", mu_expr, ") / (", mu_expr, ")) - 2 * ", table_alias, ".sum_y / (", mu_expr, ") + ", table_alias, ".n_cell, 0.0)"),
    "gaussian" = paste0("GREATEST(((", mu_expr, ") * (", mu_expr, ")) * (", table_alias, ".sum_y_sq - 2 * (", mu_expr, ") * ", table_alias, ".sum_y + ", table_alias, ".n_cell * (", mu_expr, ") * (", mu_expr, ")), 0.0)")
  )
  dev_expr = switch(
    fam_info$family,
    "poisson" = paste0("2 * (", table_alias, ".sum_y_log_y - ", table_alias, ".sum_y * LN(", mu_expr, ") - (", table_alias, ".sum_y - ", table_alias, ".n_cell * ", mu_expr, "))"),
    "Gamma" = paste0("2 * (-", table_alias, ".sum_log_y + ", table_alias, ".n_cell * LN(", mu_expr, ") + ", table_alias, ".sum_y / ", mu_expr, " - ", table_alias, ".n_cell)"),
    "gaussian" = paste0(table_alias, ".sum_y_sq - 2 * ", mu_expr, " * ", table_alias, ".sum_y + ", table_alias, ".n_cell * ", mu_expr, " * ", mu_expr)
  )

  list(
    join_sql = joins$join_sql,
    fe_offset_expr = fe_offset_expr,
    xb_expr = xb_expr,
    eta_expr = eta_expr,
    mu_expr = mu_expr,
    z_minus_fe_expr = z_minus_fe_expr,
    w_expr = w_expr,
    score_sq_expr = score_sq_expr,
    dev_expr = dev_expr
  )
}


#' Build a DuckDB SELECT for the current GLM state
#' @keywords internal
duckdb_state_select_sql = function(
  table_name,
  design_cols_sql,
  group_cols,
  fe,
  fam_info,
  beta,
  alpha_tables,
  include_w_diag = TRUE,
  include_score_sq = FALSE,
  include_mu = FALSE
) {
  exprs = duckdb_state_expressions(
    design_cols_sql = design_cols_sql,
    fe = fe,
    fam_info = fam_info,
    beta = beta,
    alpha_tables = alpha_tables
  )

  passthrough_cols = setdiff(unique(c(fe, group_cols)), design_cols_sql)
  select_cols = c(
    "d.cell_id",
    if (length(passthrough_cols)) paste0("d.", passthrough_cols),
    paste0("d.", design_cols_sql)
  )
  if (include_w_diag) {
    select_cols = c(select_cols, paste0("(", exprs$w_expr, ") AS w_diag"))
  }
  if (include_score_sq) {
    select_cols = c(select_cols, paste0("(", exprs$score_sq_expr, ") AS score_sq"))
  }
  if (include_mu) {
    select_cols = c(select_cols, paste0("(", exprs$mu_expr, ") AS mu"))
  }

  paste0(
    "SELECT ",
    paste(select_cols, collapse = ", "),
    " FROM ",
    table_name,
    " d\n",
    if (nzchar(exprs$join_sql)) paste0(exprs$join_sql, "\n") else ""
  )
}


#' Fetch compressed row/original row counts from a DuckDB temp table
#' @keywords internal
duckdb_fetch_compact_counts = function(conn, table_name) {
  counts = DBI::dbGetQuery(
    conn,
    sprintf(
      "SELECT COUNT(*) AS compressed_rows, SUM(n_cell) AS original_rows FROM %s",
      table_name
    )
  )
  list(
    compressed_rows = as.numeric(counts$compressed_rows[[1]]),
    original_rows = as.numeric(counts$original_rows[[1]])
  )
}


#' Fetch FE levels from a DuckDB temp table
#' @keywords internal
duckdb_fetch_fe_levels = function(conn, table_name, fe) {
  levels = setNames(vector("list", length(fe)), fe)
  for (f in fe) {
    levels[[f]] = as.character(DBI::dbGetQuery(
      conn,
      sprintf("SELECT DISTINCT %s AS level FROM %s ORDER BY level", f, table_name)
    )$level)
  }
  levels
}


#' Create a zero-row factor frame carrying FE levels
#' @keywords internal
make_glm_levels_frame = function(fe_levels) {
  if (!length(fe_levels)) {
    return(data.frame())
  }

  out = setNames(vector("list", length(fe_levels)), names(fe_levels))
  for (f in names(fe_levels)) {
    out[[f]] = factor(character(0), levels = fe_levels[[f]])
  }
  as.data.frame(out, stringsAsFactors = TRUE)
}


#' Create the DuckDB slope design table for dbglm
#' @keywords internal
create_duckdb_design_table = function(conn, comp_table, design_table, fml, fe, fam_info, group_cols) {
  rhs_formula = formula(fml, lhs = 0, rhs = 1)
  rhs_terms = terms(rhs_formula)
  intercept = attr(rhs_terms, "intercept") == 1

  sql_design = sql_model_matrix(
    rhs_formula,
    conn = conn,
    table = comp_table,
    expand = "all",
    fe_vars = fe
  )

  slope_select = character(0)
  result_names = character(0)
  sql_names = character(0)

  if (intercept) {
    slope_select = c(slope_select, "1.0 AS __dbglm_intercept")
    result_names = c(result_names, "(Intercept)")
    sql_names = c(sql_names, "__dbglm_intercept")
  }
  if (length(sql_design$col_names)) {
    slope_select = c(
      slope_select,
      paste0(sql_design$select_exprs, " AS ", sql_design$col_names)
    )
    result_names = c(result_names, standardize_coef_names(sql_design$col_names))
    sql_names = c(sql_names, sql_design$col_names)
  }

  state_group_cols = unique(c(fe, group_cols))
  passthrough_cols = setdiff(state_group_cols, unique(c(fe, sql_names)))

  stats_cols = c("cell_id", fe, "n_cell", "sum_y", "sum_y_sq")
  if (fam_info$family == "poisson") {
    stats_cols = c(stats_cols, "sum_y_log_y")
  } else if (fam_info$family == "Gamma") {
    stats_cols = c(stats_cols, "sum_log_y")
  }

  create_temp_table_as(
    conn = conn,
    table_name = design_table,
    select_sql = paste0(
      "SELECT ",
      paste(c(stats_cols, passthrough_cols, slope_select), collapse = ", "),
      " FROM ",
      comp_table
    ),
    backend = "duckdb"
  )

  list(
    sql_names = sql_names,
    result_names = result_names,
    state_group_cols = state_group_cols
  )
}


#' Initialize DuckDB FE alpha tables
#' @keywords internal
duckdb_initialize_alpha_tables = function(conn, table_name, fe, token) {
  alpha_tables = setNames(vector("character", length(fe)), fe)
  for (f in fe) {
    tbl = paste0("__dbglm_alpha_", gsub("[^A-Za-z0-9]", "_", f), "_", token)
    drop_temp_table_safe(conn, tbl)
    create_temp_table_as(
      conn = conn,
      table_name = tbl,
      select_sql = sprintf(
        "SELECT DISTINCT %s AS level, 0.0 AS alpha FROM %s ORDER BY level",
        f,
        table_name
      ),
      backend = "duckdb"
    )
    alpha_tables[[f]] = tbl
  }
  alpha_tables
}


#' Apply one-shot Poisson separation removal in DuckDB
#' @keywords internal
apply_duckdb_poisson_separation = function(conn, table_name, fe) {
  if (!length(fe)) {
    return(list(n_removed = 0, n_separated = 0L))
  }

  zero_tables = character(0)
  on.exit({
    for (tbl in zero_tables) drop_temp_table_safe(conn, tbl)
  }, add = TRUE)

  for (f in fe) {
    zero_tbl = paste0(table_name, "__zero__", gsub("[^A-Za-z0-9]", "_", f))
    drop_temp_table_safe(conn, zero_tbl)
    create_temp_table_as(
      conn = conn,
      table_name = zero_tbl,
      select_sql = sprintf(
        "SELECT %s AS level FROM %s GROUP BY %s HAVING SUM(sum_y) = 0",
        f,
        table_name,
        f
      ),
      backend = "duckdb"
    )
    zero_tables = c(zero_tables, zero_tbl)
  }

  removed = DBI::dbGetQuery(
    conn,
    paste0(
      "SELECT COALESCE(SUM(n_cell), 0) AS n_removed, COUNT(*) AS n_separated FROM ",
      table_name,
      " base WHERE ",
      paste(vapply(
        fe,
        function(f) sprintf("base.%s IN (SELECT level FROM %s__zero__%s)", f, table_name, gsub("[^A-Za-z0-9]", "_", f)),
        character(1)
      ), collapse = " OR ")
    )
  )

  DBI::dbExecute(
    conn,
    paste0(
      "DELETE FROM ",
      table_name,
      " WHERE ",
      paste(vapply(
        fe,
        function(f) sprintf("%s IN (SELECT level FROM %s__zero__%s)", f, table_name, gsub("[^A-Za-z0-9]", "_", f)),
        character(1)
      ), collapse = " OR ")
    )
  )

  list(
    n_removed = as.numeric(removed$n_removed[[1]]),
    n_separated = as.integer(removed$n_separated[[1]])
  )
}


#' Update FE closed-form solutions inside DuckDB
#' @keywords internal
duckdb_update_fe_foc = function(
  conn,
  table_name,
  design_cols_sql,
  fe,
  fam_info,
  beta,
  alpha_tables,
  tolerance = 1e-10,
  max_iterations = 100L
) {
  if (!length(fe)) {
    return(list(converged = TRUE, n_iter = 0L))
  }

  xb_expr = duckdb_linear_predictor_expr(beta, design_cols_sql)
  converged = FALSE
  iter = 0L

  for (iter in seq_len(max_iterations)) {
    max_change = 0

    for (f in fe) {
      joins = duckdb_alpha_join_sql(alpha_tables, fe, exclude = f)
      eta_without = if (joins$offset_expr == "0.0") {
        paste0("(", xb_expr, ")")
      } else {
        paste0("(", xb_expr, ") + (", joins$offset_expr, ")")
      }
      mu_without = paste0("EXP(", eta_without, ")")

      alpha_new_tbl = paste0(alpha_tables[[f]], "__new")
      drop_temp_table_safe(conn, alpha_new_tbl)

      alpha_expr = switch(
        fam_info$family,
        "poisson" = sprintf("LN(SUM(d.sum_y) / SUM(d.n_cell * %s))", mu_without),
        "Gamma" = sprintf("LN(SUM(d.sum_y / %s) / SUM(d.n_cell))", mu_without),
        "gaussian" = sprintf("LN(SUM(d.sum_y * %s) / SUM(d.n_cell * %s * %s))", mu_without, mu_without, mu_without)
      )

      create_temp_table_as(
        conn = conn,
        table_name = alpha_new_tbl,
        select_sql = paste0(
          "SELECT d.", f, " AS level,\n",
          "       COALESCE(", alpha_expr, ", 0.0) AS alpha\n",
          "FROM ", table_name, " d\n",
          if (nzchar(joins$join_sql)) paste0(joins$join_sql, "\n") else "",
          "GROUP BY d.", f
        ),
        backend = "duckdb"
      )

      change = DBI::dbGetQuery(
        conn,
        sprintf(
          "SELECT MAX(ABS(COALESCE(n.alpha, 0.0) - COALESCE(o.alpha, 0.0))) AS max_change
           FROM %s n
           LEFT JOIN %s o USING(level)",
          alpha_new_tbl,
          alpha_tables[[f]]
        )
      )$max_change[[1]]
      max_change = max(max_change, ifelse(is.na(change), 0, as.numeric(change)))

      drop_temp_table_safe(conn, alpha_tables[[f]])
      DBI::dbExecute(conn, sprintf("ALTER TABLE %s RENAME TO %s", alpha_new_tbl, alpha_tables[[f]]))
    }

    if (max_change < tolerance) {
      converged = TRUE
      break
    }
  }

  list(converged = converged, n_iter = iter)
}


#' Build the current DuckDB GLM state table
#' @keywords internal
duckdb_build_state_table = function(
  conn,
  table_name,
  state_table,
  design_cols_sql,
  group_cols,
  fe,
  fam_info,
  beta,
  alpha_tables,
  include_score_sq = FALSE,
  include_mu = FALSE
) {
  drop_temp_table_safe(conn, state_table)

  create_temp_table_as(
    conn = conn,
    table_name = state_table,
    select_sql = duckdb_state_select_sql(
      table_name = table_name,
      design_cols_sql = design_cols_sql,
      group_cols = group_cols,
      fe = fe,
      fam_info = fam_info,
      beta = beta,
      alpha_tables = alpha_tables,
      include_w_diag = TRUE,
      include_score_sq = include_score_sq,
      include_mu = include_mu
    ),
    backend = "duckdb"
  )
}


#' Query IRLS moments from a DuckDB state table
#' @keywords internal
duckdb_query_state_moments = function(
  conn,
  table_name,
  design_cols_sql,
  result_names,
  fe,
  fam_info,
  beta,
  alpha_tables
) {
  exprs = duckdb_state_expressions(
    design_cols_sql = design_cols_sql,
    fe = fe,
    fam_info = fam_info,
    beta = beta,
    alpha_tables = alpha_tables
  )
  state_select = paste0(
    "SELECT ",
    paste(
      c(
        paste0("d.", design_cols_sql),
        paste0("(", exprs$w_expr, ") AS w_diag"),
        paste0("(", exprs$z_minus_fe_expr, ") AS z_tilde"),
        paste0("(", exprs$dev_expr, ") AS dev_term")
      ),
      collapse = ", "
    ),
    " FROM ",
    table_name,
    " d\n",
    if (nzchar(exprs$join_sql)) paste0(exprs$join_sql, "\n") else ""
  )
  pair_sql = character(0)
  for (i in seq_along(design_cols_sql)) {
    for (j in i:length(design_cols_sql)) {
      pair_sql = c(
        pair_sql,
        sprintf(
          "SUM(w_diag * %s * %s) AS xtwx_%d_%d",
          design_cols_sql[[i]],
          design_cols_sql[[j]],
          i,
          j
        )
      )
    }
  }
  rhs_sql = vapply(
    seq_along(design_cols_sql),
    function(i) sprintf("SUM(w_diag * %s * z_tilde) AS rhs_%d", design_cols_sql[[i]], i),
    character(1)
  )
  query = paste0(
    "WITH state AS (\n",
    state_select,
    "\n)\nSELECT\n  ",
    paste(c(pair_sql, rhs_sql, "SUM(dev_term) AS deviance"), collapse = ",\n  "),
    "\nFROM state"
  )
  res = DBI::dbGetQuery(conn, query)

  list(
    XtWX = duckdb_unpack_square_matrix(res, design_cols_sql, result_names, "xtwx"),
    XtWz = duckdb_unpack_rhs(res, result_names, "rhs"),
    deviance = as.numeric(res$deviance[[1]])
  )
}


#' Query the final deviance and score residuals from a DuckDB state table
#' @keywords internal
duckdb_query_final_state = function(conn, state_table, design_cols_sql, result_names) {
  res = DBI::dbGetQuery(
    conn,
    paste0(
      "SELECT SUM(dev_term) AS deviance FROM ",
      state_table
    )
  )
  list(deviance = as.numeric(res$deviance[[1]]))
}


#' Absorb slope columns by FE inside DuckDB
#' @keywords internal
duckdb_absorb_matrix = function(
  conn,
  table_name,
  fe,
  column_names,
  weight_col,
  prefix,
  tolerance = 1e-10,
  max_iterations = 200L
) {
  residual_table = paste0("__dbglm_abs_resid_", prefix)
  drop_temp_table_safe(conn, residual_table)
  create_temp_table_as(
    conn = conn,
    table_name = residual_table,
    select_sql = paste0(
      "SELECT cell_id, ",
      paste(column_names, collapse = ", "),
      " FROM ",
      table_name
    ),
    backend = "duckdb"
  )

  effect_tables = setNames(vector("character", length(fe)), fe)
  for (f in fe) {
    tbl = paste0("__dbglm_abs_eff_", prefix, "_", gsub("[^A-Za-z0-9]", "_", f))
    drop_temp_table_safe(conn, tbl)
    create_temp_table_as(
      conn = conn,
      table_name = tbl,
      select_sql = paste0(
        "SELECT DISTINCT ", f, " AS level, ",
        paste(sprintf("0.0 AS %s", column_names), collapse = ", "),
        " FROM ", table_name, " ORDER BY level"
      ),
      backend = "duckdb"
    )
    effect_tables[[f]] = tbl
  }

  if (!length(fe) || !length(column_names)) {
    return(list(residual_table = residual_table, effect_tables = effect_tables, converged = TRUE, n_iter = 0L))
  }

  converged = FALSE
  iter = 0L

  for (iter in seq_len(max_iterations)) {
    max_change = 0

    for (f in fe) {
      old_tbl = effect_tables[[f]]
      added_tbl = paste0(old_tbl, "__add")
      new_tbl = paste0(old_tbl, "__new")
      drop_temp_table_safe(conn, added_tbl)
      drop_temp_table_safe(conn, new_tbl)

      create_temp_table_as(
        conn = conn,
        table_name = added_tbl,
        select_sql = paste0(
          "SELECT r.cell_id, ",
          paste(sprintf("r.%1$s + COALESCE(e.%1$s, 0.0) AS %1$s", column_names), collapse = ", "),
          " FROM ", residual_table, " r\n",
          "JOIN ", table_name, " d USING(cell_id)\n",
          "LEFT JOIN ", old_tbl, " e ON d.", f, " = e.level"
        ),
        backend = "duckdb"
      )

      create_temp_table_as(
        conn = conn,
        table_name = new_tbl,
        select_sql = paste0(
          "WITH agg AS (\n",
          "  SELECT d.", f, " AS level,\n",
          "         ", paste(sprintf("SUM(a.%1$s * d.%2$s) / SUM(d.%2$s) AS %1$s", column_names, weight_col), collapse = ",\n         "), "\n",
          "  FROM ", added_tbl, " a\n",
          "  JOIN ", table_name, " d USING(cell_id)\n",
          "  GROUP BY d.", f, "\n",
          "), ordered AS (\n",
          "  SELECT *, ROW_NUMBER() OVER (ORDER BY level) AS rn FROM agg\n",
          ")\n",
          "SELECT level, ",
          paste(sprintf("CASE WHEN rn = 1 THEN 0.0 ELSE %1$s END AS %1$s", column_names), collapse = ", "),
          " FROM ordered"
        ),
        backend = "duckdb"
      )

      change_query = paste0(
        "SELECT GREATEST(",
        paste(sprintf("MAX(ABS(COALESCE(n.%1$s, 0.0) - COALESCE(o.%1$s, 0.0)))", column_names), collapse = ", "),
        ") AS max_change\n",
        "FROM ", new_tbl, " n\n",
        "LEFT JOIN ", old_tbl, " o USING(level)"
      )
      change = DBI::dbGetQuery(conn, change_query)$max_change[[1]]
      max_change = max(max_change, ifelse(is.na(change), 0, as.numeric(change)))

      drop_temp_table_safe(conn, residual_table)
      create_temp_table_as(
        conn = conn,
        table_name = residual_table,
        select_sql = paste0(
          "SELECT a.cell_id, ",
          paste(sprintf("a.%1$s - COALESCE(e.%1$s, 0.0) AS %1$s", column_names), collapse = ", "),
          " FROM ", added_tbl, " a\n",
          "JOIN ", table_name, " d USING(cell_id)\n",
          "LEFT JOIN ", new_tbl, " e ON d.", f, " = e.level"
        ),
        backend = "duckdb"
      )

      drop_temp_table_safe(conn, added_tbl)
      drop_temp_table_safe(conn, old_tbl)
      DBI::dbExecute(conn, sprintf("ALTER TABLE %s RENAME TO %s", new_tbl, old_tbl))
    }

    if (max_change < tolerance) {
      converged = TRUE
      break
    }
  }

  list(
    residual_table = residual_table,
    effect_tables = effect_tables,
    converged = converged,
    n_iter = iter
  )
}


#' Build SQL fragments for weighted moment matrices
#' @keywords internal
duckdb_moment_pair_sql = function(lhs_cols, rhs_cols, weight_col, prefix) {
  pieces = character(0)
  for (i in seq_along(lhs_cols)) {
    for (j in seq_along(rhs_cols)) {
      if (identical(lhs_cols, rhs_cols) && j < i) next
      pieces = c(
        pieces,
        sprintf(
          "SUM(b.%s * r.%s * r.%s) AS %s_%d_%d",
          weight_col,
          lhs_cols[[i]],
          rhs_cols[[j]],
          prefix,
          i,
          j
        )
      )
    }
  }
  pieces
}


#' Unpack a square matrix from DuckDB aggregate output
#' @keywords internal
duckdb_unpack_square_matrix = function(res, col_names, result_names, prefix) {
  p = length(col_names)
  out = matrix(0, p, p, dimnames = list(result_names, result_names))
  for (i in seq_len(p)) {
    for (j in i:p) {
      val = as.numeric(res[[sprintf("%s_%d_%d", prefix, i, j)]][[1]])
      out[i, j] = val
      out[j, i] = val
    }
  }
  out
}


#' Unpack a RHS vector from DuckDB aggregate output
#' @keywords internal
duckdb_unpack_rhs = function(res, result_names, prefix) {
  out = matrix(vapply(seq_along(result_names), function(i) as.numeric(res[[sprintf("%s_%d", prefix, i)]][[1]]), numeric(1)), ncol = 1)
  rownames(out) = result_names
  out
}


#' Query moment matrices from an absorbed residual table
#' @keywords internal
duckdb_query_residual_moments = function(
  conn,
  residual_table,
  base_table,
  column_names,
  result_names,
  weight_col,
  rhs_col = NULL
) {
  pair_sql = duckdb_moment_pair_sql(column_names, column_names, weight_col = weight_col, prefix = "xtx")
  rhs_sql = if (!is.null(rhs_col)) {
    vapply(
      seq_along(column_names),
      function(i) sprintf("SUM(r.%s * b.%s) AS rhs_%d", column_names[[i]], rhs_col, i),
      character(1)
    )
  } else {
    character(0)
  }
  query = paste0(
    "SELECT\n  ",
    paste(c(pair_sql, rhs_sql), collapse = ",\n  "),
    "\nFROM ", residual_table, " r\n",
    "JOIN ", base_table, " b USING(cell_id)"
  )
  res = DBI::dbGetQuery(conn, query)

  list(
    XtX = duckdb_unpack_square_matrix(res, column_names, result_names, "xtx"),
    Xty = if (!is.null(rhs_col)) duckdb_unpack_rhs(res, result_names, "rhs") else NULL
  )
}


#' Fetch FE alpha solutions from DuckDB
#' @keywords internal
duckdb_fetch_alpha = function(conn, alpha_tables) {
  alpha = setNames(vector("list", length(alpha_tables)), names(alpha_tables))
  for (f in names(alpha_tables)) {
    dat = DBI::dbGetQuery(
      conn,
      sprintf("SELECT level, alpha FROM %s ORDER BY level", alpha_tables[[f]])
    )
    alpha[[f]] = setNames(as.numeric(dat$alpha), as.character(dat$level))
  }
  alpha
}


#' Compute null deviance directly in DuckDB
#' @keywords internal
compute_null_deviance_duckdb = function(conn, table_name, fam_info) {
  totals = DBI::dbGetQuery(
    conn,
    sprintf("SELECT SUM(sum_y) AS total_y, SUM(n_cell) AS total_n FROM %s", table_name)
  )
  total_y = as.numeric(totals$total_y[[1]])
  total_n = as.numeric(totals$total_n[[1]])
  mu_null = total_y / total_n

  query = switch(
    fam_info$family,
    "poisson" = sprintf(
      "SELECT SUM(2 * (sum_y_log_y - sum_y * LN(%s) - (sum_y - n_cell * %s))) AS deviance FROM %s",
      sql_num(mu_null),
      sql_num(mu_null),
      table_name
    ),
    "Gamma" = sprintf(
      "SELECT SUM(2 * (-sum_log_y + n_cell * LN(%s) + sum_y / %s - n_cell)) AS deviance FROM %s",
      sql_num(mu_null),
      sql_num(mu_null),
      table_name
    ),
    "gaussian" = sprintf(
      "SELECT SUM(sum_y_sq - 2 * %s * sum_y + n_cell * %s * %s) AS deviance FROM %s",
      sql_num(mu_null),
      sql_num(mu_null),
      sql_num(mu_null),
      table_name
    )
  )
  as.numeric(DBI::dbGetQuery(conn, query)$deviance[[1]])
}


#' Compute GLM vcov using DuckDB state tables
#' @keywords internal
compute_glm_vcov_duckdb = function(
  conn,
  state_table,
  design_cols_sql,
  result_names,
  fe,
  fam_info,
  vcov_type,
  nobs_orig,
  df_res,
  deviance,
  token,
  from_statement,
  group_cols,
  cluster_var,
  yvar
) {
  absorbed = duckdb_absorb_matrix(
    conn = conn,
    table_name = state_table,
    fe = fe,
    column_names = design_cols_sql,
    weight_col = "w_diag",
    prefix = paste0("vcov_", token)
  )
  on.exit({
    drop_temp_table_safe(conn, absorbed$residual_table)
    for (tbl in absorbed$effect_tables) drop_temp_table_safe(conn, tbl)
  }, add = TRUE)

  info = duckdb_query_residual_moments(
    conn = conn,
    residual_table = absorbed$residual_table,
    base_table = state_table,
    column_names = design_cols_sql,
    result_names = result_names,
    weight_col = "w_diag"
  )
  XtWX_inv = solve_with_fallback(info$XtX, diag(ncol(info$XtX)))$XtX_inv

  if (vcov_type == "iid") {
    phi = switch(
      fam_info$family,
      "poisson" = 1,
      "Gamma" = deviance / df_res,
      "gaussian" = deviance / df_res
    )
    vcov_mat = phi * XtWX_inv
    attr(vcov_mat, "type") = "iid"
  } else if (vcov_type == "hc1") {
    meat = duckdb_query_residual_moments(
      conn = conn,
      residual_table = absorbed$residual_table,
      base_table = state_table,
      column_names = design_cols_sql,
      result_names = result_names,
      weight_col = "score_sq"
    )$XtX
    scale_hc1 = nobs_orig / df_res
    vcov_mat = scale_hc1 * (XtWX_inv %*% meat %*% XtWX_inv)
    attr(vcov_mat, "type") = "hc1"
  } else if (vcov_type == "cluster") {
    meat = duckdb_query_cluster_meat(
      conn = conn,
      residual_table = absorbed$residual_table,
      state_table = state_table,
      from_statement = from_statement,
      group_cols = group_cols,
      cluster_var = cluster_var,
      yvar = yvar,
      design_cols_sql = design_cols_sql,
      result_names = result_names,
      fam_info = fam_info
    )
    n_clusters = attr(meat, "n_clusters")
    if (n_clusters < 2) {
      stop("Cluster-robust vcov requires at least two clusters.", call. = FALSE)
    }
    scale_cr1 = (n_clusters / (n_clusters - 1)) * (nobs_orig / df_res)
    vcov_mat = scale_cr1 * (XtWX_inv %*% meat %*% XtWX_inv)
    attr(vcov_mat, "type") = "cluster"
    attr(vcov_mat, "n_clusters") = n_clusters
  } else {
    stop("Unsupported vcov type for engine = 'duckdb'.", call. = FALSE)
  }

  dimnames(vcov_mat) = list(result_names, result_names)
  list(vcov_mat = vcov_mat)
}


#' Query cluster-robust GLM meat matrix from DuckDB state tables
#' @keywords internal
duckdb_query_cluster_meat = function(
  conn,
  residual_table,
  state_table,
  from_statement,
  group_cols,
  cluster_var,
  yvar,
  design_cols_sql,
  result_names,
  fam_info
) {
  group_cols = unique(group_cols)
  cluster_group_cols = unique(c(cluster_var, group_cols))
  cluster_group_sql = paste(cluster_group_cols, collapse = ", ")
  join_sql = paste(sprintf("c.%1$s = s.%1$s", group_cols), collapse = " AND ")
  score_expr = switch(
    fam_info$family,
    "poisson" = "c.sum_y_gc - c.n_gc * s.mu",
    "Gamma" = "c.sum_y_gc / s.mu - c.n_gc",
    "gaussian" = "s.mu * (c.sum_y_gc - c.n_gc * s.mu)"
  )
  cluster_score_sql = vapply(
    seq_along(design_cols_sql),
    function(i) sprintf("SUM(r.%s * (%s)) AS sg_%d", design_cols_sql[[i]], score_expr, i),
    character(1)
  )
  meat_sql = character(0)
  for (i in seq_along(design_cols_sql)) {
    for (j in i:length(design_cols_sql)) {
      meat_sql = c(
        meat_sql,
        sprintf("SUM(sg_%d * sg_%d) AS meat_%d_%d", i, j, i, j)
      )
    }
  }

  query = paste0(
    "WITH cluster_cell AS (\n",
    "  SELECT ",
    cluster_group_sql,
    ", COUNT(*) AS n_gc, SUM(",
    yvar,
    ") AS sum_y_gc\n",
    "  ",
    from_statement,
    "\n  GROUP BY ",
    cluster_group_sql,
    "\n), cluster_scores AS (\n",
    "  SELECT c.",
    cluster_var,
    " AS cluster_id,\n         ",
    paste(cluster_score_sql, collapse = ",\n         "),
    "\n  FROM cluster_cell c\n",
    "  JOIN ",
    state_table,
    " s ON ",
    join_sql,
    "\n  JOIN ",
    residual_table,
    " r USING(cell_id)\n",
    "  GROUP BY c.",
    cluster_var,
    "\n)\n",
    "SELECT COUNT(*) AS n_clusters,\n       ",
    paste(meat_sql, collapse = ",\n       "),
    "\nFROM cluster_scores"
  )
  res = DBI::dbGetQuery(conn, query)
  meat = duckdb_unpack_square_matrix(res, design_cols_sql, result_names, "meat")
  attr(meat, "n_clusters") = as.integer(res$n_clusters[[1]])
  meat
}


#' Validate GLM family-link combination
#' @keywords internal
validate_family = function(family) {
  if (is.character(family)) {
    family = get(family, mode = "function")()
  }
  if (is.function(family)) {
    family = family()
  }
  if (!inherits(family, "family")) {
    stop("`family` must be a family object (e.g., poisson(), Gamma(link='log')).")
  }

  fam = family$family
  lnk = family$link

  supported = list(
    poisson = "log",
    Gamma = "log",
    gaussian = "log"
  )

  # Special case: gaussian(identity) is OLS → point to dbreg()
  if (fam == "gaussian" && lnk == "identity") {
    stop(
      "gaussian(link='identity') is standard OLS. Use dbreg() instead.",
      call. = FALSE
    )
  }

  if (is.null(supported[[fam]])) {
    stop(
      sprintf("Family '%s' is not supported. Supported families: %s",
              fam, paste(names(supported), collapse = ", ")),
      call. = FALSE
    )
  }

  if (lnk != supported[[fam]]) {
    stop(
      sprintf("Family '%s' with link '%s' is not supported. Use link='%s'.",
              fam, lnk, supported[[fam]]),
      call. = FALSE
    )
  }

  list(
    family = fam,
    link = lnk,
    family_obj = family
  )
}


#' Compress data for GLM via SQL GROUP BY
#' @keywords internal
build_glm_compression_query = function(
  from_statement,
  conn,
  yvar,
  xvars,
  term_labels,
  has_interactions,
  fe,
  fml,
  fam_info,
  verbose
) {
  # Catch for sampled (limited) queries
  if (grepl("LIMIT\\s+\\d+\\s*$", from_statement, ignore.case = TRUE)) {
    from_statement = glue("FROM (SELECT * {from_statement})")
  }

  # Handle interactions
  if (isTRUE(has_interactions)) {
    table_ref = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE)
    sql_design = sql_model_matrix(
      fml, conn, table_ref, expand = "interactions", fe_vars = fe
    )
    select_exprs = paste0(sql_design$select_exprs, " AS ", sql_design$col_names)
    xvars_sql = paste(select_exprs, collapse = ", ")
    xvar_names = sql_design$col_names
  } else {
    xvars_sql = paste(xvars, collapse = ", ")
    xvar_names = xvars
  }

  # FE columns
  fe_sql = if (length(fe)) paste(fe, collapse = ", ") else NULL

  # Combined columns for SELECT and GROUP BY
  all_cols_sql = if (!is.null(fe_sql)) paste(xvars_sql, fe_sql, sep = ", ") else xvars_sql
  group_cols = if (!is.null(fe_sql)) c(xvar_names, fe) else xvar_names
  group_cols_sql = paste(group_cols, collapse = ", ")

  query_string = paste0(
    "SELECT\n    ",
    all_cols_sql,
    ",\n    COUNT(*) AS n_cell,\n",
    "    SUM(", yvar, ") AS sum_y,\n",
    glm_stats_sql(conn, yvar, fam_info),
    "\n",
    from_statement, "\n",
    "GROUP BY ", group_cols_sql
  )

  list(
    query_string = query_string,
    xvar_names = xvar_names,
    group_cols = group_cols
  )
}


#' Compress data for GLM via SQL GROUP BY
#' @keywords internal
compress_for_glm = function(
  from_statement,
  conn,
  yvar,
  xvars,
  term_labels,
  has_interactions,
  fe,
  fml,
  fam_info,
  sql_only,
  verbose
) {
  compression = build_glm_compression_query(
    from_statement = from_statement,
    conn = conn,
    yvar = yvar,
    xvars = xvars,
    term_labels = term_labels,
    has_interactions = has_interactions,
    fe = fe,
    fml = fml,
    fam_info = fam_info,
    verbose = verbose
  )

  if (sql_only) {
    return(compression$query_string)
  }

  if (verbose) message("[dbglm] Executing compression SQL\n")

  compression$data = DBI::dbGetQuery(conn, compression$query_string)
  compression
}


#' Detect separation in Poisson models
#' @keywords internal
detect_separation = function(compressed_dat, fe, fam_info) {
  if (fam_info$family != "poisson") {
    return(list(data = compressed_dat, n_separated = 0L, n_removed = 0L))
  }

  # For each FE, check if any group has sum_y == 0 across all cells
  to_drop = rep(FALSE, nrow(compressed_dat))

  for (f in fe) {
    group_sums = tapply(compressed_dat$sum_y, compressed_dat[[f]], sum)
    zero_groups = names(group_sums)[group_sums == 0]
    if (length(zero_groups) > 0) {
      to_drop = to_drop | (compressed_dat[[f]] %in% zero_groups)
    }
  }

  n_removed = sum(compressed_dat$n_cell[to_drop])
  n_separated = sum(to_drop)

  if (any(to_drop)) {
    compressed_dat = compressed_dat[!to_drop, , drop = FALSE]
    # Re-level factors
    for (f in fe) {
      if (is.factor(compressed_dat[[f]])) {
        compressed_dat[[f]] = droplevels(compressed_dat[[f]])
      }
    }
  }

  list(data = compressed_dat, n_separated = n_separated, n_removed = n_removed)
}


#' IRLS on compressed data
#' @keywords internal
irls_on_compressed = function(
  compressed_dat,
  X,
  fam_info,
  fe,
  tolerance,
  max_iterations,
  verbose,
  nobs_orig
) {
  n_cell = compressed_dat$n_cell
  sum_y = compressed_dat$sum_y
  mean_y = sum_y / n_cell

  # Initialize: log of cell means, clamped
  mu_init = pmax(mean_y, 1e-2)
  eta = log(mu_init)
  fe_state = initialize_fe_state(compressed_dat, fe)

  # Initialize beta from a single WLS step
  mu = exp(eta)
  W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))
  z = eta + (mean_y - mu) / mu  # working response

  XtWX = crossprod(X * sqrt(W_diag))
  XtWz = crossprod(X * W_diag, z)
  beta_init = tryCatch(
    as.numeric(solve_with_fallback(XtWX, XtWz)$betahat),
    error = function(e) rep(0, ncol(X))
  )
  beta = beta_init
  names(beta) = colnames(X)

  dev_old = Inf
  converged = FALSE

  for (iter in seq_len(max_iterations)) {
    iter_start = proc.time()[["elapsed"]]

    # 1. Linear predictor
    eta_xb = as.numeric(X %*% beta)

    # 2. Update FE via closed-form FOC
    fe_time = 0
    fe_sweeps = 0L
    if (length(fe)) {
      fe_start = proc.time()[["elapsed"]]
      fe_state = update_fe_foc(
        compressed_dat = compressed_dat,
        fe = fe,
        fam_info = fam_info,
        eta_xb = eta_xb,
        fe_state = fe_state,
        tolerance = max(tolerance, 1e-10)
      )
      fe_time = proc.time()[["elapsed"]] - fe_start
      fe_sweeps = fe_state$n_iter
      fe_offset = fe_state$offset
    } else {
      fe_offset = rep(0, nrow(compressed_dat))
    }
    eta = eta_xb + fe_offset

    # 3. Mean function
    mu = exp(eta)
    mu = pmax(mu, 1e-10)

    # 4. Working response and weights
    z = eta + (mean_y - mu) / mu
    W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))
    W_diag = pmax(W_diag, 1e-10)

    # 5. WLS step
    wls_start = proc.time()[["elapsed"]]
    Xw = X * sqrt(W_diag)
    XtWX = crossprod(Xw)
    XtWz = crossprod(X * W_diag, z - fe_offset)

    beta_new = tryCatch({
      solve_result = solve_with_fallback(XtWX, XtWz)
      as.numeric(solve_result$betahat)
    }, error = function(e) beta)
    names(beta_new) = colnames(X)
    wls_time = proc.time()[["elapsed"]] - wls_start

    # 6. Deviance
    dev = compute_glm_deviance(compressed_dat, mu, fam_info)

    # 7. Convergence check
    rel_change = NA_real_
    if (is.finite(dev_old) && is.finite(dev)) {
      rel_change = abs(dev_old - dev) / (abs(dev) + 0.1)
    }

    if (verbose) {
      emit_dbglm_iteration_log(
        engine = "r",
        iter = iter,
        deviance = dev,
        rel_change = rel_change,
        beta = beta_new,
        step_times = c(
          fe = fe_time,
          wls = wls_time,
          total = proc.time()[["elapsed"]] - iter_start
        ),
        fe_sweeps = fe_sweeps
      )
    }

    if (is.finite(rel_change)) {
      if (rel_change < tolerance) {
        beta = beta_new
        converged = TRUE
        if (verbose) message(sprintf("[dbglm] Converged at iteration %d (dev = %.6f)", iter, dev))
        break
      }
    }

    beta = beta_new
    dev_old = dev
  }

  if (!converged) {
    warning(sprintf("[dbglm] Did not converge after %d iterations (dev = %.6f)", max_iterations, dev))
  }

  # Final eta and mu
  eta_xb = as.numeric(X %*% beta)
  if (length(fe)) {
    fe_state = update_fe_foc(
      compressed_dat = compressed_dat,
      fe = fe,
      fam_info = fam_info,
      eta_xb = eta_xb,
      fe_state = fe_state,
      tolerance = max(tolerance, 1e-10)
    )
    fe_offset = fe_state$offset
  } else {
    fe_offset = rep(0, nrow(compressed_dat))
  }
  eta = eta_xb + fe_offset
  mu = exp(eta)
  mu = pmax(mu, 1e-10)
  dev = compute_glm_deviance(compressed_dat, mu, fam_info)
  score_resid = compute_glm_score_residual(sum_y, n_cell, mu, fam_info)

  # Final WLS quantities for vcov
  W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))

  betahat = matrix(beta, ncol = 1)
  rownames(betahat) = colnames(X)

  list(
    betahat = betahat,
    alpha = fe_state$alpha,
    mu = mu,
    eta = eta,
    deviance = dev,
    n_iter = iter,
    converged = converged,
    W_diag = W_diag,
    score_resid = score_resid
  )
}


#' IRLS weight per family
#' @keywords internal
irls_weight = function(n_cell, mu, fam_info) {
  switch(fam_info$family,
    "poisson" = n_cell * mu,
    "Gamma" = n_cell,
    "gaussian" = n_cell * mu^2
  )
}


#' Update fixed effects via closed-form FOC
#' @keywords internal
update_fe_foc = function(
  compressed_dat,
  fe,
  fam_info,
  eta_xb,
  fe_state = NULL,
  tolerance = 1e-10,
  max_iterations = 100L
) {
  if (!length(fe)) {
    return(list(alpha = list(), offset = rep(0, nrow(compressed_dat)), converged = TRUE, n_iter = 0L))
  }

  sum_y = compressed_dat$sum_y
  n_cell = compressed_dat$n_cell
  alpha = if (is.null(fe_state$alpha)) initialize_fe_state(compressed_dat, fe)$alpha else fe_state$alpha
  offset = compute_fe_offset(alpha, compressed_dat, fe)
  converged = FALSE

  for (iter in seq_len(max_iterations)) {
    max_change = 0

    for (f in fe) {
      fe_levels = as.character(compressed_dat[[f]])
      alpha_old = alpha[[f]]
      alpha_current = alpha_old[fe_levels]
      eta_without_f = eta_xb + offset - alpha_current
      mu_without_f = pmax(exp(eta_without_f), 1e-10)

      alpha_new = switch(fam_info$family,
        "poisson" = {
          num = tapply(sum_y, fe_levels, sum)
          den = tapply(n_cell * mu_without_f, fe_levels, sum)
          log(num / den)
        },
        "Gamma" = {
          num = tapply(sum_y / mu_without_f, fe_levels, sum)
          den = tapply(n_cell, fe_levels, sum)
          log(num / den)
        },
        "gaussian" = {
          num = tapply(sum_y * mu_without_f, fe_levels, sum)
          den = tapply(n_cell * mu_without_f^2, fe_levels, sum)
          log(num / den)
        }
      )

      alpha_old[names(alpha_new)] = alpha_new
      alpha_old[!is.finite(alpha_old)] = 0
      offset = offset - alpha_current + alpha_old[fe_levels]
      max_change = max(max_change, max(abs(alpha_old[names(alpha_new)] - alpha[[f]][names(alpha_new)])))
      alpha[[f]] = alpha_old
    }

    if (max_change < tolerance) {
      converged = TRUE
      break
    }
  }

  list(alpha = alpha, offset = offset, converged = converged, n_iter = iter)
}


#' Compute GLM deviance
#' @keywords internal
compute_glm_deviance = function(compressed_dat, mu, fam_info) {
  sum_y = compressed_dat$sum_y
  n_cell = compressed_dat$n_cell

  switch(fam_info$family,
    "poisson" = {
      sum_y_log_y = compressed_dat$sum_y_log_y
      dev_terms = 2 * (sum_y_log_y - sum_y * log(mu) - (sum_y - n_cell * mu))
      sum(dev_terms)
    },
    "Gamma" = {
      sum_log_y = compressed_dat$sum_log_y
      dev_terms = 2 * (-sum_log_y + n_cell * log(mu) + sum_y / mu - n_cell)
      sum(dev_terms)
    },
    "gaussian" = {
      sum_y_sq = compressed_dat$sum_y_sq
      dev_terms = sum_y_sq - 2 * mu * sum_y + n_cell * mu^2
      sum(dev_terms)
    }
  )
}


#' Compute null deviance (intercept-only model)
#' @keywords internal
compute_null_deviance = function(compressed_dat, fam_info, nobs_orig) {
  sum_y = compressed_dat$sum_y
  n_cell = compressed_dat$n_cell
  total_y = sum(sum_y)
  total_n = sum(n_cell)

  # Null model: mu = total_y / total_n for all observations
  mu_null = total_y / total_n
  mu_null_vec = rep(mu_null, length(n_cell))

  compute_glm_deviance(compressed_dat, mu_null_vec, fam_info)
}


#' Compute GLM variance-covariance matrix
#' @keywords internal
compute_glm_vcov = function(
  vcov_type,
  X,
  compressed_dat,
  fam_info,
  mu,
  nobs_orig,
  df_res,
  deviance,
  W_diag,
  conn,
  from_statement,
  fe,
  xvar_names,
  has_interactions,
  cluster_var,
  yvar
) {
  X_absorbed = absorb_matrix_by_fe(
    M = X,
    compressed_dat = compressed_dat,
    fe = fe,
    weights = W_diag
  )$residual

  XtWX = crossprod(X_absorbed * sqrt(W_diag))
  XtWX_inv = solve_with_fallback(XtWX, diag(ncol(XtWX)))$XtX_inv
  dimnames(XtWX_inv) = list(colnames(X_absorbed), colnames(X_absorbed))

  if (vcov_type == "iid") {
    phi = switch(fam_info$family,
      "poisson" = 1,
      "Gamma" = deviance / df_res,
      "gaussian" = deviance / df_res
    )
    vcov_mat = phi * XtWX_inv
    attr(vcov_mat, "type") = "iid"

  } else if (vcov_type == "hc1") {
    score_sq = compute_glm_score_residual_sq(compressed_dat, mu, fam_info)
    meat = crossprod(X_absorbed * sqrt(score_sq))
    scale_hc1 = nobs_orig / df_res
    vcov_mat = scale_hc1 * (XtWX_inv %*% meat %*% XtWX_inv)
    attr(vcov_mat, "type") = "hc1"

  } else if (vcov_type == "cluster") {
    meat = compute_glm_meat_cluster(
      conn = conn,
      from_statement = from_statement,
      compressed_dat = compressed_dat,
      X = X_absorbed,
      mu = mu,
      fam_info = fam_info,
      fe = fe,
      xvar_names = xvar_names,
      has_interactions = has_interactions,
      cluster_var = cluster_var,
      yvar = yvar
    )
    n_clusters = attr(meat, "n_clusters")
    if (n_clusters < 2) {
      stop("Cluster-robust vcov requires at least two clusters.", call. = FALSE)
    }
    scale_cr1 = (n_clusters / (n_clusters - 1)) * (nobs_orig / df_res)
    vcov_mat = scale_cr1 * (XtWX_inv %*% meat %*% XtWX_inv)
    attr(vcov_mat, "type") = "cluster"
    attr(vcov_mat, "n_clusters") = n_clusters

  } else {
    vcov_mat = XtWX_inv
    attr(vcov_mat, "type") = "iid"
  }

  dimnames(vcov_mat) = list(colnames(X_absorbed), colnames(X_absorbed))
  list(vcov_mat = vcov_mat)
}


#' Compute cluster-robust meat matrix for GLM
#' @keywords internal
compute_glm_meat_cluster = function(
  conn,
  from_statement,
  compressed_dat,
  X,
  mu,
  fam_info,
  fe,
  xvar_names,
  has_interactions,
  cluster_var,
  yvar
) {
  # Build group_cols matching the compress query
  group_cols = if (length(fe)) c(xvar_names, fe) else xvar_names
  group_cols_sql = paste(group_cols, collapse = ", ")

  # Query cluster-by-cell sufficient statistics
  cluster_cell_sql = paste0(
    "SELECT ", cluster_var, ", ", group_cols_sql, ",\n",
    "  COUNT(*) AS n_gc,\n",
    "  SUM(", yvar, ") AS sum_y_gc\n",
    from_statement, "\n",
    "GROUP BY ", cluster_var, ", ", group_cols_sql
  )

  cluster_cell_df = DBI::dbGetQuery(conn, cluster_cell_sql)

  # Create cell key for matching
  compressed_dat$cell_key = interaction(compressed_dat[, group_cols, drop = FALSE])
  cluster_cell_df$cell_key = interaction(cluster_cell_df[, group_cols, drop = FALSE])

  # Add mu to compressed_dat for lookup
  compressed_dat$mu_fitted = mu
  mu_lookup = compressed_dat[, c("cell_key", "mu_fitted")]

  # Merge
  cluster_cell_df = merge(
    cluster_cell_df[, c("cell_key", cluster_var, "n_gc", "sum_y_gc")],
    mu_lookup,
    by = "cell_key",
    all.x = TRUE
  )

  # Drop cells not in compressed_dat (e.g., removed by separation detection)
  cluster_cell_df = cluster_cell_df[!is.na(cluster_cell_df$mu_fitted), , drop = FALSE]

  cluster_cell_df$score_resid = compute_glm_score_residual(
    sum_y = cluster_cell_df$sum_y_gc,
    n_cell = cluster_cell_df$n_gc,
    mu = cluster_cell_df$mu_fitted,
    fam_info = fam_info
  )

  # Map cell_key to X rows
  cell_to_row = setNames(seq_len(nrow(compressed_dat)), as.character(compressed_dat$cell_key))

  # Build meat
  clusters = unique(cluster_cell_df[[cluster_var]])
  n_clusters = length(clusters)
  p = ncol(X)
  meat_mat = matrix(0, p, p, dimnames = list(colnames(X), colnames(X)))

  for (g in clusters) {
    cells_in_g = cluster_cell_df[cluster_cell_df[[cluster_var]] == g, ]
    cell_matches = cell_to_row[as.character(cells_in_g$cell_key)]
    s_g = as.numeric(crossprod(X[cell_matches, , drop = FALSE], cells_in_g$score_resid))
    meat_mat = meat_mat + tcrossprod(s_g)
  }

  attr(meat_mat, "n_clusters") = n_clusters
  meat_mat
}


#' Build a GLM design matrix
#' @keywords internal
build_glm_design = function(data, design_vars, fe = NULL) {
  rhs = c(design_vars, fe)
  stats::model.matrix(stats::reformulate(rhs), data = data)
}


#' Build family-specific compression statistics SQL
#' @keywords internal
glm_stats_sql = function(conn, yvar, fam_info) {
  bd = detect_backend(conn)
  log_fn = if (bd$name == "sqlserver") "LOG" else "LN"

  switch(fam_info$family,
    "poisson" = paste0(
      "    SUM(", yvar, " * ", yvar, ") AS sum_y_sq,\n",
      "    SUM(CASE WHEN ", yvar, " > 0 THEN ", yvar, " * ", log_fn, "(", yvar, ") ELSE 0 END) AS sum_y_log_y"
    ),
    "Gamma" = paste0(
      "    SUM(", yvar, " * ", yvar, ") AS sum_y_sq,\n",
      "    SUM(", log_fn, "(", yvar, ")) AS sum_log_y"
    ),
    "gaussian" = paste0(
      "    SUM(", yvar, " * ", yvar, ") AS sum_y_sq"
    )
  )
}


#' Initialize FE state
#' @keywords internal
initialize_fe_state = function(compressed_dat, fe) {
  alpha = list()
  if (length(fe)) {
    for (f in fe) {
      alpha[[f]] = setNames(rep(0, nlevels(compressed_dat[[f]])), levels(compressed_dat[[f]]))
    }
  }
  list(alpha = alpha, offset = rep(0, nrow(compressed_dat)))
}


#' Compute additive FE offsets from per-level effects
#' @keywords internal
compute_fe_offset = function(alpha, compressed_dat, fe) {
  if (!length(fe)) {
    return(rep(0, nrow(compressed_dat)))
  }

  offset = rep(0, nrow(compressed_dat))
  for (f in fe) {
    offset = offset + alpha[[f]][as.character(compressed_dat[[f]])]
  }
  as.numeric(offset)
}


#' Absorb fixed effects from a matrix using weighted alternating projections
#' @keywords internal
absorb_matrix_by_fe = function(
  M,
  compressed_dat,
  fe,
  weights,
  tolerance = 1e-10,
  max_iterations = 200L
) {
  M = as.matrix(M)
  if (!length(fe) || ncol(M) == 0) {
    return(list(residual = M, effects = list(), converged = TRUE, n_iter = 0L))
  }

  weights = as.numeric(weights)
  residual = M
  effects = setNames(vector("list", length(fe)), fe)
  fe_index = setNames(lapply(fe, function(f) as.integer(compressed_dat[[f]])), fe)

  for (f in fe) {
    effects[[f]] = matrix(
      0,
      nrow = nlevels(compressed_dat[[f]]),
      ncol = ncol(M),
      dimnames = list(levels(compressed_dat[[f]]), colnames(M))
    )
  }

  converged = FALSE
  iter = 0L

  for (iter in seq_len(max_iterations)) {
    max_change = 0

    for (f in fe) {
      idx = fe_index[[f]]
      old_fit = effects[[f]][idx, , drop = FALSE]
      residual = residual + old_fit

      num = rowsum(residual * weights, group = idx, reorder = TRUE)
      den = as.numeric(rowsum(weights, group = idx, reorder = TRUE))
      new_effects = sweep(num, 1, den, "/")
      new_effects[1, ] = 0

      residual = residual - new_effects[idx, , drop = FALSE]
      max_change = max(max_change, max(abs(new_effects - effects[[f]])))
      effects[[f]] = new_effects
    }

    if (max_change < tolerance) {
      converged = TRUE
      break
    }
  }

  list(
    residual = residual,
    effects = effects,
    converged = converged,
    n_iter = iter
  )
}


#' Normalize GLM FE coefficients to treatment coding
#' @keywords internal
normalize_glm_parameters = function(betahat, alpha, compressed_dat, fe) {
  betahat = as.matrix(betahat)
  rownames(betahat) = standardize_coef_names(rownames(betahat))
  alpha_norm = alpha

  if (length(fe)) {
    if (!("(Intercept)" %in% rownames(betahat))) {
      stop("GLM FE normalization requires an intercept in the slope design.", call. = FALSE)
    }

    intercept_idx = match("(Intercept)", rownames(betahat))
    for (f in fe) {
      ref_level = levels(compressed_dat[[f]])[1]
      shift = alpha_norm[[f]][ref_level]
      alpha_norm[[f]] = alpha_norm[[f]] - shift
      betahat[intercept_idx, 1] = betahat[intercept_idx, 1] + shift
    }
  }

  fe_vector = flatten_glm_fe_coefficients(alpha_norm, compressed_dat, fe)
  coef_full = rbind(betahat, matrix(fe_vector, ncol = 1, dimnames = list(names(fe_vector), NULL)))

  list(
    betahat = betahat,
    alpha = alpha_norm,
    fe_vector = fe_vector,
    coef_full = coef_full
  )
}


#' Flatten normalized FE coefficients into model.matrix-style names
#' @keywords internal
flatten_glm_fe_coefficients = function(alpha, compressed_dat, fe) {
  if (!length(fe)) {
    return(setNames(numeric(0), character(0)))
  }

  coefs = unlist(lapply(fe, function(f) {
    levs = levels(compressed_dat[[f]])
    vals = as.numeric(alpha[[f]][levs])
    setNames(vals[-1], standardize_coef_names(paste0(f, levs[-1])))
  }), use.names = TRUE)

  if (is.null(coefs)) {
    return(setNames(numeric(0), character(0)))
  }

  coefs
}


#' Count identified parameters in the absorbed GLM
#' @keywords internal
compute_glm_parameter_count = function(X, compressed_dat, fe) {
  p = ncol(X)
  if (length(fe)) {
    p = p + sum(vapply(fe, function(f) nlevels(compressed_dat[[f]]) - 1L, integer(1)))
  }
  p
}


#' Compute family-specific score residuals on compressed data
#' @keywords internal
compute_glm_score_residual = function(sum_y, n_cell, mu, fam_info) {
  switch(fam_info$family,
    "poisson" = sum_y - n_cell * mu,
    "Gamma" = sum_y / mu - n_cell,
    "gaussian" = sum_y * mu - n_cell * mu^2
  )
}


#' Compute exact cell-level squared scores for HC1 on compressed data
#' @keywords internal
compute_glm_score_residual_sq = function(compressed_dat, mu, fam_info) {
  sum_y = compressed_dat$sum_y
  n_cell = compressed_dat$n_cell
  sum_y_sq = compressed_dat$sum_y_sq

  score_sq = switch(fam_info$family,
    "poisson" = sum_y_sq - 2 * mu * sum_y + n_cell * mu^2,
    "Gamma" = (sum_y_sq / mu^2) - 2 * sum_y / mu + n_cell,
    "gaussian" = mu^2 * (sum_y_sq - 2 * mu * sum_y + n_cell * mu^2)
  )
  score_sq = pmax(score_sq, 0)

  score_sq
}


#' Build prediction metadata for dbglm
#' @keywords internal
prepare_dbglm_prediction_spec = function(fml, fe, data, compressed_dat) {
  rhs_formula = formula(fml, lhs = 0, rhs = 1)
  rhs_terms = terms(rhs_formula)
  predict_formula = reformulate(
    termlabels = c(attr(rhs_terms, "term.labels"), fe),
    intercept = attr(rhs_terms, "intercept")
  )

  xlevels = derive_dbglm_prediction_xlevels(
    formula = predict_formula,
    data = data,
    compressed_dat = compressed_dat
  )
  contrasts = derive_dbglm_prediction_contrasts(
    formula = predict_formula,
    data = data
  )

  list(
    formula = predict_formula,
    slope_formula = rhs_formula,
    xlevels = xlevels,
    contrasts = contrasts
  )
}


derive_dbglm_prediction_xlevels = function(formula, data = NULL, compressed_dat = NULL) {
  vars = unique(all.vars(formula))
  if (!length(vars)) {
    return(list())
  }

  has_data = inherits(data, "data.frame")
  has_compact = inherits(compressed_dat, "data.frame")
  xlevels = list()

  for (v in vars) {
    source_col = if (has_data && v %in% names(data)) data[[v]] else NULL
    compact_col = if (has_compact && v %in% names(compressed_dat)) compressed_dat[[v]] else NULL

    levels_v = NULL
    if (!is.null(source_col) && is.factor(source_col)) {
      levels_v = levels(source_col)
    } else if (!is.null(source_col) && is.character(source_col)) {
      levels_v = compact_character_levels(compact_col, fallback = source_col)
    } else if (is.null(source_col) && !is.null(compact_col) && is.factor(compact_col)) {
      levels_v = levels(compact_col)
    } else if (is.null(source_col) && !is.null(compact_col) && is.character(compact_col)) {
      levels_v = compact_character_levels(compact_col)
    }

    if (!is.null(levels_v) && length(levels_v)) {
      xlevels[[v]] = as.character(levels_v)
    }
  }

  xlevels
}


derive_dbglm_prediction_contrasts = function(formula, data = NULL) {
  if (!inherits(data, "data.frame")) {
    return(NULL)
  }

  vars = unique(all.vars(formula))
  contrasts = list()

  for (v in vars) {
    if (!v %in% names(data)) next
    contr = attr(data[[v]], "contrasts", exact = TRUE)
    if (!is.null(contr)) {
      contrasts[[v]] = contr
    }
  }

  if (!length(contrasts)) {
    return(NULL)
  }
  contrasts
}


compact_character_levels = function(x, fallback = NULL) {
  vals = x
  if (is.null(vals)) {
    vals = fallback
  }
  if (is.null(vals)) {
    return(character(0))
  }
  sort(unique(as.character(vals[!is.na(vals)])))
}
