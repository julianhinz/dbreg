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
  tolerance = 1e-8,
  max_iterations = 250L,
  separation = TRUE,
  drop_missings = TRUE,
  sql_only = FALSE,
  data_only = FALSE,
  verbose = getOption("dbreg.verbose", FALSE)
) {

  verbose = isTRUE(verbose)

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

  # Build design matrix
  design_vars = if (has_interactions) xvar_names else xvars
  X = stats::model.matrix(
    stats::reformulate(c(design_vars, fe)),
    compressed_dat
  )

  # Detect and handle collinearity
  # Use a preliminary XtX (unweighted) for collinearity detection
  XtX_prelim = crossprod(X)
  Xty_prelim = crossprod(X, compressed_dat$sum_y)
  collin = detect_collinearity(XtX_prelim, Xty_prelim, verbose = verbose)
  collin_vars = collin$drop_names
  if (collin$collinear) {
    keep_idx = match(collin$keep_names, colnames(X))
    X = X[, keep_idx, drop = FALSE]
  }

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

  # Compute vcov
  vcov_result = compute_glm_vcov(
    vcov_type = vcov_type,
    X = X,
    compressed_dat = compressed_dat,
    fam_info = fam_info,
    mu = irls_result$mu,
    betahat = irls_result$betahat,
    nobs_orig = nobs_orig,
    df_res = irls_result$df_residual,
    deviance = irls_result$deviance,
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
  coefs = as.numeric(irls_result$betahat)
  names(coefs) = standardize_coef_names(colnames(X))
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
    df_residual = irls_result$df_residual,
    deviance = irls_result$deviance,
    null_deviance = null_deviance,
    pseudo_r2 = pseudo_r2,
    n_iter = irls_result$n_iter,
    converged = irls_result$converged,
    query_string = query_string,
    compression_ratio = nobs_comp / max(nobs_orig, 1),
    data = compressed_dat,
    mu = irls_result$mu,
    collin.var = standardize_coef_names(collin_vars),
    coef_names = coef_names
  )

  class(result) = c("dbglm", class(result))
  result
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
compress_for_glm = function(
  from_statement,
  conn,
  yvar,
  xvars,
  term_labels,
  has_interactions,
  fe,
  fml,
  sql_only,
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
    "    SUM(", yvar, ") AS sum_y\n",
    from_statement, "\n",
    "GROUP BY ", group_cols_sql
  )

  if (sql_only) {
    return(query_string)
  }

  if (verbose) message("[dbglm] Executing compression SQL\n")

  dat = DBI::dbGetQuery(conn, query_string)

  list(
    data = dat,
    query_string = query_string,
    xvar_names = xvar_names,
    group_cols = group_cols
  )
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
  p = ncol(X)

  # Initialize: log of cell means, clamped
  mu_init = pmax(mean_y, 1e-2)
  eta = log(mu_init)

  # Initialize beta from a single WLS step
  mu = exp(eta)
  W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))
  z = eta + (mean_y - mu) / mu  # working response

  XtWX = crossprod(X * sqrt(W_diag))
  XtWz = crossprod(X * W_diag, z)
  beta_init = tryCatch(
    as.numeric(solve(XtWX, XtWz)),
    error = function(e) rep(0, p)
  )
  beta = beta_init

  dev_old = Inf
  converged = FALSE

  for (iter in seq_len(max_iterations)) {
    # 1. Linear predictor
    eta = as.numeric(X %*% beta)

    # 2. Update FE via closed-form FOC
    if (length(fe)) {
      eta = update_fe_foc(compressed_dat, fe, fam_info, X, beta)
    }

    # 3. Mean function
    mu = exp(eta)
    mu = pmax(mu, 1e-10)

    # 4. Working response and weights
    z = eta + (mean_y - mu) / mu
    W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))
    W_diag = pmax(W_diag, 1e-10)

    # 5. WLS step
    Xw = X * sqrt(W_diag)
    XtWX = crossprod(Xw)
    XtWz = crossprod(X * W_diag, z)

    beta_new = tryCatch({
      solve_result = solve_with_fallback(XtWX, XtWz)
      as.numeric(solve_result$betahat)
    }, error = function(e) beta)

    # 6. Deviance
    dev = compute_glm_deviance(sum_y, n_cell, mu, fam_info)

    # 7. Convergence check
    if (is.finite(dev_old) && is.finite(dev)) {
      rel_change = abs(dev_old - dev) / (abs(dev) + 0.1)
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
  eta = as.numeric(X %*% beta)
  if (length(fe)) {
    eta = update_fe_foc(compressed_dat, fe, fam_info, X, beta)
  }
  mu = exp(eta)
  mu = pmax(mu, 1e-10)
  dev = compute_glm_deviance(sum_y, n_cell, mu, fam_info)

  # Final WLS quantities for vcov
  W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))
  XtWX = crossprod(X * sqrt(W_diag))
  XtWX_inv = tryCatch(solve(XtWX), error = function(e) {
    MASS::ginv(as.matrix(XtWX))
  })
  dimnames(XtWX_inv) = list(colnames(X), colnames(X))

  betahat = matrix(beta, ncol = 1)
  rownames(betahat) = colnames(X)

  df_residual = max(nobs_orig - p, 1)

  list(
    betahat = betahat,
    mu = mu,
    eta = eta,
    deviance = dev,
    n_iter = iter,
    converged = converged,
    XtWX_inv = XtWX_inv,
    W_diag = W_diag,
    df_residual = df_residual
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
update_fe_foc = function(compressed_dat, fe, fam_info, X, beta) {
  n_cell = compressed_dat$n_cell
  sum_y = compressed_dat$sum_y

  # Remove FE contribution from eta to get the "X*beta only" part
  # We'll compute eta_xb = X %*% beta, then add FE deltas
  eta_xb = as.numeric(X %*% beta)

  # Start with eta = eta_xb, then add each FE delta
  eta_new = eta_xb

  fe_deltas = list()

  for (f in fe) {
    fe_levels = compressed_dat[[f]]
    mu_current = exp(eta_new)

    # Closed-form FOC for each FE group
    delta = switch(fam_info$family,
      "poisson" = {
        num = tapply(sum_y, fe_levels, sum)
        den = tapply(n_cell * mu_current, fe_levels, sum)
        log(num / den)
      },
      "Gamma" = {
        num = tapply(sum_y / mu_current, fe_levels, sum)
        den = tapply(n_cell, fe_levels, sum)
        log(num / den)
      },
      "gaussian" = {
        num = tapply(sum_y * mu_current, fe_levels, sum)
        den = tapply(n_cell * mu_current^2, fe_levels, sum)
        log(num / den)
      }
    )

    # Add FE contribution
    delta_by_level = delta
    delta = delta_by_level[as.character(fe_levels)]
    eta_new = eta_new + delta
    fe_deltas[[f]] = delta_by_level
  }

  as.numeric(eta_new)
}


#' Compute GLM deviance
#' @keywords internal
compute_glm_deviance = function(sum_y, n_cell, mu, fam_info) {
  switch(fam_info$family,
    "poisson" = {
      # 2 * sum(y*log(y/mu) - (y - mu)) summed over original obs
      # For compressed data: y_i all share same mu within cell
      # Each obs contributes: y_i * log(y_i/mu) - (y_i - mu)
      # But we only have sum_y per cell. Use: sum_y * log(sum_y/(n*mu)) approx
      # Exact: 2 * sum(sum_y * log(sum_y / (n_cell * mu)) - (sum_y - n_cell * mu))
      mean_y = sum_y / n_cell
      dev_terms = ifelse(
        sum_y > 0,
        2 * (sum_y * log(mean_y / mu) - (sum_y - n_cell * mu)),
        2 * n_cell * mu
      )
      sum(dev_terms)
    },
    "Gamma" = {
      # 2 * sum(-log(y/mu) + (y - mu)/mu) per observation
      mean_y = sum_y / n_cell
      dev_terms = 2 * n_cell * (-log(mean_y / mu) + (mean_y - mu) / mu)
      sum(dev_terms)
    },
    "gaussian" = {
      # sum((y - mu)^2) per observation
      # For compressed: sum_y_sq - 2*mu*sum_y + n*mu^2
      # But we don't have sum_y_sq. Use mean approximation:
      mean_y = sum_y / n_cell
      dev_terms = n_cell * (mean_y - mu)^2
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

  compute_glm_deviance(sum_y, n_cell, mu_null_vec, fam_info)
}


#' Compute GLM variance-covariance matrix
#' @keywords internal
compute_glm_vcov = function(
  vcov_type,
  X,
  compressed_dat,
  fam_info,
  mu,
  betahat,
  nobs_orig,
  df_res,
  deviance,
  conn,
  from_statement,
  fe,
  xvar_names,
  has_interactions,
  cluster_var,
  yvar
) {
  n_cell = compressed_dat$n_cell
  sum_y = compressed_dat$sum_y
  p = ncol(X)

  # IRLS weights
  W_diag = as.numeric(irls_weight(n_cell, mu, fam_info))

  # (X'WX)^{-1}
  XtWX = crossprod(X * sqrt(W_diag))
  XtWX_inv = tryCatch(solve(XtWX), error = function(e) {
    MASS::ginv(as.matrix(XtWX))
  })
  dimnames(XtWX_inv) = list(colnames(X), colnames(X))

  if (vcov_type == "iid") {
    # phi * (X'WX)^{-1}
    phi = switch(fam_info$family,
      "poisson" = 1,
      "Gamma" = deviance / df_res,
      "gaussian" = deviance / df_res
    )
    vcov_mat = phi * XtWX_inv
    attr(vcov_mat, "type") = "iid"

  } else if (vcov_type == "hc1") {
    # Sandwich: (X'WX)^{-1} M (X'WX)^{-1}
    # Score for Poisson: s_c = x_c * (sum_y_c - n_c * mu_c)
    score_resid = sum_y - n_cell * mu  # per cell
    meat = crossprod(X * score_resid)
    scale_hc1 = nobs_orig / df_res
    vcov_mat = scale_hc1 * (XtWX_inv %*% meat %*% XtWX_inv)
    attr(vcov_mat, "type") = "hc1"

  } else if (vcov_type == "cluster") {
    meat = compute_glm_meat_cluster(
      conn = conn,
      from_statement = from_statement,
      compressed_dat = compressed_dat,
      X = X,
      mu = mu,
      n_cell = n_cell,
      sum_y = sum_y,
      fe = fe,
      xvar_names = xvar_names,
      has_interactions = has_interactions,
      cluster_var = cluster_var,
      yvar = yvar
    )
    n_clusters = attr(meat, "n_clusters")
    scale_cr1 = (n_clusters / (n_clusters - 1)) * (nobs_orig / (nobs_orig - p))
    vcov_mat = scale_cr1 * (XtWX_inv %*% meat %*% XtWX_inv)
    attr(vcov_mat, "type") = "cluster"
    attr(vcov_mat, "n_clusters") = n_clusters

  } else {
    # Default to IID
    vcov_mat = XtWX_inv
    attr(vcov_mat, "type") = "iid"
  }

  dimnames(vcov_mat) = dimnames(XtWX_inv)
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
  n_cell,
  sum_y,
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

  # Score per cluster-cell: sum_y_gc - n_gc * mu
  cluster_cell_df$score_resid = cluster_cell_df$sum_y_gc - cluster_cell_df$n_gc * cluster_cell_df$mu_fitted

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
