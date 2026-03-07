##
## Stats methods for dbreg objects
##

#' Extract coefficients from dbreg objects
#'
#' @param object A `dbreg` object.
#' @param fe Should the fixed effects be included? Default is `FALSE`.
#' @param ... Additional arguments. Currently unused, except to capture
#' superseded arguments.
#' @examples
#' mod = dbreg(Temp ~ Wind | Month, data = airquality)
#' 
#' # coefficients
#' coef(mod)
#' coef(mod, fe = TRUE)  # include fixed effects
#' 
#' # confidence intervals
#' confint(mod)
#' 
#' # variance-covariance matrix
#' vcov(mod)
#' 
#' # predictions
#' head(predict(mod, newdata = airquality))
#' head(predict(mod, newdata = airquality, interval = "confidence"))
#' @export
coef.dbreg = function(object, fe = FALSE, ...) {
  
  # superseded args handled through ...
  dots = list(...)
  if (length(dots)) {
    if (!is.null(dots[["fes"]]) && !identical(fe, dots[["fes"]])) {
      fe = dots[["fes"]]
      warning('The `fes` argument has been superseded by `fe` (without the "s") and will be deprecated in a future `dbreg` release.\n')

    }
  }
  
  ct = object[["coeftable"]]
  
  if (!isTRUE(fe) && !is.null(object$fe)) {
    coef_names = object[["coef_names"]]
    if (!is.null(coef_names)) {
      ct = ct[coef_names, , drop = FALSE]
    } else {
      xvars = object[["xvars"]]
      ct = ct[xvars, , drop = FALSE]
    }
  }
  
  out = ct[, "estimate"]
  names(out) = rownames(ct)
  out
}

#' Predict method for dbreg objects
#'
#' @param object A `dbreg` object.
#' @param newdata Data frame for predictions. Required for objects that were
#'   estimated using the `"mundlak"` and `"moments"` strategies, since `dbreg`
#'   does not retain any data for these estimations.
#' @param interval Type of interval to compute: `"none"` (default), 
#'   `"confidence"`, or `"prediction"`. Note that `"confidence"` intervals
#'   reflect uncertainty in the estimated mean, while `"prediction"` intervals
#'   additionally account for residual variance. See
#'   \code{\link[stats]{predict.lm}} for details.
#' @param level Confidence level for intervals. Default is 0.95.
#' @param ... Additional arguments (currently unused).
#' 
#' @section Predicting on "demean" strategy objects:
#' 
#' Predicting on `dbreg` objects should generally work as expected. However,
#' predictions from `"demean"` strategy models carry two important caveats:
#' 
#' 1. Predictions require group means to transform back to the original scale.
#' If `newdata` contains the outcome variable, group means are computed from
#' `newdata` and used to return level predictions. If the outcome is absent,
#' within-group predictions (deviations from group means) are returned instead,
#' with a message.
#' 
#' 2. Confidence/prediction intervals are not supported. A demeaned model cannot
#' account for uncertainty in the fixed-effects (since these were absorbed at
#' estimation time), which in turn would yield intervals that are too narrow.
#' Requesting intervals for `"demean"` strategy models will return point
#' predictions with a message. Users should re-estimate with a different
#' strategy if intervals are needed.
#'
#' @seealso [dbreg()] for examples.
#' @inherit coef.dbreg examples
#' @importFrom stats model.matrix reformulate ave update as.formula coef vcov qt
#' @importFrom Matrix sparse.model.matrix
#' @export
predict.dbreg = function(
  object,
  newdata = NULL,
  interval = c("none", "confidence", "prediction"),
  level = 0.95,
  ...
) {
  interval = match.arg(interval)
  strategy = object[["strategy"]] 

  # Demean strategy doesn't support intervals (FE uncertainty not available)
  if (strategy == "demean" && interval != "none") {
    message(
      "Confidence/prediction intervals not supported for demean strategy ",
      "(fixed effect uncertainty unavailable). Returning point predictions."
    )
    interval = "none"
  }

  if (is.null(newdata)) {
    if (strategy == "compress" && !is.null(object$data)) {
      newdata = object$data
    } else {
      stop("newdata is required for predictions, as dbreg does not retain the original data.")
    }
  }

  # Extract common components from object
  betas = coef(object, fe = TRUE)
  fml = object$fml
  fe = object$fe
  xvars = object$xvars
  yvar = object$yvar

  # Ensure FE columns are factors
  for (f in fe) {
    newdata[[f]] = factor(newdata[[f]])
  }

  if (strategy == "demean") {
    # demean: compute group means from newdata to demean predictors
    has_y = yvar %in% names(newdata)
    mean_fn = function(y) mean(y, na.rm = TRUE)
    
    if (length(fe) == 1) {
      fe1 = fe[1]
      # Demean X using group means from newdata
      mm = sapply(xvars, function(v) {
        x_mean = ave(newdata[[v]], newdata[[fe1]], FUN = mean_fn)
        newdata[[v]] - x_mean
      })
      
      if (has_y) {
        y_group_mean = ave(newdata[[yvar]], newdata[[fe1]], FUN = mean_fn)
      } else {
        y_group_mean = 0
        message(sprintf(
          "Outcome '%s' not found in newdata. Returning within-group predictions (demean strategy only).",
          yvar
        ))
      }
      
    } else {
      # 2-FE: double demeaning
      fe1 = fe[1]
      fe2 = fe[2]
      
      # Demean X using double-demeaning from newdata
      mm = sapply(xvars, function(v) {
        x_u = ave(newdata[[v]], newdata[[fe1]], FUN = mean_fn)
        x_t = ave(newdata[[v]], newdata[[fe2]], FUN = mean_fn)
        x_o = mean_fn(newdata[[v]])
        newdata[[v]] - x_u - x_t + x_o
      })
      
      if (has_y) {
        y_u = ave(newdata[[yvar]], newdata[[fe1]], FUN = mean_fn)
        y_t = ave(newdata[[yvar]], newdata[[fe2]], FUN = mean_fn)
        y_o = mean_fn(newdata[[yvar]])
        y_group_mean = y_u + y_t - y_o
      } else {
        y_group_mean = 0
        message(sprintf(
          "Outcome '%s' not found in newdata. Returning within-group predictions (demean strategy only).",
          yvar
        ))
      }
    }
    
  } else if (strategy == "mundlak") {
    # Create group means for Mundlak prediction
    gmeans = c()
    for (x in xvars) {
      for (f in fe) {
        demean_x = paste0(x, "_bar_", f)
        gmeans = c(gmeans, demean_x)
        newdata[[demean_x]] = ave(
          newdata[[x]],
          newdata[[f]],
          FUN = function(y) mean(y, na.rm = TRUE)
        )
      }
    }

    # recast as Mundlak formula
    fml_xvars = formula(fml, lhs = 0, rhs = 1)
    fml = update(fml_xvars, as.formula(paste("~ . +", paste(gmeans, collapse = " + "))))

    mm = sparse.model.matrix(fml, data = newdata)
  } else {
    # compress/moments: use sparse model matrix with FE dummies
    mm = sparse.model.matrix(reformulate(c(xvars, fe)), data = newdata)
  }

  # Generate predictions
  fit = as.vector(mm %*% betas)
  if (strategy == "demean") {
    fit = fit + y_group_mean
  }
 
  if (interval != "none") {
    vcovm = vcov(object)
    dof = object$df_residual
    if (interval == "confidence") {
      ses = sqrt(Matrix::rowSums((mm %*% vcovm) * mm))
    } else if (interval == "prediction") {
      # Use stored RSS from training to estimate sigma^2
      rss = attr(object$vcov, "rss")
      if (is.null(rss)) {
        stop("Prediction intervals require RSS, which is not stored in this model.")
      }
      sig2 = rss / dof
      ses = sqrt(Matrix::rowSums((mm %*% vcovm) * mm) + sig2)
    }
    a = (1 - level) / 2
    t_crit = qt(1 - a, dof)
    lwr = fit - t_crit * ses
    upr = fit + t_crit * ses
    fit = data.frame(fit = fit, lwr = lwr, upr = upr)
  }

  return(fit)
}

#' Variance-covariance matrix for dbreg objects
#'
#' @param object A `dbreg` object.
#' @param ... Additional arguments (currently unused).
#' @inherit coef.dbreg examples
#' @export
vcov.dbreg = function(object, ...) {
  object[["vcov"]]
}

#' Confidence intervals for dbreg objects
#'
#' @param object A `dbreg` object.
#' @param parm a specification of which parameters are to be given confidence
#'   intervals, either a vector of numbers or a vector of names. If missing,
#'   all parameters are considered.
#' @param level the confidence level required. Default is 0.95.
#' @param fe Should the fixed effects be included? Default is `FALSE`.
#' @param ... Additional arguments. Currently unused, except to capture
#' superseded arguments.
#' @inherit coef.dbreg examples
#' @importFrom stats qt
#' @export
confint.dbreg = function(object, parm, level = 0.95, fe = FALSE, ...) {

  # superseded args handled through ...
  dots = list(...)
  if (length(dots)) {
    if (!is.null(dots[["fes"]]) && !identical(fe, dots[["fes"]])) {
      fe = dots[["fes"]]
      warning('The `fes` argument has been superseded by `fe` (without the "s") and will be deprecated in a future `dbreg` release.\n')

    }
  }

  ct = object[["coeftable"]]
  
  if (!isTRUE(fe) && !is.null(object$fe)) {
    coef_names = object[["coef_names"]]
    if (!is.null(coef_names)) {
      ct = ct[coef_names, , drop = FALSE]
    } else {
      xvars = object[["xvars"]]
      ct = ct[xvars, , drop = FALSE]
    }
  }
  
  cf = ct[, "estimate"]
  ses = ct[, "std.error"]
  df = object$df_residual
  
  a = (1 - level) / 2
  t_crit = qt(1 - a, df)
  ci = cbind(cf - t_crit * ses, cf + t_crit * ses)
  rownames(ci) = rownames(ct)
  colnames(ci) = sprintf("%.1f %%", 100 * c(a, 1 - a))
  
  if (!missing(parm)) {
    ci = ci[parm, , drop = FALSE]
  }

  ci
}


##
## Stats methods for dbglm objects
##

#' Extract coefficients from dbglm objects
#'
#' @param object A `dbglm` object.
#' @param fe Should the fixed effects be included? Default is `FALSE`.
#' @param ... Additional arguments (currently unused).
#' @export
coef.dbglm = function(object, fe = FALSE, ...) {
  if (isTRUE(fe) && identical(object$engine, "hybrid") && !isTRUE(object$fe_materialized) && length(object$fe)) {
    stop(
      "Hybrid dbglm objects do not materialize FE coefficients by default. Refit with engine = 'r' or 'duckdb' to recover FE coefficients.",
      call. = FALSE
    )
  }
  ct = object[["coeftable"]]
  if (!isTRUE(fe) && !is.null(object$fe)) {
    coef_names = object[["coef_names"]]
    if (!is.null(coef_names)) {
      ct = ct[coef_names, , drop = FALSE]
    } else {
      xvars = object[["xvars"]]
      ct = ct[xvars, , drop = FALSE]
    }
  }
  out = ct[, "estimate"]
  names(out) = rownames(ct)
  out
}

#' Variance-covariance matrix for dbglm objects
#'
#' @param object A `dbglm` object.
#' @param ... Additional arguments (currently unused).
#' @export
vcov.dbglm = function(object, ...) {
  object[["vcov"]]
}

#' Confidence intervals for dbglm objects
#'
#' Uses z-quantiles (normal distribution) instead of t-quantiles.
#'
#' @param object A `dbglm` object.
#' @param parm Parameter specification (names or indices).
#' @param level Confidence level. Default is 0.95.
#' @param fe Should fixed effects be included? Default is `FALSE`.
#' @param ... Additional arguments (currently unused).
#' @importFrom stats qnorm
#' @export
confint.dbglm = function(object, parm, level = 0.95, fe = FALSE, ...) {
  if (isTRUE(fe) && identical(object$engine, "hybrid") && !isTRUE(object$fe_materialized) && length(object$fe)) {
    stop(
      "Hybrid dbglm objects do not materialize FE coefficients by default. Refit with engine = 'r' or 'duckdb' to recover FE confidence intervals.",
      call. = FALSE
    )
  }
  ct = object[["coeftable"]]
  if (!isTRUE(fe) && !is.null(object$fe)) {
    coef_names = object[["coef_names"]]
    if (!is.null(coef_names)) {
      ct = ct[coef_names, , drop = FALSE]
    } else {
      xvars = object[["xvars"]]
      ct = ct[xvars, , drop = FALSE]
    }
  }

  cf = ct[, "estimate"]
  ses = ct[, "std.error"]

  a = (1 - level) / 2
  z_crit = qnorm(1 - a)
  ci = cbind(cf - z_crit * ses, cf + z_crit * ses)
  rownames(ci) = rownames(ct)
  colnames(ci) = sprintf("%.1f %%", 100 * c(a, 1 - a))

  if (!missing(parm)) {
    ci = ci[parm, , drop = FALSE]
  }

  ci
}

#' Predict method for dbglm objects
#'
#' @param object A `dbglm` object.
#' @param newdata Data frame for predictions.
#' @param type Type of prediction: `"response"` (default) returns predictions on
#'   the response scale (exp(eta)), `"link"` returns the linear predictor.
#' @param conn,table,data,path Optional backend data source for SQL-backed
#'   prediction. These mirror the data source arguments in \code{\link{dbglm}}.
#' @param sql_only Logical. If `TRUE`, return the prediction SQL instead of
#'   executing it.
#' @param output_table Optional table name for materializing backend predictions.
#'   Requires an explicit persistent \code{conn}.
#' @param overwrite Logical. Overwrite \code{output_table} if it already
#'   exists? Default is \code{FALSE}.
#' @param ... Additional arguments (currently unused).
#' @importFrom stats reformulate
#' @export
predict.dbglm = function(
  object,
  newdata = NULL,
  type = c("response", "link"),
  conn = NULL,
  table = NULL,
  data = NULL,
  path = NULL,
  sql_only = FALSE,
  output_table = NULL,
  overwrite = FALSE,
  ...
) {
  type = match.arg(type)

  has_backend_source = !is.null(conn) || !is.null(table) || !is.null(data) || !is.null(path)

  if (is.null(newdata) && !has_backend_source) {
    # Use stored fitted values from IRLS (exact, includes FOC corrections)
    if (!is.null(object$mu)) {
      if (type == "response") {
        return(object$mu)
      } else {
        return(log(object$mu))
      }
    } else if (identical(object$engine, "hybrid")) {
      stop("Hybrid dbglm objects do not retain fitted values. Supply `newdata` for slope-only models or refit with another engine.", call. = FALSE)
    } else {
      stop("newdata is required for predictions.")
    }
  }

  if (has_backend_source) {
    if (!is.null(newdata)) {
      stop("Use either `newdata` or backend source arguments, not both.", call. = FALSE)
    }
    if (identical(object$engine, "hybrid") && length(object$fe) && !isTRUE(object$fe_materialized)) {
      stop(
        "Hybrid dbglm objects with non-materialized FE do not support backend prediction. Refit with engine = 'r' or 'duckdb' to enable FE-aware prediction.",
        call. = FALSE
      )
    }
    return(predict_dbglm_backend(
      object = object,
      type = type,
      conn = conn,
      table = table,
      data = data,
      path = path,
      sql_only = sql_only,
      output_table = output_table,
      overwrite = overwrite
    ))
  }

  if (!is.null(output_table)) {
    stop("`output_table` is only available for backend predictions.", call. = FALSE)
  }

  if (identical(object$engine, "hybrid") && length(object$fe) && !isTRUE(object$fe_materialized)) {
    stop(
      "Hybrid dbglm objects with non-materialized FE do not support `predict(newdata = ...)`. Refit with engine = 'r' or 'duckdb' to enable FE-aware prediction.",
      call. = FALSE
    )
  }

  newdata = as.data.frame(newdata)

  betas = object$betahat
  if (is.null(betas)) {
    stop("Stored slope coefficients are unavailable for prediction.", call. = FALSE)
  }
  beta_names = rownames(betas)
  betas = as.numeric(betas[, 1])
  names(betas) = beta_names

  predict_formula = object$predict_formula
  if (is.null(predict_formula)) {
    predict_formula = reformulate(c(object$xvars, object$fe))
  }
  slope_formula = object$predict_slope_formula
  if (is.null(slope_formula)) {
    slope_formula = formula(object$fml, lhs = 0, rhs = 1)
  }

  needed_vars = all.vars(predict_formula)
  missing_vars = setdiff(needed_vars, names(newdata))
  if (length(missing_vars)) {
    stop(
      sprintf("newdata is missing required variables: %s", paste(missing_vars, collapse = ", ")),
      call. = FALSE
    )
  }

  xlevels = object$predict_xlevels
  model_frame = tryCatch(
    stats::model.frame(
      predict_formula,
      data = newdata,
      xlev = xlevels,
      na.action = stats::na.pass
    ),
    error = function(e) {
      stop(sprintf("Failed to build prediction frame: %s", conditionMessage(e)), call. = FALSE)
    }
  )

  slope_contrasts = object$predict_contrasts
  if (!is.null(slope_contrasts)) {
    slope_vars = all.vars(slope_formula)
    slope_contrasts = slope_contrasts[names(slope_contrasts) %in% slope_vars]
    if (!length(slope_contrasts)) {
      slope_contrasts = NULL
    }
  }

  mm = stats::model.matrix(
    slope_formula,
    data = model_frame,
    contrasts.arg = slope_contrasts
  )
  colnames(mm) = standardize_coef_names(colnames(mm))

  mm_aligned = matrix(0, nrow(mm), length(betas), dimnames = list(NULL, names(betas)))
  common = intersect(colnames(mm), names(betas))
  mm_aligned[, common] = mm[, common, drop = FALSE]
  eta = as.vector(mm_aligned %*% betas)

  if (!is.null(object$alpha) && length(object$fe)) {
    for (f in object$fe) {
      alpha_f = object$alpha[[f]]
      eta = eta + unname(alpha_f[as.character(model_frame[[f]])])
    }
  }

  if (type == "response") {
    return(exp(eta))
  } else {
    return(eta)
  }
}


#' Predict dbglm objects against a backend source
#' @keywords internal
predict_dbglm_backend = function(object, type, conn, table, data, path, sql_only, output_table, overwrite) {
  db_setup = setup_db_connection(conn, table, data, path, caller = "predict_dbglm")
  conn = db_setup$conn
  own_conn = db_setup$own_conn
  from_statement = db_setup$from_statement

  on.exit({
    if (own_conn && DBI::dbIsValid(conn)) DBI::dbDisconnect(conn)
  })

  select_sql = build_dbglm_prediction_sql(
    object = object,
    from_statement = from_statement,
    type = type,
    include_input = !is.null(output_table)
  )
  sql = build_dbglm_prediction_output_sql(
    conn = conn,
    select_sql = select_sql,
    output_table = output_table
  )

  if (isTRUE(sql_only)) {
    return(sql)
  }

  if (!is.null(output_table)) {
    if (isTRUE(own_conn)) {
      stop("`output_table` requires an explicit persistent database connection.", call. = FALSE)
    }
    if (isTRUE(overwrite)) {
      output_table_sql = as.character(DBI::dbQuoteIdentifier(conn, output_table))
      DBI::dbExecute(conn, paste0("DROP TABLE IF EXISTS ", output_table_sql))
    }
    tryCatch(
      DBI::dbExecute(conn, sql),
      error = function(e) {
        msg = conditionMessage(e)
        if (!isTRUE(overwrite) && grepl("already exists|exists", msg, ignore.case = TRUE)) {
          stop(sprintf("Table `%s` already exists. Set `overwrite = TRUE` to replace it.", output_table), call. = FALSE)
        }
        stop(e)
      }
    )
    return(invisible(output_table))
  }

  DBI::dbGetQuery(conn, sql)$prediction
}


#' Build a SQL prediction query for dbglm objects
#' @keywords internal
build_dbglm_prediction_sql = function(object, from_statement, type, include_input = FALSE) {
  if (!is.null(object$predict_contrasts) && length(object$predict_contrasts)) {
    unsupported = vapply(
      object$predict_contrasts,
      function(x) !(is.null(x) || identical(x, "contr.treatment")),
      logical(1)
    )
    if (any(unsupported)) {
      stop("SQL prediction currently supports treatment-coded factors only.", call. = FALSE)
    }
  }

  slope_formula = object$predict_slope_formula
  if (is.null(slope_formula)) {
    slope_formula = formula(object$fml, lhs = 0, rhs = 1)
  }

  sql_design = sql_model_matrix_from_xlevels(
    formula = slope_formula,
    xlevels = object$predict_xlevels,
    fe_vars = object$fe
  )

  betas = object$betahat
  if (is.null(betas)) {
    stop("Stored slope coefficients are unavailable for SQL prediction.", call. = FALSE)
  }
  betas = as.numeric(betas[, 1])
  names(betas) = rownames(object$betahat)

  rhs_terms = terms(slope_formula)
  xb_terms = character(0)
  if (attr(rhs_terms, "intercept") == 1 && "(Intercept)" %in% names(betas)) {
    xb_terms = c(xb_terms, sprintf("%s * 1.0", sql_num(betas["(Intercept)"])))
  }

  if (length(sql_design$col_names)) {
    std_names = standardize_coef_names(sql_design$col_names)
    common = intersect(std_names, names(betas))
    xb_terms = c(
      xb_terms,
      vapply(
        common,
        function(nm) {
          idx = match(nm, std_names)
          sprintf("%s * (%s)", sql_num(betas[[nm]]), sql_design$select_exprs[[idx]])
        },
        character(1)
      )
    )
  }
  xb_expr = if (length(xb_terms)) paste(xb_terms, collapse = " + ") else "0.0"

  fe_exprs = character(0)
  if (!is.null(object$alpha) && length(object$fe)) {
    fe_exprs = vapply(
      object$fe,
      function(f) sql_fe_offset_case_expr(f, object$alpha[[f]], table_alias = "pred"),
      character(1)
    )
  }
  fe_expr = if (length(fe_exprs)) paste(fe_exprs, collapse = " + ") else "0.0"
  eta_expr = paste0("(", xb_expr, ") + (", fe_expr, ")")
  pred_expr = if (type == "response") paste0("EXP(", eta_expr, ")") else eta_expr

  paste0(
    "SELECT ",
    if (isTRUE(include_input)) "pred.*, " else "",
    pred_expr,
    " AS prediction\n",
    "FROM (SELECT * ",
    from_statement,
    ") AS pred"
  )
}


#' Build a materialized prediction SQL statement
#' @keywords internal
build_dbglm_prediction_output_sql = function(conn, select_sql, output_table = NULL) {
  if (is.null(output_table)) {
    return(select_sql)
  }

  output_table_sql = as.character(DBI::dbQuoteIdentifier(conn, output_table))
  paste0("CREATE TABLE ", output_table_sql, " AS ", select_sql)
}


#' Build SQL design expressions from stored dbglm factor levels
#' @keywords internal
sql_model_matrix_from_xlevels = function(formula, xlevels = list(), fe_vars = character(), sep = "_x_") {
  tt = terms(formula)
  term_labels = attr(tt, "term.labels")
  if (!length(term_labels)) {
    return(list(select_exprs = character(), col_names = character(), factor_levels = xlevels))
  }

  vars = unique(all.vars(formula))
  col_info = list(types = list(), levels = list())
  for (v in vars) {
    if (v %in% names(xlevels)) {
      col_info$types[[v]] = "factor"
      col_info$levels[[v]] = as.character(xlevels[[v]])
    } else {
      col_info$types[[v]] = "numeric"
    }
  }

  result = list(select_exprs = character(), col_names = character())
  for (term in term_labels) {
    expanded = expand_prediction_term(
      term = term,
      col_info = col_info,
      sep = sep,
      all_terms = unique(c(term_labels, fe_vars)),
      fe_vars = fe_vars
    )
    result$select_exprs = c(result$select_exprs, vapply(expanded, `[[`, character(1), "sql"))
    result$col_names = c(result$col_names, vapply(expanded, `[[`, character(1), "name"))
  }
  result$factor_levels = xlevels
  result
}


#' Expand a prediction term into SQL expressions
#' @keywords internal
expand_prediction_term = function(term, col_info, sep = "_x_", all_terms = character(), fe_vars = character()) {
  vars = strsplit(term, ":", fixed = TRUE)[[1]]
  is_interaction = length(vars) > 1
  expansions = lapply(vars, function(v) {
    drop_ref = TRUE
    if (is_interaction && identical(col_info$types[[v]], "factor")) {
      other_term = paste(sort(setdiff(vars, v)), collapse = ":")
      drop_ref = v %in% fe_vars || other_term %in% all_terms
    }
    expand_prediction_variable(v, col_info, in_interaction = is_interaction, drop_ref = drop_ref)
  })
  cross_product(expansions, sep)
}


#' Expand a prediction variable into a SQL expression
#' @keywords internal
expand_prediction_variable = function(var, col_info, in_interaction, drop_ref = TRUE) {
  is_factor = identical(col_info$types[[var]], "factor")
  if (!is_factor) {
    return(list(list(sql = paste0("pred.", var), name = var)))
  }

  lvls = as.character(col_info$levels[[var]])
  if (length(lvls) < 2) {
    return(list(list(sql = "1.0", name = paste0(var, "_constant"))))
  }
  if (drop_ref) {
    lvls = lvls[-1]
  }
  known_lvls = as.character(col_info$levels[[var]])
  known_sql = paste(sprintf("'%s'", gsub("'", "''", known_lvls)), collapse = ", ")

  lapply(lvls, function(lvl) {
    lvl_escaped = gsub("'", "''", lvl)
    list(
      sql = paste0(
        "CASE ",
        "WHEN CAST(pred.", var, " AS VARCHAR) IS NULL THEN NULL ",
        "WHEN CAST(pred.", var, " AS VARCHAR) = '", lvl_escaped, "' THEN 1.0 ",
        "WHEN CAST(pred.", var, " AS VARCHAR) IN (", known_sql, ") THEN 0.0 ",
        "ELSE NULL END"
      ),
      name = paste0(var, lvl)
    )
  })
}


#' Build a SQL CASE expression for absorbed FE offsets
#' @keywords internal
sql_fe_offset_case_expr = function(fe_name, alpha, table_alias = "pred") {
  alpha = alpha[order(names(alpha))]
  branches = paste(
    sprintf(
      "WHEN CAST(%s.%s AS VARCHAR) = '%s' THEN %s",
      table_alias,
      fe_name,
      gsub("'", "''", names(alpha)),
      vapply(alpha, sql_num, character(1))
    ),
    collapse = " "
  )
  paste0(
    "CASE ",
    "WHEN CAST(", table_alias, ".", fe_name, " AS VARCHAR) IS NULL THEN NULL ",
    branches,
    " ELSE NULL END"
  )
}
