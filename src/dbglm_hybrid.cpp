#include <Rcpp.h>
using namespace Rcpp;

namespace {

double compute_xb(const NumericMatrix& X, const NumericVector& beta, int i) {
  const int p = X.ncol();
  double xb = 0.0;
  for (int j = 0; j < p; ++j) {
    xb += X(i, j) * beta[j];
  }
  return xb;
}

double compute_offset(const IntegerMatrix& fe_ids, const std::vector<NumericVector>& alphas, int i) {
  const int k = fe_ids.ncol();
  double offset = 0.0;
  for (int f = 0; f < k; ++f) {
    offset += alphas[f][fe_ids(i, f)];
  }
  return offset;
}

double clamp_mu(double eta) {
  double mu = std::exp(eta);
  return mu < 1e-10 ? 1e-10 : mu;
}

} // namespace

//' Accumulate FE closed-form numerators and denominators on one chunk
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_fe_chunk_accum(
  const NumericMatrix& X,
  const NumericVector& sum_y,
  const NumericVector& n_cell,
  const IntegerMatrix& fe_ids,
  const NumericVector& beta,
  const List& alpha_list,
  const int target_fe,
  const int family_code
) {
  const int n = X.nrow();
  const int k = fe_ids.ncol();

  std::vector<NumericVector> alphas(k);
  for (int f = 0; f < k; ++f) {
    alphas[f] = alpha_list[f];
  }

  NumericVector alpha_target = alphas[target_fe];
  NumericVector num(alpha_target.size());
  NumericVector den(alpha_target.size());

  for (int i = 0; i < n; ++i) {
    const int gid = fe_ids(i, target_fe);
    const double xb = compute_xb(X, beta, i);
    const double offset = compute_offset(fe_ids, alphas, i);
    const double eta_without = xb + offset - alpha_target[gid];
    const double mu_without = clamp_mu(eta_without);

    if (family_code == 1) {
      num[gid] += sum_y[i];
      den[gid] += n_cell[i] * mu_without;
    } else if (family_code == 2) {
      num[gid] += sum_y[i] / mu_without;
      den[gid] += n_cell[i];
    } else {
      num[gid] += sum_y[i] * mu_without;
      den[gid] += n_cell[i] * mu_without * mu_without;
    }
  }

  return List::create(_["num"] = num, _["den"] = den);
}


//' Accumulate IRLS moments on one chunk
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_moment_chunk(
  const NumericMatrix& X,
  const NumericVector& sum_y,
  const NumericVector& n_cell,
  const NumericVector& aux1,
  const NumericVector& aux2,
  const IntegerMatrix& fe_ids,
  const NumericVector& beta,
  const List& alpha_list,
  const int family_code
) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int k = fe_ids.ncol();

  std::vector<NumericVector> alphas(k);
  for (int f = 0; f < k; ++f) {
    alphas[f] = alpha_list[f];
  }

  NumericMatrix XtWX(p, p);
  NumericVector XtWz(p);
  double deviance = 0.0;

  for (int i = 0; i < n; ++i) {
    const double xb = compute_xb(X, beta, i);
    const double eta = xb + compute_offset(fe_ids, alphas, i);
    const double mu = clamp_mu(eta);
    const double mean_y = sum_y[i] / n_cell[i];
    const double z_tilde = xb + (mean_y - mu) / mu;

    double w = 0.0;
    if (family_code == 1) {
      w = n_cell[i] * mu;
      deviance += 2.0 * (aux1[i] - sum_y[i] * std::log(mu) - (sum_y[i] - n_cell[i] * mu));
    } else if (family_code == 2) {
      w = n_cell[i];
      deviance += 2.0 * (-aux2[i] + n_cell[i] * std::log(mu) + sum_y[i] / mu - n_cell[i]);
    } else {
      w = n_cell[i] * mu * mu;
      deviance += aux1[i] - 2.0 * mu * sum_y[i] + n_cell[i] * mu * mu;
    }

    for (int a = 0; a < p; ++a) {
      const double xa = X(i, a);
      XtWz[a] += w * xa * z_tilde;
      for (int b = a; b < p; ++b) {
        XtWX(a, b) += w * xa * X(i, b);
      }
    }
  }

  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < a; ++b) {
      XtWX(a, b) = XtWX(b, a);
    }
  }

  return List::create(
    _["XtWX"] = XtWX,
    _["XtWz"] = XtWz,
    _["deviance"] = deviance
  );
}


//' Accumulate weighted FE absorption means for one chunk
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_absorb_chunk_accum(
  const NumericMatrix& X,
  const NumericVector& n_cell,
  const IntegerMatrix& fe_ids,
  const List& effects,
  const int target_fe,
  const NumericVector& beta,
  const List& alpha_list,
  const int family_code
) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int k = fe_ids.ncol();

  std::vector<NumericMatrix> eff(k);
  for (int f = 0; f < k; ++f) {
    eff[f] = as<NumericMatrix>(effects[f]);
  }
  std::vector<NumericVector> alphas(k);
  for (int f = 0; f < k; ++f) {
    alphas[f] = alpha_list[f];
  }

  NumericMatrix target_eff = eff[target_fe];
  NumericMatrix num(target_eff.nrow(), p);
  NumericVector den(target_eff.nrow());

  for (int i = 0; i < n; ++i) {
    const int gid = fe_ids(i, target_fe);
    const double xb = compute_xb(X, beta, i);
    const double eta = xb + compute_offset(fe_ids, alphas, i);
    const double mu = clamp_mu(eta);
    double w = 0.0;
    if (family_code == 1) {
      w = n_cell[i] * mu;
    } else if (family_code == 2) {
      w = n_cell[i];
    } else {
      w = n_cell[i] * mu * mu;
    }

    den[gid] += w;
    for (int a = 0; a < p; ++a) {
      double row_val = X(i, a);
      for (int f = 0; f < k; ++f) {
        if (f == target_fe) continue;
        row_val -= eff[f](fe_ids(i, f), a);
      }
      num(gid, a) += w * row_val;
    }
  }

  return List::create(_["num"] = num, _["den"] = den);
}


//' Accumulate absorbed weighted XtX on one chunk
//' @keywords internal
// [[Rcpp::export]]
NumericMatrix cpp_glm_absorb_chunk_xtx(
  const NumericMatrix& X,
  const NumericVector& n_cell,
  const IntegerMatrix& fe_ids,
  const List& effects,
  const NumericVector& beta,
  const List& alpha_list,
  const int family_code
) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int k = fe_ids.ncol();

  std::vector<NumericMatrix> eff(k);
  for (int f = 0; f < k; ++f) {
    eff[f] = as<NumericMatrix>(effects[f]);
  }
  std::vector<NumericVector> alphas(k);
  for (int f = 0; f < k; ++f) {
    alphas[f] = alpha_list[f];
  }

  NumericMatrix XtX(p, p);

  for (int i = 0; i < n; ++i) {
    const double xb = compute_xb(X, beta, i);
    const double eta = xb + compute_offset(fe_ids, alphas, i);
    const double mu = clamp_mu(eta);
    double w = 0.0;
    if (family_code == 1) {
      w = n_cell[i] * mu;
    } else if (family_code == 2) {
      w = n_cell[i];
    } else {
      w = n_cell[i] * mu * mu;
    }

    for (int a = 0; a < p; ++a) {
      double ra = X(i, a);
      for (int f = 0; f < k; ++f) {
        ra -= eff[f](fe_ids(i, f), a);
      }
      for (int b = a; b < p; ++b) {
        double rb = X(i, b);
        for (int f = 0; f < k; ++f) {
          rb -= eff[f](fe_ids(i, f), b);
        }
        XtX(a, b) += w * ra * rb;
      }
    }
  }

  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < a; ++b) {
      XtX(a, b) = XtX(b, a);
    }
  }

  return XtX;
}


//' Update FE closed forms on a fully materialized working set
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_materialized_update_fe(
  const NumericMatrix& X,
  const NumericVector& sum_y,
  const NumericVector& n_cell,
  const IntegerMatrix& fe_ids,
  const NumericVector& beta,
  const List& alpha_list,
  const int family_code,
  const double tolerance,
  const int max_iterations
) {
  const int n = X.nrow();
  const int k = fe_ids.ncol();

  std::vector<NumericVector> alphas(k);
  for (int f = 0; f < k; ++f) {
    alphas[f] = alpha_list[f];
  }

  NumericVector xb(n);
  NumericVector offset(n);
  for (int i = 0; i < n; ++i) {
    xb[i] = compute_xb(X, beta, i);
    offset[i] = compute_offset(fe_ids, alphas, i);
  }

  bool converged = false;
  int iter = 0;
  double max_change = 0.0;

  for (iter = 1; iter <= max_iterations; ++iter) {
    max_change = 0.0;

    for (int f = 0; f < k; ++f) {
      NumericVector alpha_old = alphas[f];
      const int n_levels = alpha_old.size();
      NumericVector num(n_levels);
      NumericVector den(n_levels);

      for (int i = 0; i < n; ++i) {
        const int gid = fe_ids(i, f);
        const double eta_without = xb[i] + offset[i] - alpha_old[gid];
        const double mu_without = clamp_mu(eta_without);

        if (family_code == 1) {
          num[gid] += sum_y[i];
          den[gid] += n_cell[i] * mu_without;
        } else if (family_code == 2) {
          num[gid] += sum_y[i] / mu_without;
          den[gid] += n_cell[i];
        } else {
          num[gid] += sum_y[i] * mu_without;
          den[gid] += n_cell[i] * mu_without * mu_without;
        }
      }

      NumericVector alpha_new(n_levels);
      for (int g = 0; g < n_levels; ++g) {
        double value = 0.0;
        if (num[g] > 0.0 && den[g] > 0.0) {
          value = std::log(num[g] / den[g]);
          if (!std::isfinite(value)) {
            value = 0.0;
          }
        }
        alpha_new[g] = value;
        const double change = std::abs(alpha_new[g] - alpha_old[g]);
        if (change > max_change) {
          max_change = change;
        }
      }

      for (int i = 0; i < n; ++i) {
        const int gid = fe_ids(i, f);
        offset[i] += alpha_new[gid] - alpha_old[gid];
      }
      alphas[f] = alpha_new;
    }

    if (max_change < tolerance) {
      converged = true;
      break;
    }
  }

  List alpha_out(k);
  for (int f = 0; f < k; ++f) {
    alpha_out[f] = alphas[f];
  }

  return List::create(
    _["alpha"] = alpha_out,
    _["offset"] = offset,
    _["converged"] = converged,
    _["n_iter"] = iter,
    _["max_change"] = max_change
  );
}


//' Compute IRLS moments on a fully materialized working set
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_materialized_moments(
  const NumericMatrix& X,
  const NumericVector& sum_y,
  const NumericVector& n_cell,
  const NumericVector& aux1,
  const NumericVector& aux2,
  const NumericVector& beta,
  const NumericVector& offset,
  const int family_code
) {
  const int n = X.nrow();
  const int p = X.ncol();
  NumericMatrix XtWX(p, p);
  NumericVector XtWz(p);
  double deviance = 0.0;

  for (int i = 0; i < n; ++i) {
    const double xb = compute_xb(X, beta, i);
    const double eta = xb + offset[i];
    const double mu = clamp_mu(eta);
    const double mean_y = sum_y[i] / n_cell[i];
    const double z_tilde = xb + (mean_y - mu) / mu;

    double w = 0.0;
    if (family_code == 1) {
      w = n_cell[i] * mu;
      deviance += 2.0 * (aux1[i] - sum_y[i] * std::log(mu) - (sum_y[i] - n_cell[i] * mu));
    } else if (family_code == 2) {
      w = n_cell[i];
      deviance += 2.0 * (-aux2[i] + n_cell[i] * std::log(mu) + sum_y[i] / mu - n_cell[i]);
    } else {
      w = n_cell[i] * mu * mu;
      deviance += aux1[i] - 2.0 * mu * sum_y[i] + n_cell[i] * mu * mu;
    }

    for (int a = 0; a < p; ++a) {
      const double xa = X(i, a);
      XtWz[a] += w * xa * z_tilde;
      for (int b = a; b < p; ++b) {
        XtWX(a, b) += w * xa * X(i, b);
      }
    }
  }

  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < a; ++b) {
      XtWX(a, b) = XtWX(b, a);
    }
  }

  return List::create(
    _["XtWX"] = XtWX,
    _["XtWz"] = XtWz,
    _["deviance"] = deviance
  );
}


//' Compute absorbed weighted Hessian on a fully materialized working set
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_materialized_absorbed_xtwx(
  const NumericMatrix& X,
  const NumericVector& n_cell,
  const IntegerMatrix& fe_ids,
  const NumericVector& beta,
  const List& alpha_list,
  const int family_code,
  const double tolerance,
  const int max_iterations
) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int k = fe_ids.ncol();

  std::vector<NumericVector> alphas(k);
  for (int f = 0; f < k; ++f) {
    alphas[f] = alpha_list[f];
  }

  NumericVector weights(n);
  for (int i = 0; i < n; ++i) {
    const double xb = compute_xb(X, beta, i);
    const double eta = xb + compute_offset(fe_ids, alphas, i);
    const double mu = clamp_mu(eta);
    if (family_code == 1) {
      weights[i] = n_cell[i] * mu;
    } else if (family_code == 2) {
      weights[i] = n_cell[i];
    } else {
      weights[i] = n_cell[i] * mu * mu;
    }
  }

  std::vector<NumericMatrix> effects(k);
  for (int f = 0; f < k; ++f) {
    int n_levels = alphas[f].size();
    effects[f] = NumericMatrix(n_levels, p);
  }

  bool converged = false;
  int iter = 0;
  double max_change = 0.0;

  for (iter = 1; iter <= max_iterations; ++iter) {
    max_change = 0.0;

    for (int f = 0; f < k; ++f) {
      const int n_levels = effects[f].nrow();
      NumericMatrix num(n_levels, p);
      NumericVector den(n_levels);

      for (int i = 0; i < n; ++i) {
        const int gid = fe_ids(i, f);
        const double w = weights[i];
        den[gid] += w;

        for (int a = 0; a < p; ++a) {
          double row_val = X(i, a);
          for (int g = 0; g < k; ++g) {
            if (g == f) continue;
            row_val -= effects[g](fe_ids(i, g), a);
          }
          num(gid, a) += w * row_val;
        }
      }

      NumericMatrix new_eff(n_levels, p);
      for (int lev = 0; lev < n_levels; ++lev) {
        if (den[lev] > 0.0) {
          for (int a = 0; a < p; ++a) {
            new_eff(lev, a) = num(lev, a) / den[lev];
          }
        }
      }
      if (n_levels > 0) {
        for (int a = 0; a < p; ++a) {
          new_eff(0, a) = 0.0;
        }
      }

      for (int lev = 0; lev < n_levels; ++lev) {
        for (int a = 0; a < p; ++a) {
          const double change = std::abs(new_eff(lev, a) - effects[f](lev, a));
          if (change > max_change) {
            max_change = change;
          }
        }
      }
      effects[f] = new_eff;
    }

    if (max_change < tolerance) {
      converged = true;
      break;
    }
  }

  NumericMatrix XtWX(p, p);
  for (int i = 0; i < n; ++i) {
    const double w = weights[i];
    for (int a = 0; a < p; ++a) {
      double ra = X(i, a);
      for (int f = 0; f < k; ++f) {
        ra -= effects[f](fe_ids(i, f), a);
      }
      for (int b = a; b < p; ++b) {
        double rb = X(i, b);
        for (int f = 0; f < k; ++f) {
          rb -= effects[f](fe_ids(i, f), b);
        }
        XtWX(a, b) += w * ra * rb;
      }
    }
  }

  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < a; ++b) {
      XtWX(a, b) = XtWX(b, a);
    }
  }

  return List::create(
    _["XtWX"] = XtWX,
    _["converged"] = converged,
    _["n_iter"] = iter,
    _["max_change"] = max_change
  );
}


//' Compute weighted absorbed crossproducts for preliminary collinearity checks
//' @keywords internal
// [[Rcpp::export]]
List cpp_glm_materialized_precollin(
  const NumericMatrix& X,
  const NumericVector& y,
  const NumericVector& weights,
  const IntegerMatrix& fe_ids,
  const double tolerance,
  const int max_iterations
) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int k = fe_ids.ncol();

  if (k == 0) {
    NumericMatrix XtX(p, p);
    NumericVector Xty(p);
    for (int i = 0; i < n; ++i) {
      const double w = weights[i];
      const double yi = y[i];
      for (int a = 0; a < p; ++a) {
        const double xa = X(i, a);
        Xty[a] += w * xa * yi;
        for (int b = a; b < p; ++b) {
          XtX(a, b) += w * xa * X(i, b);
        }
      }
    }
    for (int a = 0; a < p; ++a) {
      for (int b = 0; b < a; ++b) {
        XtX(a, b) = XtX(b, a);
      }
    }
    return List::create(
      _["XtX"] = XtX,
      _["Xty"] = Xty,
      _["converged"] = true,
      _["n_iter"] = 0,
      _["max_change"] = 0.0
    );
  }

  std::vector<int> n_levels(k);
  for (int f = 0; f < k; ++f) {
    int max_id = 0;
    for (int i = 0; i < n; ++i) {
      if (fe_ids(i, f) > max_id) {
        max_id = fe_ids(i, f);
      }
    }
    n_levels[f] = max_id + 1;
  }

  std::vector<NumericMatrix> x_effects(k);
  std::vector<NumericVector> y_effects(k);
  for (int f = 0; f < k; ++f) {
    x_effects[f] = NumericMatrix(n_levels[f], p);
    y_effects[f] = NumericVector(n_levels[f]);
  }

  bool converged = false;
  int iter = 0;
  double max_change = 0.0;

  for (iter = 1; iter <= max_iterations; ++iter) {
    max_change = 0.0;

    for (int f = 0; f < k; ++f) {
      const int lev = n_levels[f];
      NumericMatrix x_num(lev, p);
      NumericVector y_num(lev);
      NumericVector den(lev);

      for (int i = 0; i < n; ++i) {
        const int gid = fe_ids(i, f);
        const double w = weights[i];
        den[gid] += w;

        double y_res = y[i];
        for (int g = 0; g < k; ++g) {
          if (g == f) continue;
          y_res -= y_effects[g][fe_ids(i, g)];
        }
        y_num[gid] += w * y_res;

        for (int a = 0; a < p; ++a) {
          double x_res = X(i, a);
          for (int g = 0; g < k; ++g) {
            if (g == f) continue;
            x_res -= x_effects[g](fe_ids(i, g), a);
          }
          x_num(gid, a) += w * x_res;
        }
      }

      NumericMatrix x_new(lev, p);
      NumericVector y_new(lev);
      for (int g = 0; g < lev; ++g) {
        if (den[g] <= 0.0) continue;
        y_new[g] = y_num[g] / den[g];
        for (int a = 0; a < p; ++a) {
          x_new(g, a) = x_num(g, a) / den[g];
        }
      }
      if (lev > 0) {
        y_new[0] = 0.0;
        for (int a = 0; a < p; ++a) {
          x_new(0, a) = 0.0;
        }
      }

      for (int g = 0; g < lev; ++g) {
        const double y_change = std::abs(y_new[g] - y_effects[f][g]);
        if (y_change > max_change) {
          max_change = y_change;
        }
        for (int a = 0; a < p; ++a) {
          const double x_change = std::abs(x_new(g, a) - x_effects[f](g, a));
          if (x_change > max_change) {
            max_change = x_change;
          }
        }
      }

      x_effects[f] = x_new;
      y_effects[f] = y_new;
    }

    if (max_change < tolerance) {
      converged = true;
      break;
    }
  }

  NumericMatrix XtX(p, p);
  NumericVector Xty(p);
  for (int i = 0; i < n; ++i) {
    const double w = weights[i];
    double y_res = y[i];
    for (int f = 0; f < k; ++f) {
      y_res -= y_effects[f][fe_ids(i, f)];
    }

    for (int a = 0; a < p; ++a) {
      double xa = X(i, a);
      for (int f = 0; f < k; ++f) {
        xa -= x_effects[f](fe_ids(i, f), a);
      }
      Xty[a] += w * xa * y_res;
      for (int b = a; b < p; ++b) {
        double xb = X(i, b);
        for (int f = 0; f < k; ++f) {
          xb -= x_effects[f](fe_ids(i, f), b);
        }
        XtX(a, b) += w * xa * xb;
      }
    }
  }

  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < a; ++b) {
      XtX(a, b) = XtX(b, a);
    }
  }

  return List::create(
    _["XtX"] = XtX,
    _["Xty"] = Xty,
    _["converged"] = converged,
    _["n_iter"] = iter,
    _["max_change"] = max_change
  );
}
