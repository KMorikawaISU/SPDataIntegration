#include <RcppArmadillo.h>
#include <unordered_map>
#include <sstream>
#include <vector>
#include <cmath>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

namespace {

inline double clamp_exp_arg(double z, double bound = 35.0) {
  if (z > bound) return bound;
  if (z < -bound) return -bound;
  return z;
}

inline double safe_exp_cpp(double z, double bound = 35.0) {
  return std::exp(clamp_exp_arg(z, bound));
}

inline double logistic_from_eta(double eta) {
  if (eta >= 0) {
    double e = std::exp(-std::min(eta, 35.0));
    return 1.0 / (1.0 + e);
  } else {
    double e = std::exp(std::max(eta, -35.0));
    return e / (1.0 + e);
  }
}

inline std::string row_key(const arma::mat& X, arma::uword i) {
  std::ostringstream oss;
  for (arma::uword j = 0; j < X.n_cols; ++j) {
    // Row keys are used only in the discrete-x1 path. R inputs are expected to be
    // integer-like category codes or one-hot/factor model-matrix columns.
    long long val = static_cast<long long>(std::llround(X(i, j) * 100000000.0));
    oss << val << '|';
  }
  return oss.str();
}

typedef std::unordered_map<std::string, std::vector<arma::uword> > GroupMap;

GroupMap build_group_map(const arma::mat& X) {
  GroupMap groups;
  for (arma::uword i = 0; i < X.n_rows; ++i) {
    groups[row_key(X, i)].push_back(i);
  }
  return groups;
}

std::vector<arma::uword> all_indices(arma::uword n) {
  std::vector<arma::uword> idx(n);
  for (arma::uword i = 0; i < n; ++i) idx[i] = i;
  return idx;
}

inline double gaussian_product_kernel(const arma::mat& A, arma::uword ia,
                                      const arma::mat& B, arma::uword ib,
                                      const arma::vec& h) {
  if (A.n_cols == 0) return 1.0;
  double d2 = 0.0;
  for (arma::uword j = 0; j < A.n_cols; ++j) {
    double hj = h.n_elem == 1 ? h(0) : h(j);
    if (!std::isfinite(hj) || hj <= 0.0) hj = 1.0;
    double u = (A(ia, j) - B(ib, j)) / hj;
    d2 += u * u;
    if (d2 > 1400.0) return 0.0;
  }
  return std::exp(-0.5 * d2);
}

inline double safe_ratio(double numerator, double denominator, double eps) {
  if (!std::isfinite(numerator)) numerator = 0.0;
  if (!std::isfinite(denominator) || denominator < eps) denominator = eps;
  return numerator / denominator;
}

} // namespace

// Evaluate profiled nuisance functions at an evaluation sample using a training sample.
// Supports multi-dimensional x1 and x2. When x1_discrete is true, smoothing in x1
// is exact matching by the full x1 row pattern; otherwise Gaussian product kernels
// are used for x1. Smoothing in x2 always uses a Gaussian product kernel.
// [[Rcpp::export]]
Rcpp::List ppml_eval_cpp(const arma::mat& x1_eval,
                         const arma::mat& x2_eval,
                         const arma::vec& y_eval,
                         const arma::mat& x1_train,
                         const arma::mat& x2_train,
                         const arma::vec& w_a_train,
                         const arma::vec& delta_b_train,
                         const arma::vec& delta_a_train,
                         const arma::vec& y_train,
                         double gamma,
                         const arma::vec& h1,
                         const arma::vec& h2,
                         bool x1_discrete,
                         double eps = 1e-8) {
  const arma::uword n_eval = x1_eval.n_rows;
  const arma::uword n_train = x1_train.n_rows;

  if (x2_eval.n_rows != n_eval || y_eval.n_elem != n_eval) {
    Rcpp::stop("Evaluation inputs have incompatible lengths.");
  }
  if (x2_train.n_rows != n_train || w_a_train.n_elem != n_train ||
      delta_b_train.n_elem != n_train || delta_a_train.n_elem != n_train ||
      y_train.n_elem != n_train) {
    Rcpp::stop("Training inputs have incompatible lengths.");
  }
  if (x1_eval.n_cols != x1_train.n_cols) Rcpp::stop("x1 column mismatch.");
  if (x2_eval.n_cols != x2_train.n_cols) Rcpp::stop("x2 column mismatch.");

  GroupMap groups;
  if (x1_discrete) groups = build_group_map(x1_train);
  std::vector<arma::uword> all_idx = all_indices(n_train);

  arma::vec g(n_eval), m(n_eval), der_g(n_eval), der_m(n_eval);
  arma::vec pm(n_eval), og(n_eval), pi_marg(n_eval), pi_cond(n_eval);
  arma::vec mu1(n_eval), mu0(n_eval), muhat(n_eval);

  // Global fallback ratios. These are used when a discrete row pattern has no
  // support or a local denominator degenerates.
  double global_rg0 = 0.0, global_rg1 = 0.0, global_gd = 0.0, global_rgd = 0.0;
  double global_Md = 0.0, global_rmd = 0.0, global_rm0 = 0.0, global_rm1 = 0.0, global_y = 0.0;
  for (arma::uword j = 0; j < n_train; ++j) {
    double yj = std::isfinite(y_train(j)) ? y_train(j) : 0.0;
    double db = delta_b_train(j);
    double da_w = delta_a_train(j) * w_a_train(j);
    double eg = db * safe_exp_cpp(gamma * yj);
    global_rg0 += eg;
    global_rg1 += eg * yj;
    global_gd  += da_w - db;
    global_rgd += da_w;
    global_Md  += db;
    global_rmd += da_w;
    global_rm0 += eg;
    global_rm1 += eg * yj;
    global_y   += db * yj;
  }
  global_rg0 = std::max(global_rg0, eps);
  global_gd  = std::max(global_gd, eps);
  global_rgd = std::max(global_rgd, eps);
  global_Md  = std::max(global_Md, eps);
  global_rmd = std::max(global_rmd, eps);
  global_rm0 = std::max(global_rm0, eps);

  for (arma::uword i = 0; i < n_eval; ++i) {
    const std::vector<arma::uword>* idx_ptr = &all_idx;
    bool fallback_group = false;
    if (x1_discrete) {
      GroupMap::const_iterator it = groups.find(row_key(x1_eval, i));
      if (it != groups.end() && !it->second.empty()) {
        idx_ptr = &(it->second);
      } else {
        fallback_group = true;
      }
    }
    const std::vector<arma::uword>& idx = *idx_ptr;

    double rg0 = 0.0, rg1 = 0.0, gd = 0.0, rgd = 0.0;
    double Md = 0.0, rmd = 0.0, rm0 = 0.0, rm1 = 0.0, yn = 0.0;

    for (std::vector<arma::uword>::const_iterator it = idx.begin(); it != idx.end(); ++it) {
      arma::uword j = *it;
      double k1 = 1.0;
      if (!x1_discrete) k1 = gaussian_product_kernel(x1_eval, i, x1_train, j, h1);
      if (k1 <= 0.0) continue;

      double yj = std::isfinite(y_train(j)) ? y_train(j) : 0.0;
      double db = delta_b_train(j);
      double da_w = delta_a_train(j) * w_a_train(j);
      double eg = db * safe_exp_cpp(gamma * yj);

      rg0 += eg * k1;
      rg1 += eg * yj * k1;
      gd  += (da_w - db) * k1;
      rgd += da_w * k1;

      double k2 = gaussian_product_kernel(x2_eval, i, x2_train, j, h2);
      double kx = k1 * k2;
      if (kx <= 0.0) continue;

      Md  += db * kx;
      rmd += da_w * kx;
      rm0 += eg * kx;
      rm1 += eg * yj * kx;
      yn  += db * yj * kx;
    }

    if (fallback_group || rg0 < eps || gd < eps || rgd < eps) {
      if (rg0 < eps) rg0 = global_rg0;
      if (gd  < eps) gd  = global_gd;
      if (rgd < eps) rgd = global_rgd;
      if (std::fabs(rg1) < eps && global_rg1 != 0.0) rg1 = global_rg1;
    }
    if (Md < eps || rmd < eps || rm0 < eps) {
      if (Md  < eps) Md  = global_Md;
      if (rmd < eps) rmd = global_rmd;
      if (rm0 < eps) rm0 = global_rm0;
      if (std::fabs(rm1) < eps && global_rm1 != 0.0) rm1 = global_rm1;
      if (std::fabs(yn)  < eps && global_y   != 0.0) yn  = global_y;
    }

    rg0 = std::max(rg0, eps);
    gd  = std::max(gd, eps);
    rgd = std::max(rgd, eps);
    Md  = std::max(Md, eps);
    rmd = std::max(rmd, eps);
    rm0 = std::max(rm0, eps);

    g(i) = std::log(rg0) - std::log(gd);
    m(i) = std::log(rm0) - std::log(Md);
    der_g(i) = rg1 / rg0;
    der_m(i) = rm1 / rm0;
    pm(i) = Md / rmd;
    og(i) = gd / rgd;
    if (!std::isfinite(pm(i)) || pm(i) < 0.005 || pm(i) > 0.995) pm(i) = (Md + 0.5) / (rmd + 1.0);
    if (!std::isfinite(og(i)) || og(i) < 0.005 || og(i) > 0.995) og(i) = (gd + 0.5) / (rgd + 1.0);

    pi_marg(i) = logistic_from_eta(g(i) - m(i));
    double yi = std::isfinite(y_eval(i)) ? y_eval(i) : 0.0;
    pi_cond(i) = std::max(logistic_from_eta(g(i) - gamma * yi), eps);

    mu1(i) = yn / Md;
    mu0(i) = rm1 / rm0;
    muhat(i) = pi_marg(i) * mu1(i) + (1.0 - pi_marg(i)) * mu0(i);
  }

  return Rcpp::List::create(
    Rcpp::Named("g") = g,
    Rcpp::Named("m") = m,
    Rcpp::Named("der_g") = der_g,
    Rcpp::Named("der_m") = der_m,
    Rcpp::Named("pm") = pm,
    Rcpp::Named("og") = og,
    Rcpp::Named("pi_marg") = pi_marg,
    Rcpp::Named("pi_cond") = pi_cond,
    Rcpp::Named("mu1") = mu1,
    Rcpp::Named("mu0") = mu0,
    Rcpp::Named("muhat") = muhat
  );
}

// Conditional ratio E[numerator | x1] / E[denominator | x1]. This is used for
// the Riesz weights xi(x1) and ag(x1). Supports multi-dimensional discrete or
// continuous x1.
// [[Rcpp::export]]
arma::vec ppml_cond_ratio_x1_cpp(const arma::mat& x1_eval,
                                 const arma::mat& x1_train,
                                 const arma::vec& numerator,
                                 const arma::vec& denominator,
                                 const arma::vec& h1,
                                 bool x1_discrete,
                                 double eps = 1e-8) {
  const arma::uword n_eval = x1_eval.n_rows;
  const arma::uword n_train = x1_train.n_rows;
  if (x1_eval.n_cols != x1_train.n_cols) Rcpp::stop("x1 column mismatch.");
  if (numerator.n_elem != n_train || denominator.n_elem != n_train) {
    Rcpp::stop("numerator/denominator length mismatch.");
  }

  GroupMap groups;
  if (x1_discrete) groups = build_group_map(x1_train);
  std::vector<arma::uword> all_idx = all_indices(n_train);

  double global_num = 0.0, global_den = 0.0;
  for (arma::uword j = 0; j < n_train; ++j) {
    global_num += numerator(j);
    global_den += denominator(j);
  }
  double global_ratio = safe_ratio(global_num, global_den, eps);

  arma::vec out(n_eval);
  for (arma::uword i = 0; i < n_eval; ++i) {
    const std::vector<arma::uword>* idx_ptr = &all_idx;
    bool fallback_group = false;
    if (x1_discrete) {
      GroupMap::const_iterator it = groups.find(row_key(x1_eval, i));
      if (it != groups.end() && !it->second.empty()) {
        idx_ptr = &(it->second);
      } else {
        fallback_group = true;
      }
    }

    double num = 0.0, den = 0.0;
    const std::vector<arma::uword>& idx = *idx_ptr;
    for (std::vector<arma::uword>::const_iterator it = idx.begin(); it != idx.end(); ++it) {
      arma::uword j = *it;
      double k1 = 1.0;
      if (!x1_discrete) k1 = gaussian_product_kernel(x1_eval, i, x1_train, j, h1);
      if (k1 <= 0.0) continue;
      num += numerator(j) * k1;
      den += denominator(j) * k1;
    }
    if (fallback_group || !std::isfinite(den) || den < eps) {
      out(i) = global_ratio;
    } else {
      out(i) = num / den;
    }
  }
  return out;
}
