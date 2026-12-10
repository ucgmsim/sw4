#include "AttenuationMinimax.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>

#include "Highs.h"

using std::vector;

AttenuationMinimax::AttenuationMinimax(const vector<double>& om)
    : m_om(om), m_highs(new Highs()), m_basis(new HighsBasis()) {
  // The LPs have n+1 rows and 2K+1 columns (K = 200, n <= 8): serial primal
  // simplex (the fastest here), no presolve. A single thread keeps every solve
  // deterministic.
  m_highs->setOptionValue("output_flag", false);
  m_highs->setOptionValue("threads", 1);
  m_highs->setOptionValue("presolve", "off");
  m_highs->setOptionValue("solver", "simplex");
  m_highs->setOptionValue("simplex_strategy", 4);
  m_highs->setOptionValue("parallel", "off");
}

AttenuationMinimax::~AttenuationMinimax() = default;

double AttenuationMinimax::max_error(const vector<double>& omnu,
                                     const double* qt, const double* w) const {
  const int n = omnu.size(), nk = m_om.size();
  double e = 0;
  for (int k = 0; k < nk; k++) {
    double re = 1, im = 0;
    for (int nu = 0; nu < n; nu++) {
      double d = omnu[nu] * omnu[nu] + m_om[k] * m_om[k];
      re -= w[nu] * omnu[nu] * omnu[nu] / d;
      im += w[nu] * omnu[nu] * m_om[k] / d;
    }
    if (!(im > 0)) return std::numeric_limits<double>::infinity();
    e = std::max(e, std::fabs(re / (qt[k] * im) - 1));
  }
  return e;
}

double AttenuationMinimax::weights(const vector<double>& omnu, const double* qt,
                                   const double* lower, double* w) {
  // With R_k = Re M(om_k) and I_k = Im M(om_k), both affine in w, and
  // D_k = qt_k I_k > 0, E(w) = max over k and s = +-1 of N_ks(w)/D_k(w) with
  // N_ks = s (R_k - D_k). Each iteration of the Dinkelbach-type algorithm
  // (Crouzeix, Ferland and Schaible, 1985) solves, for the current e = E(w_j)
  // and c_k = D_k(w_j),
  //   min t  subject to  N_ks(w) - e D_k(w) <= t c_k,  w >= lower,
  //                      sum(w) <= 1,
  // a linear program in (w, t). Its optimum t is < 0 exactly when some w
  // beats e, and its w gives the next iterate; the iteration stops at t = 0.
  const int n = omnu.size(), nk = m_om.size();
  vector<double> a(nk * n), b(nk * n), l(n, 0.0);
  if (lower)
    for (int nu = 0; nu < n; nu++) l[nu] = lower[nu];
  double suml = std::accumulate(l.begin(), l.end(), 0.0);
  // the weights above lower, w = l + s*v, are scaled by s so that unit v
  // gives Q of about the target: the LP columns are then O(1)
  double sb = 0;
  for (int k = 0; k < nk; k++)
    for (int nu = 0; nu < n; nu++) {
      double d = omnu[nu] * omnu[nu] + m_om[k] * m_om[k];
      a[k * n + nu] = omnu[nu] * omnu[nu] / d;
      b[k * n + nu] = omnu[nu] * m_om[k] / d;
      sb += qt[k] * b[k * n + nu];
    }
  double s = nk / sb;
  if (suml + n * s > 0.5) s = std::max(0.5 - suml, 0.0) / n;
  if (!(s > 0)) s = 1e-3;
  bool from_prev = m_warm && (int)m_wprev.size() == n;
  for (int nu = 0; nu < n; nu++) {
    w[nu] = l[nu] + s;
    from_prev = from_prev && m_wprev[nu] >= l[nu];
  }
  // in place(), start from the previous fit (frequencies change little)
  if (from_prev && max_error(omnu, qt, m_wprev.data()) < max_error(omnu, qt, w))
    std::copy(m_wprev.begin(), m_wprev.end(), w);
  double e = max_error(omnu, qt, w);

  vector<double> rl(nk), il(nk);  // R and I of the lower bounds
  for (int k = 0; k < nk; k++) {
    rl[k] = 1;
    il[k] = 0;
    for (int nu = 0; nu < n; nu++) {
      rl[k] -= a[k * n + nu] * l[nu];
      il[k] += b[k * n + nu] * l[nu];
    }
  }

  // The LP is solved in its dual form, which has n+1 rows and a column per
  // constraint of the LP above: the simplex basis then has n+1 rows instead of
  // 2K+1. With w = l + s*v and A_i, c_i, h_i the rows A_i v - c_i t <= h_i of
  // the LP (the sum row has c = 0), the dual is
  //   min h.y  subject to  c.y = 1,  A^T y >= 0,  y >= 0,
  // and v_nu and -t are the duals of its rows nu+1 and 0 (HiGHS sign
  // convention for a minimisation).
  const int ncol = 2 * nk + 1;
  HighsLp lp;
  lp.num_col_ = ncol;
  lp.num_row_ = n + 1;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_.resize(ncol);
  lp.col_lower_.assign(ncol, 0.0);
  lp.col_upper_.assign(ncol, kHighsInf);
  lp.row_lower_.assign(n + 1, 0.0);
  lp.row_lower_[0] = 1;
  lp.row_upper_.assign(n + 1, kHighsInf);
  lp.row_upper_[0] = 1;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = ncol;
  lp.a_matrix_.num_row_ = n + 1;
  lp.a_matrix_.start_.resize(ncol + 1);
  lp.a_matrix_.index_.resize((n + 1) * ncol - 1);
  lp.a_matrix_.value_.resize((n + 1) * ncol - 1);
  for (int i = 0; i < 2 * nk; i++) {
    lp.a_matrix_.start_[i] = i * (n + 1);
    for (int j = 0; j <= n; j++) lp.a_matrix_.index_[i * (n + 1) + j] = j;
  }
  // the sum row: no t, so no entry in row 0
  lp.a_matrix_.start_[2 * nk] = 2 * nk * (n + 1);
  lp.a_matrix_.start_[ncol] = (n + 1) * ncol - 1;
  for (int nu = 0; nu < n; nu++) {
    lp.a_matrix_.index_[2 * nk * (n + 1) + nu] = nu + 1;
    lp.a_matrix_.value_[2 * nk * (n + 1) + nu] = 1;
  }
  lp.col_cost_[2 * nk] = std::max(1 - suml, 0.0) / s;

  bool warm = m_warm && m_basis->valid;
  vector<double> wn(n), v(n);
  for (int it = 0; it < 50; it++) {
    double* val = &lp.a_matrix_.value_[0];
    for (int k = 0; k < nk; k++) {
      double ik = 0;
      for (int nu = 0; nu < n; nu++) ik += b[k * n + nu] * w[nu];
      double ck = qt[k] * ik;
      for (int sg = 0; sg < 2; sg++) {
        double sign = sg == 0 ? 1 : -1;
        int col = 2 * k + sg;
        val[col * (n + 1)] = ck;
        for (int nu = 0; nu < n; nu++)
          val[col * (n + 1) + nu + 1] =
              s * (-sign * (a[k * n + nu] + qt[k] * b[k * n + nu]) -
                   e * qt[k] * b[k * n + nu]);
        lp.col_cost_[col] =
            -sign * (rl[k] - qt[k] * il[k]) + e * qt[k] * il[k];
      }
    }
    m_highs->passModel(lp);
    if (warm) m_highs->setBasis(*m_basis);
    if (m_highs->run() != HighsStatus::kOk ||
        m_highs->getModelStatus() != HighsModelStatus::kOptimal) {
      m_basis->valid = false;
      if (it == 0) return -1;
      break;
    }
    *m_basis = m_highs->getBasis();
    warm = m_basis->valid;
    const vector<double>& y = m_highs->getSolution().row_dual;
    for (int nu = 0; nu < n; nu++) v[nu] = std::max(y[nu + 1], 0.0);
    // t of this v: the largest scaled constraint value of the LP
    double t = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < 2 * nk; i++) {
      double ai = 0;
      for (int nu = 0; nu < n; nu++) ai += val[i * (n + 1) + nu + 1] * v[nu];
      t = std::max(t, (ai - lp.col_cost_[i]) / val[i * (n + 1)]);
    }
    if (t >= -1e-10) break;
    for (int nu = 0; nu < n; nu++) wn[nu] = l[nu] + s * v[nu];
    double en = max_error(omnu, qt, wn.data());
    if (!(en < e)) break;
    std::copy(wn.begin(), wn.end(), w);
    bool done = e - en < 1e-10 * e;
    e = en;
    if (done) break;
  }
  if (m_warm) m_wprev.assign(w, w + n);
  return e;
}

namespace {
// Nelder-Mead minimisation of f from x (reflection 1, expansion 2,
// contraction and shrink 1/2), with an initial simplex of edge step along
// each axis. Stops after maxit iterations or when the simplex has collapsed
// to within xtol in x and ftol in f. x returns the best vertex.
double nelder_mead(const std::function<double(const vector<double>&)>& f,
                   vector<double>& x, double step, double xtol, double ftol,
                   int maxit) {
  const int n = x.size();
  vector<vector<double>> p(n + 1, x);
  vector<double> fp(n + 1);
  for (int i = 0; i < n; i++) p[i + 1][i] += step;
  for (int i = 0; i <= n; i++) fp[i] = f(p[i]);
  vector<int> o(n + 1);
  vector<double> c(n), xr(n), xe(n), xc(n);
  auto at = [&](const vector<double>& from, double t, vector<double>& out) {
    for (int j = 0; j < n; j++) out[j] = c[j] + t * (from[j] - c[j]);
  };
  for (int it = 0; it < maxit; it++) {
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(),
                     [&](int i, int j) { return fp[i] < fp[j]; });
    double size = 0;
    for (int i = 1; i <= n; i++)
      for (int j = 0; j < n; j++)
        size = std::max(size, std::fabs(p[o[i]][j] - p[o[0]][j]));
    if (size <= xtol && fp[o[n]] - fp[o[0]] <= ftol) break;
    const int hi = o[n];
    std::fill(c.begin(), c.end(), 0.0);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) c[j] += p[o[i]][j] / n;
    at(p[hi], -1, xr);
    double fr = f(xr);
    if (fr < fp[o[0]]) {
      at(p[hi], -2, xe);
      double fe = f(xe);
      if (fe < fr) {
        p[hi] = xe;
        fp[hi] = fe;
      } else {
        p[hi] = xr;
        fp[hi] = fr;
      }
    } else if (fr < fp[o[n - 1]]) {
      p[hi] = xr;
      fp[hi] = fr;
    } else {
      bool outside = fr < fp[hi];
      at(outside ? xr : p[hi], 0.5, xc);
      double fc = f(xc);
      if (fc < (outside ? fr : fp[hi])) {
        p[hi] = xc;
        fp[hi] = fc;
      } else {
        for (int i = 1; i <= n; i++) {
          for (int j = 0; j < n; j++)
            p[o[i]][j] = p[o[0]][j] + 0.5 * (p[o[i]][j] - p[o[0]][j]);
          fp[o[i]] = f(p[o[i]]);
        }
      }
    }
  }
  int best = std::min_element(fp.begin(), fp.end()) - fp.begin();
  x = p[best];
  return fp[best];
}
}  // namespace

double AttenuationMinimax::place(vector<double>& omnu, double omlo,
                                 double omhi, const double* qt, int& nevals) {
  const int n = omnu.size();
  const double lo = log(omlo), hi = log(omhi);
  vector<double> w(n), om(n);
  nevals = 0;
  m_warm = true;
  m_wprev.clear();
  m_basis->valid = false;
  // E of the weight fit at relaxation frequencies exp(x), x clipped to
  // [lo, hi], plus the distance clipped off, which steers the simplex back
  auto f = [&](const vector<double>& x) {
    double pen = 0;
    for (int i = 0; i < n; i++) {
      double xc = std::min(std::max(x[i], lo), hi);
      pen += std::fabs(x[i] - xc);
      om[i] = exp(xc);
    }
    nevals++;
    double e = weights(om, qt, NULL, w.data());
    return (e < 0 ? 1e30 : e) + pen;
  };
  // deterministic starts: the given placement, then geometric spacing over
  // [omlo, omhi] and over the band pulled in at both ends
  auto geometric = [&](double a, double b) {
    vector<double> x(n);
    for (int i = 0; i < n; i++)
      x[i] = n == 1 ? 0.5 * (log(a) + log(b))
                    : log(a) + (log(b) - log(a)) * i / (n - 1.0);
    return x;
  };
  vector<vector<double>> starts;
  vector<double> x0(n);
  for (int i = 0; i < n; i++) x0[i] = log(omnu[i]);
  starts.push_back(x0);
  starts.push_back(geometric(omlo, omhi));
  starts.push_back(geometric(omlo * pow(omhi / omlo, 0.1),
                             omhi * pow(omlo / omhi, 0.1)));
  double ebest = std::numeric_limits<double>::infinity();
  vector<double> xbest;
  for (auto& x : starts) {
    // restart from the result until it stops improving: Nelder-Mead can
    // stall on a collapsed simplex
    double e = f(x);
    for (int r = 0; r < 6; r++) {
      double en = nelder_mead(f, x, r == 0 ? 0.4 : 0.1, 1e-4, 1e-7, 400 * n);
      bool done = e - en < 1e-5;
      e = en;
      if (done) break;
    }
    if (e < ebest) {
      ebest = e;
      xbest = x;
    }
  }
  for (int i = 0; i < n; i++)
    omnu[i] = exp(std::min(std::max(xbest[i], lo), hi));
  std::sort(omnu.begin(), omnu.end());
  m_warm = false;
  return weights(omnu, qt, NULL, w.data());
}
