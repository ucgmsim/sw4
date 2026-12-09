#ifndef SW4_ATTENUATIONMINIMAX_H
#define SW4_ATTENUATIONMINIMAX_H

#include <memory>
#include <vector>

class Highs;
struct HighsBasis;

// Minimax fit of the n standard linear solids (SLS) of the viscoelastic model
// to a frequency-dependent target Q(omega), used when attenuation gamma > 0.
//
// The SLS model has M(omega)/M_U = 1 - sum_nu w_nu omega_nu/(omega_nu + i
// omega) and Q = Re M/Im M. Over a grid of fit frequencies om_k the fit
// minimises the largest relative error
//     E = max_k |Q(om_k)/qt_k - 1|,
// where qt_k is the target Q at om_k.
//
// weights(): the SLS weights for fixed relaxation frequencies. Re M and Im M are
// linear in w, so E is a generalized linear-fractional function of w and the
// minimax problem is quasi-convex. It is solved exactly with the
// Dinkelbach-type algorithm of Crouzeix, Ferland and Schaible (1985), one small
// linear program (HiGHS) per iteration; it converges in a handful of them.
//
// place(): the relaxation frequencies as well, by Nelder-Mead on their
// logarithms with deterministic restarts, so the result is reproducible.
class AttenuationMinimax {
 public:
  // om: the fit grid, angular frequencies
  explicit AttenuationMinimax(const std::vector<double>& om);
  ~AttenuationMinimax();
  AttenuationMinimax(const AttenuationMinimax&) = delete;
  AttenuationMinimax& operator=(const AttenuationMinimax&) = delete;

  // Weights w[0..n-1] >= lower[nu] (all >= 0 if lower is NULL) with sum(w) <=
  // 1 that minimise E for relaxation frequencies omnu[0..n-1] and target qt[k]
  // on the fit grid. Returns E, or -1 if the LP solver failed.
  double weights(const std::vector<double>& omnu, const double* qt,
                 const double* lower, double* w);

  // Relaxation frequencies in [omlo, omhi] that minimise the E of weights()
  // for the target qt. omnu holds the starting placement (n values) on entry
  // and the optimised, increasing frequencies on return. Returns E; nevals
  // returns the number of weight fits.
  double place(std::vector<double>& omnu, double omlo, double omhi,
               const double* qt, int& nevals);

  // E of the SLS model with weights w at relaxation frequencies omnu
  double max_error(const std::vector<double>& omnu, const double* qt,
                   const double* w) const;

 private:
  std::vector<double> m_om;
  std::unique_ptr<Highs> m_highs;
  // place() warm-starts each weight fit from the previous one (its weights
  // and simplex basis); weights() called directly always starts cold, so a
  // fit depends only on its arguments
  bool m_warm = false;
  std::vector<double> m_wprev;
  std::unique_ptr<HighsBasis> m_basis;
};

#endif
