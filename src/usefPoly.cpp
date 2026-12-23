// =============================================================================
// usefPoly.cpp
//
// Exact mean and segregation variance of bi-parental crosses for ANY even
// ploidy m, with additive (a) and digenic dominance (d) marker effects,
// in the within-family orthogonal ("Orth") parameterization:
//
//   G = sum_j a_j x_j + d_j w_j ,  x_j = dosage (0..m),  w_j = x_j (m - x_j)
//
//   sigma2_G = a*' Sxx a*  +  d' Wd d
//            = (within-family additive)  +  (within-family dominance)
//
//   a*  = a + K d,  K = diag(m - X),  X = x_P1 + x_P2
//   Sxx = C1 + C2
//   Wd  = 4 C1 o C2 + R1 + R2
//   C_k = r o (m S_k - x_k x_k') / (4 (m - 1))   (gamete covariance of parent k)
//   R_k = Cov(e^2) within the gamete (only m >= 4)
//
// a*' x is the best linear predictor of G on the progeny dosages within the
// family, so Cov(a*' x, d'(w - K x)) = 0 (orthogonal split). The total equals
// a' Sxx a + 2 a' Sxw d + d' Sww d (Bonk et al. 2016 for m = 2; Wu et al. 2026
// Eq. 3-4 when d = 0 and m = 4).
// Assumptions: random bivalent pairing, no double reduction, Haldane map.
//
// Two numerical paths:
//   * "Markov" (map positions): r_ij = exp(-2 |pos_i - pos_j|) is a Markov
//     (semiseparable) kernel, so every quadratic form y' r y (and y' r^2 y)
//     is computed in O(p) by a forward recursion along the sorted map. The
//     cost per cross is O(m^2 p) instead of O(p^2).
//   * "Dense": a user supplied p_c x p_c matrix per chromosome (recombination
//     based on 'linkDes', or r o rho for unphased parents).
// Parallelised over crosses with OpenMP. No R API is called inside the
// parallel region.
// =============================================================================
#include <Rcpp.h>
#include <vector>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {

// homolog pairs and disjoint pairs of pairs
struct Pairs {
  std::vector<int> u, v;            // pair e = (u[e], v[e])
  std::vector<int> d1, d2;          // unordered disjoint pairs (e < f)
};

Pairs make_pairs(int m) {
  Pairs P;
  for (int i = 0; i < m; ++i)
    for (int j = i + 1; j < m; ++j) { P.u.push_back(i); P.v.push_back(j); }
  const int np = P.u.size();
  for (int e = 0; e < np; ++e)
    for (int f = e + 1; f < np; ++f)
      if (P.u[e] != P.u[f] && P.u[e] != P.v[f] && P.v[e] != P.u[f] && P.v[e] != P.v[f]) {
        P.d1.push_back(e); P.d2.push_back(f);
      }
  return P;
}

// y' r y, r_ij = prod of decay factors between i and j (Markov kernel).
// f[j] = exp(-lambda (pos_j - pos_{j-1})) for j > s (sorted map).
inline double qf_markov(const double* y, const double* f, int s, int e) {
  double tot = 0.0, acc = 0.0;
  for (int j = s; j < e; ++j) {
    if (j > s) acc = f[j] * (acc + y[j - 1]);
    tot += y[j] * (y[j] + 2.0 * acc);
  }
  return tot;
}

// y' M y with M n x n (column-major), y of length n
inline double qf_dense(const double* y, const double* M, int n) {
  double tot = 0.0;
  for (int j = 0; j < n; ++j) {
    const double yj = y[j];
    if (yj == 0.0) continue;
    const double* col = M + (std::size_t) j * n;
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += col[i] * y[i];
    tot += yj * s;
  }
  return tot;
}

// diagonal of R (within-gamete dominance) from the dosage only
// [k1 n + 3 k2 N - k1^2 n^2] / 16 with k1 = 1/(m-1), k2 = 1/((m-1)(m-3)),
// written with an integer numerator so that it is exactly 0 when it should be
// (e.g. simplex and triplex loci in tetraploids; sqrt() would amplify roundoff).
inline double r_diag(double x, double m) {
  if (m < 4) return 0.0;
  const double n = x * (m - x);
  const double nd = n * (x - 1.0) * (m - x - 1.0);   // ordered disjoint het pairs
  const double num = (m - 1.0) * (m - 3.0) * n + 3.0 * (m - 1.0) * nd - (m - 3.0) * n * n;
  const double val = num / (16.0 * (m - 1.0) * (m - 1.0) * (m - 3.0));
  return val > 1e-14 ? val : 0.0;
}

std::vector<double> to_std(const NumericVector& v) { return std::vector<double>(v.begin(), v.end()); }

} // namespace

// -----------------------------------------------------------------------------
// Exact family mean, in the AlphaSimR / SimpleMating scaled coding:
//   G = sum_j addEff_j (x_j - m/2)(2/m) + domEff_j x_j (m - x_j) (2/m)^2
// E[x] = X/2,  E[w] = m X/2 - X^2/4 - (C1_jj + C2_jj)
// (for m = 2 identical to getTGVcpp).
// Dos: nPar x p dosages; EffA, EffD: p x t. Returns nCross x t.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
NumericMatrix crossMeanPolyCpp(NumericMatrix Dos, NumericMatrix EffA, NumericMatrix EffD,
                               IntegerVector P1, IntegerVector P2, int ploidy) {
  const int nC = P1.size(), p = Dos.ncol(), nt = EffA.ncol();
  const double m = ploidy, cst = 1.0 / (4.0 * (m - 1.0)), sc = 4.0 / (m * m);
  NumericMatrix out(nC, nt);
  for (int k = 0; k < nC; ++k) {
    const int i1 = P1[k] - 1, i2 = P2[k] - 1;
    for (int j = 0; j < p; ++j) {
      const double x1 = Dos(i1, j), x2 = Dos(i2, j), X = x1 + x2;
      const double vx = (x1 * (m - x1) + x2 * (m - x2)) * cst;
      const double ew = m * X / 2.0 - X * X / 4.0 - vx;
      const double xa = X / m - 1.0, xd = sc * ew;
      for (int t = 0; t < nt; ++t) out(k, t) += EffA(j, t) * xa + EffD(j, t) * xd;
    }
  }
  return out;
}

// -----------------------------------------------------------------------------
// Segregation variance of many crosses (orthogonal split), any even ploidy.
//   Geno   : phased -> (nPar * m) x p haplotypes (parent k in rows k*m ... k*m+m-1)
//            unphased -> nPar x p dosages
//   P1, P2 : 1-based parent indices
//   chrStart, chrEnd : 0-based [start, end) of each chromosome (markers sorted)
//   pos    : map position in Morgan (sorted within chromosome; Markov path)
//   a, d   : effects in the (x, w) coding
//   rDense : empty list -> Markov path (phased) or no-LD diagonal (unphased);
//            otherwise one n_c x n_c matrix per chromosome (r, or r o rho for
//            unphased parents)
// Returns Var_A (a*' Sxx a*), Var_D (d' Wd d) and Var_A_only (a' Sxx a).
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List crossVarPolyCpp(NumericMatrix Geno, int ploidy, bool phased,
                     IntegerVector P1, IntegerVector P2,
                     IntegerVector chrStart, IntegerVector chrEnd,
                     NumericVector pos, NumericVector a, NumericVector d,
                     List rDense, int n_threads = 1) {
  const int m = ploidy, p = Geno.ncol(), nC = P1.size(), nChr = chrStart.size();
  const int nPar = phased ? Geno.nrow() / m : Geno.nrow();
  if (phased && Geno.nrow() % m != 0) stop("nrow(Geno) must be a multiple of ploidy");
  if (a.size() != p || d.size() != p || pos.size() != p) stop("a, d and pos must have one value per marker");
  for (int k = 0; k < nC; ++k)
    if (P1[k] < 1 || P1[k] > nPar || P2[k] < 1 || P2[k] > nPar) stop("parent index out of range");

  const bool dense = rDense.size() > 0;
  if (dense && rDense.size() != nChr) stop("rDense must have one matrix per chromosome");
  const double mm = m, kappa = mm / (4.0 * (mm - 1.0));

  // ---- copy inputs to plain C++ containers (thread safe) --------------------
  std::vector<double> G(Geno.begin(), Geno.end());   // column-major nrow x p
  const int nrowG = Geno.nrow();
  std::vector<double> av = to_std(a), dv = to_std(d), pv = to_std(pos);
  std::vector<int> cs(chrStart.begin(), chrStart.end()), ce(chrEnd.begin(), chrEnd.end());

  std::vector<std::vector<double>> M(nChr), M2(nChr);
  if (dense) {
    for (int c = 0; c < nChr; ++c) {
      NumericMatrix Mc = rDense[c];
      const int n = ce[c] - cs[c];
      if (Mc.nrow() != n || Mc.ncol() != n) stop("rDense block has the wrong dimension");
      M[c].assign(Mc.begin(), Mc.end());
      M2[c].resize(M[c].size());
      for (std::size_t i = 0; i < M[c].size(); ++i) M2[c][i] = M[c][i] * M[c][i];
    }
  }
  // decay factors for the Markov path
  std::vector<double> f2(p, 0.0), f4(p, 0.0);
  if (!dense) {
    for (int c = 0; c < nChr; ++c)
      for (int j = cs[c] + 1; j < ce[c]; ++j) {
        const double dl = pv[j] - pv[j - 1];
        if (dl < 0) stop("positions must be sorted within chromosome");
        f2[j] = std::exp(-2.0 * dl); f4[j] = f2[j] * f2[j];
      }
  }

  // ---- per-parent quantities -------------------------------------------------
  std::vector<char> used(nPar, 0);
  for (int k = 0; k < nC; ++k) { used[P1[k] - 1] = 1; used[P2[k] - 1] = 1; }
  std::vector<double> X((std::size_t) nPar * p, 0.0), Cd((std::size_t) nPar * p, 0.0);
  std::vector<double> Vc;                              // phased: centred haplotypes
  std::vector<double> S, T;                            // unphased: sqrt(C_jj), sqrt(R_jj)
  std::vector<char> seg((std::size_t) nPar * nChr, 0); // parent segregates on chromosome
  std::vector<double> vR(nPar, 0.0);                   // d' R_k d
  if (phased) Vc.assign((std::size_t) nPar * m * p, 0.0);
  else { S.assign((std::size_t) nPar * p, 0.0); T.assign((std::size_t) nPar * p, 0.0); }
  const Pairs PS = make_pairs(m);
  const int np = PS.u.size();
  const double k1 = 1.0 / (mm - 1.0), k2 = (m >= 4) ? 1.0 / ((mm - 1.0) * (mm - 3.0)) : 0.0;

  int nth = 1;
#ifdef _OPENMP
  nth = n_threads > 0 ? n_threads : 1;
#endif
  (void) nth;
  (void) n_threads;

#pragma omp parallel num_threads(nth)
{
  std::vector<double> y(p), hd(np);
#pragma omp for schedule(dynamic)
  for (int k = 0; k < nPar; ++k) {
    if (!used[k]) continue;
    double* xk = &X[(std::size_t) k * p];
    double* ck = &Cd[(std::size_t) k * p];
    if (phased) {
      for (int j = 0; j < p; ++j) {
        double s = 0.0;
        for (int h = 0; h < m; ++h) s += G[(std::size_t) j * nrowG + k * m + h];
        xk[j] = s;
        ck[j] = s * (mm - s) / (4.0 * (mm - 1.0));
        for (int h = 0; h < m; ++h)
          Vc[((std::size_t) k * m + h) * p + j] = G[(std::size_t) j * nrowG + k * m + h] - s / mm;
      }
    } else {
      for (int j = 0; j < p; ++j) {
        const double s = G[(std::size_t) j * nrowG + k];
        xk[j] = s;
        ck[j] = s * (mm - s) / (4.0 * (mm - 1.0));
        if (ck[j] < 0) ck[j] = 0;
        S[(std::size_t) k * p + j] = std::sqrt(ck[j]);
        T[(std::size_t) k * p + j] = std::sqrt(r_diag(s, mm));
      }
    }
    for (int c = 0; c < nChr; ++c)
      for (int j = cs[c]; j < ce[c]; ++j) if (ck[j] > 1e-12) { seg[(std::size_t) k * nChr + c] = 1; break; }

    // ---- d' R_k d -----------------------------------------------------------
    double vr = 0.0;
    if (m >= 4) {
      for (int c = 0; c < nChr; ++c) {
        if (!seg[(std::size_t) k * nChr + c]) continue;
        const int s0 = cs[c], e0 = ce[c], n = e0 - s0;
        if (phased) {
          auto hap = [&](int h, int j) { return G[(std::size_t) j * nrowG + k * m + h]; };
          double sumhd = 0.0, t1 = 0.0, t2 = 0.0, t4 = 0.0;
          for (int e = 0; e < np; ++e) {
            double s = 0.0;
            for (int j = s0; j < e0; ++j) { const double dl = hap(PS.u[e], j) - hap(PS.v[e], j); s += dl * dl * dv[j]; }
            hd[e] = s; sumhd += s; t1 += s * s;
          }
          for (std::size_t q = 0; q < PS.d1.size(); ++q) {
            const int e = PS.d1[q], f = PS.d2[q];
            t2 += 2.0 * hd[e] * hd[f];
            for (int j = s0; j < e0; ++j)
              y[j] = dv[j] * (hap(PS.u[e], j) - hap(PS.v[e], j)) * (hap(PS.u[f], j) - hap(PS.v[f], j));
            t4 += dense ? qf_dense(&y[s0], M2[c].data(), n) : qf_markov(y.data(), f4.data(), s0, e0);
          }
          const double es = k1 / 4.0 * sumhd;
          vr += k1 / 16.0 * t1 + k2 / 16.0 * t2 - es * es + 4.0 * k2 / 16.0 * t4;
        } else if (dense) {
          for (int j = s0; j < e0; ++j) y[j] = dv[j] * T[(std::size_t) k * p + j];
          vr += qf_dense(&y[s0], M2[c].data(), n);
        } else {
          for (int j = s0; j < e0; ++j) { const double t = T[(std::size_t) k * p + j]; vr += dv[j] * dv[j] * t * t; }
        }
      }
    }
    vR[k] = vr;
  }
}

  // ---- crosses -----------------------------------------------------------------
  std::vector<double> outA(nC, 0.0), outD(nC, 0.0), outA0(nC, 0.0);

#pragma omp parallel num_threads(nth)
{
  std::vector<double> A(p), y(p), y0(p);
  std::vector<int> idx;
  idx.reserve(p);
#pragma omp for schedule(dynamic)
  for (int q = 0; q < nC; ++q) {
    const int i1 = P1[q] - 1, i2 = P2[q] - 1;
    const double* x1 = &X[(std::size_t) i1 * p];
    const double* x2 = &X[(std::size_t) i2 * p];
    const double* c1 = &Cd[(std::size_t) i1 * p];
    const double* c2 = &Cd[(std::size_t) i2 * p];
    double vA = 0.0, vA0 = 0.0, vD = 0.0;
    for (int c = 0; c < nChr; ++c) {
      const bool sg1 = seg[(std::size_t) i1 * nChr + c], sg2 = seg[(std::size_t) i2 * nChr + c];
      if (!sg1 && !sg2) continue;
      const int s0 = cs[c], e0 = ce[c], n = e0 - s0;
      for (int j = s0; j < e0; ++j) A[j] = av[j] + (mm - x1[j] - x2[j]) * dv[j];

      if (phased && !dense) {                                  // ---- Markov path
        const int par[2] = {i1, i2};
        const bool sgk[2] = {sg1, sg2};
        for (int t = 0; t < 2; ++t) {
          if (!sgk[t]) continue;
          for (int h = 0; h < m; ++h) {
            const double* vc = &Vc[((std::size_t) par[t] * m + h) * p];
            for (int j = s0; j < e0; ++j) { y[j] = A[j] * vc[j]; y0[j] = av[j] * vc[j]; }
            vA  += kappa * qf_markov(y.data(),  f2.data(), s0, e0);
            vA0 += kappa * qf_markov(y0.data(), f2.data(), s0, e0);
          }
        }
        if (sg1 && sg2) {
          for (int h = 0; h < m; ++h) {
            const double* v1 = &Vc[((std::size_t) i1 * m + h) * p];
            for (int g = 0; g < m; ++g) {
              const double* v2 = &Vc[((std::size_t) i2 * m + g) * p];
              for (int j = s0; j < e0; ++j) y[j] = dv[j] * v1[j] * v2[j];
              vD += 4.0 * kappa * kappa * qf_markov(y.data(), f4.data(), s0, e0);
            }
          }
        }
      } else if (phased && dense) {                            // ---- dense phased
        const double* Mc = M[c].data();
        idx.clear();
        for (int j = s0; j < e0; ++j) if (c1[j] + c2[j] > 1e-12) idx.push_back(j);
        const int ns = idx.size();
        for (int b = 0; b < ns; ++b) {
          const int j = idx[b], jj = j - s0;
          for (int q2 = 0; q2 <= b; ++q2) {
            const int i = idx[q2], ii = i - s0;
            const double r = Mc[(std::size_t) jj * n + ii];
            if (r == 0.0) continue;
            double g1 = 0.0, g2 = 0.0;
            if (sg1) for (int h = 0; h < m; ++h) {
              const double* vc = &Vc[((std::size_t) i1 * m + h) * p]; g1 += vc[i] * vc[j]; }
            if (sg2) for (int h = 0; h < m; ++h) {
              const double* vc = &Vc[((std::size_t) i2 * m + h) * p]; g2 += vc[i] * vc[j]; }
            const double C1 = kappa * r * g1, C2 = kappa * r * g2, w = (i == j) ? 1.0 : 2.0;
            vA  += w * A[i] * A[j] * (C1 + C2);
            vA0 += w * av[i] * av[j] * (C1 + C2);
            vD  += w * 4.0 * dv[i] * dv[j] * C1 * C2;
          }
        }
      } else if (!phased && dense) {                           // ---- unphased + LD
        const double* Mc = M[c].data();
        const double* s1 = &S[(std::size_t) i1 * p];
        const double* s2 = &S[(std::size_t) i2 * p];
        idx.clear();
        for (int j = s0; j < e0; ++j) if (s1[j] + s2[j] > 1e-12) idx.push_back(j);
        const int ns = idx.size();
        for (int b = 0; b < ns; ++b) {
          const int j = idx[b], jj = j - s0;
          const double* col = Mc + (std::size_t) jj * n - s0;
          const double u1 = A[j] * s1[j], u2 = A[j] * s2[j];
          const double z1 = av[j] * s1[j], z2 = av[j] * s2[j];
          const double t12 = dv[j] * s1[j] * s2[j];
          double sA = 0.0, sA0 = 0.0, sD = 0.0;
          for (int q2 = 0; q2 < b; ++q2) {
            const int i = idx[q2];
            const double r = col[i];
            sA  += r * (u1 * A[i] * s1[i] + u2 * A[i] * s2[i]);
            sA0 += r * (z1 * av[i] * s1[i] + z2 * av[i] * s2[i]);
            sD  += r * r * t12 * dv[i] * s1[i] * s2[i];
          }
          const double rjj = col[j];
          vA  += 2.0 * sA  + rjj * (u1 * u1 + u2 * u2);
          vA0 += 2.0 * sA0 + rjj * (z1 * z1 + z2 * z2);
          vD  += 4.0 * (2.0 * sD + rjj * rjj * t12 * t12);
        }
      } else {                                                 // ---- unphased, no LD
        for (int j = s0; j < e0; ++j) {
          vA  += A[j] * A[j] * (c1[j] + c2[j]);
          vA0 += av[j] * av[j] * (c1[j] + c2[j]);
          vD  += 4.0 * dv[j] * dv[j] * c1[j] * c2[j];
        }
      }
    }
    outA[q] = vA; outA0[q] = vA0; outD[q] = vD + vR[i1] + vR[i2];
  }
}

  return List::create(_["Var_A"] = NumericVector(outA.begin(), outA.end()),
                      _["Var_D"] = NumericVector(outD.begin(), outD.end()),
                      _["Var_A_only"] = NumericVector(outA0.begin(), outA0.end()));
}

// -----------------------------------------------------------------------------
// Dense gamete moments of the two parents of one cross on one chromosome.
//   H1, H2 : m x n phased haplotypes;  r : n x n matrix of (1 - 2c)
// Returns C1, C2 (gamete covariances) and R1, R2 (within-gamete dominance).
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List crossMomentsCpp(NumericMatrix H1, NumericMatrix H2, NumericMatrix r) {
  const int m = H1.nrow(), n = H1.ncol();
  if (H2.nrow() != m || H2.ncol() != n || r.nrow() != n || r.ncol() != n)
    stop("H1, H2 and r have incompatible dimensions");
  const double mm = m, kappa = mm / (4.0 * (mm - 1.0));
  const Pairs PS = make_pairs(m);
  const int np = PS.u.size();
  const double k1 = 1.0 / (mm - 1.0), k2 = (m >= 4) ? 1.0 / ((mm - 1.0) * (mm - 3.0)) : 0.0;

  auto moments = [&](const NumericMatrix& H, NumericMatrix& C, NumericMatrix& R) {
    std::vector<double> x(n, 0.0);
    for (int j = 0; j < n; ++j) for (int h = 0; h < m; ++h) x[j] += H(h, j);
    for (int j = 0; j < n; ++j)
      for (int i = 0; i <= j; ++i) {
        double g = 0.0;
        for (int h = 0; h < m; ++h) g += (H(h, i) - x[i] / mm) * (H(h, j) - x[j] / mm);
        C(i, j) = C(j, i) = kappa * r(i, j) * g;
      }
    if (m < 4) return;
    std::vector<double> es(n, 0.0);
    for (int e = 0; e < np; ++e)
      for (int j = 0; j < n; ++j) { const double dl = H(PS.u[e], j) - H(PS.v[e], j); es[j] += dl * dl; }
    for (int j = 0; j < n; ++j) es[j] *= k1 / 4.0;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i <= j; ++i) {
        double s1 = 0.0, s2 = 0.0, s3 = 0.0;
        for (int e = 0; e < np; ++e) {
          const double ai = H(PS.u[e], i) - H(PS.v[e], i), aj = H(PS.u[e], j) - H(PS.v[e], j);
          s1 += ai * ai * aj * aj;
        }
        for (std::size_t q = 0; q < PS.d1.size(); ++q) {
          const int e = PS.d1[q], f = PS.d2[q];
          const double ei = H(PS.u[e], i) - H(PS.v[e], i), ej = H(PS.u[e], j) - H(PS.v[e], j);
          const double fi = H(PS.u[f], i) - H(PS.v[f], i), fj = H(PS.u[f], j) - H(PS.v[f], j);
          s2 += ei * ei * fj * fj + fi * fi * ej * ej;     // ordered (e,f) and (f,e)
          s3 += 2.0 * ei * fi * ej * fj;
        }
        const double ess = (k1 * s1 + k2 * s2) / 16.0;
        const double val = ess - es[i] * es[j] + 2.0 * r(i, j) * r(i, j) * k2 * s3 / 16.0;
        R(i, j) = R(j, i) = val;
      }
  };
  NumericMatrix C1(n, n), C2(n, n), R1(n, n), R2(n, n);
  moments(H1, C1, R1);
  moments(H2, C2, R2);
  return List::create(_["C1"] = C1, _["C2"] = C2, _["R1"] = R1, _["R2"] = R2);
}
