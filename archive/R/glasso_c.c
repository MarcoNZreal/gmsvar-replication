/* Block coordinate descent for the graphical lasso (Friedman, Hastie & Tibshirani 2008), entry-wise penalties. */
#include <math.h>
#include <stdlib.h>
void glasso_bcd(int *pp, double *S, double *Lam, double *W, double *B, int *maxit, double *tol,
                int *cdmax, double *cdtol, double *scale, int *iters)
{
  int p = *pp, q = p - 1, it, j, a, b, c, cd;
  double *w12 = (double *) malloc(q * sizeof(double));
  for (it = 0; it < *maxit; it++) {
    double change = 0.0;
    for (j = 0; j < p; j++) {
      double *beta = B + (size_t) j * q;
      for (cd = 0; cd < *cdmax; cd++) {
        double delta = 0.0;
        for (a = 0; a < q; a++) {
          int ia = a < j ? a : a + 1; double r = S[ia + (size_t) j * p], wa = W[ia + (size_t) ia * p];
          for (b = 0; b < q; b++) { int ib = b < j ? b : b + 1; r -= W[ia + (size_t) ib * p] * beta[b]; }
          r += wa * beta[a];
          double lam = Lam[ia + (size_t) j * p], bn = (r > lam) ? (r - lam) / wa : (r < -lam ? (r + lam) / wa : 0.0);
          double d = fabs(bn - beta[a]); if (d > delta) delta = d; beta[a] = bn;
        }
        if (delta < *cdtol) break;
      }
      for (a = 0; a < q; a++) {
        int ia = a < j ? a : a + 1; double v = 0.0;
        for (b = 0; b < q; b++) { int ib = b < j ? b : b + 1; v += W[ia + (size_t) ib * p] * beta[b]; }
        w12[a] = v;
      }
      for (a = 0; a < q; a++) {
        int ia = a < j ? a : a + 1;
        double old = W[ia + (size_t) j * p]; change += fabs(w12[a] - old) * 2.0;
        W[ia + (size_t) j * p] = w12[a]; W[j + (size_t) ia * p] = w12[a];
      }
    }
    if (change / ((double) p * (double) p) < *tol * (*scale)) { it++; break; }
  }
  *iters = it; free(w12); (void) c;
}

/* Coordinate descent for  min 0.5 b'S b - b's + sum_i lam_i |b_i|  (warm start in beta). */
void lasso_cd(int *qq, double *S, double *s, double *lam, double *beta, int *maxit, double *tol)
{
  int q = *qq, it, a, b;
  for (it = 0; it < *maxit; it++) {
    double delta = 0.0;
    for (a = 0; a < q; a++) {
      double r = s[a] + S[a + (size_t) a * q] * beta[a];
      for (b = 0; b < q; b++) r -= S[a + (size_t) b * q] * beta[b];
      double bn = (r > lam[a]) ? (r - lam[a]) / S[a + (size_t) a * q] : (r < -lam[a] ? (r + lam[a]) / S[a + (size_t) a * q] : 0.0);
      double d = fabs(bn - beta[a]); if (d > delta) delta = d; beta[a] = bn;
    }
    if (delta < *tol) break;
  }
}
