/* shells.c -- lobe statistics of Phi(x) = prod_{h>=0} sinc(pi x / 2^h) on dyadic shells.
 *
 * Notation:  E_kappa(x) = x^{-kappa} exp(-(log x)^2 / (2 log 2)),   N_q(x) = |Phi(x)| / E_{kappa_q}(x),
 * with kappa_0 = 3/2 + log2(pi), kappa_1 = 2.748070014871332674... (from rho_1 = 0.661322602060565615...),
 * kappa_2 = log2(2 pi), kappa_inf = 3/2 + log2(pi/sqrt 3).
 *
 * For the shell [2^k, 2^{k+1}) (the paper's shell index is n = k + 1) and every unit cell
 * (m, m+1) in it the program computes
 *   - the lobe maximiser xi_m of |Phi| and the lobe height M_m = |Phi(xi_m)|,
 *   - the cell suprema of N_1 and N_2 (each is strictly log-concave on the cell),
 *   - 24-point Gauss-Legendre values of the cell integrals of N_1 and N_2^2,
 *   - the samples of N_1 and N_2 at m + 1/2 and m + 1/4,
 * each maximisation by safeguarded Newton iteration on the strictly decreasing logarithmic
 * derivative.  It prints the shell aggregates quoted in Section 8 of the paper:
 *
 *   A1   = 2^{-k} int N_1                          ->  A_1                  (earlier account)
 *   A2sq = 2^{-k} int N_2^2                        ->  A_2^2                (earlier account)
 *   R1   = sum sup_cell N_1   / int N_1            ->  R_1                  (Theorem 4.1)
 *   R2   = sum sup_cell N_2^2 / int N_2^2          ->  R_2                  (Theorem 4.1, Proposition 4.3)
 *   s1h  = sum N_1(m+1/2)   / int N_1              ->  p_1(1/2)             (Theorem 3.1, Corollary 3.2)
 *   s1q  = sum N_1(m+1/4)   / int N_1              ->  p_1(1/4)
 *   s2h  = sum N_2(m+1/2)^2 / int N_2^2            ->  2
 *   s2q  = sum N_2(m+1/4)^2 / int N_2^2            ->  1
 *   mean, var of log(M_m / E_{kappa_0}(m)) over the shell                    (Theorems 5.2, 5.4)
 *   meanP = unweighted shell mean of P_m = M_m / int_m^{m+1} |Phi|           (Remark 4.4)
 *   supN = sup over the shell of N_inf(x) = |Phi(x)| / E_{kappa_inf}(x), with its location
 *                                                                            (Theorems 7.6 - 7.8)
 *
 * Double precision throughout.  The output is numerical evidence, not an interval enclosure.
 *
 * build:  gcc -O3 -march=native -fopenmp -o shells shells.c -lm
 * usage:  ./shells kmin kmax
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static const double PI = 3.14159265358979323846264338327950288;
#define NG 24
static double gx[NG], gw[NG];

static void gauss_legendre(void) {
    for (int i = 0; i < NG; i++) {
        double z = cos(PI * (i + 0.75) / (NG + 0.5)), pp = 0, z1;
        do {
            double p1 = 1, p2 = 0;
            for (int j = 1; j <= NG; j++) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = NG * (z * p1 - p2) / (z * z - 1);
            z1 = z;
            z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-16);
        gx[i] = 0.5 * (1 - z);
        gw[i] = 1.0 / ((1 - z * z) * pp * pp);
    }
}

/* log|Phi(x)|, its first derivative d1 and second derivative d2 (each optional).
   H levels are explicit; the tail sum_{h>=H} log sinc(pi x/2^h) uses the Taylor series. */
static inline double logphi(double x, int H, double *d1, double *d2) {
    double s = 0, a1 = 0, a2 = 0, sc = 1.0;
    for (int h = 0; h < H; h++) {
        double u = PI * x * sc, sn = sin(u);
        s += log(fabs(sn) / u);
        if (d1) {
            double ct = cos(u) / sn;
            a1 += PI * sc * ct - 1.0 / x;
            a2 += -(PI * sc) * (PI * sc) * (1.0 + ct * ct) + 1.0 / (x * x);
        }
        sc *= 0.5;
    }
    double u = PI * x * sc, u2 = u * u;
    s += -u2 / 6.0 * (4.0 / 3.0) - u2 * u2 / 180.0 * (16.0 / 15.0) - u2 * u2 * u2 / 2835.0 * (64.0 / 63.0);
    if (d1) *d1 = a1 + (-u2 / 3.0 * (4.0 / 3.0) - u2 * u2 / 45.0 * (16.0 / 15.0)) / x;
    if (d2) *d2 = a2 + (-u2 / 3.0 * (4.0 / 3.0)) / (x * x);
    return s;
}

/* maximise the concave function log|Phi(x)| + c1*log x + c2*(log x)^2 on (m, m+1) */
static double lobe_max(long m, int H, double c1, double c2, double *val) {
    double xl = m, xr = m + 1.0, x = m + 0.5, v = 0;
    for (int it = 0; it < 100; it++) {
        double d1, d2, lx = log(x);
        v = logphi(x, H, &d1, &d2);
        d1 += c1 / x + 2 * c2 * lx / x;
        d2 += -c1 / (x * x) + 2 * c2 * (1 - lx) / (x * x);
        if (d1 > 0) xl = x; else xr = x;
        double xn = x - d1 / d2;
        if (!(d2 < 0) || !(xn > xl && xn < xr)) xn = 0.5 * (xl + xr);
        if (fabs(xn - x) <= 4e-16 * x) { x = xn; break; }
        x = xn;
    }
    double lx = log(x);
    *val = logphi(x, H, NULL, NULL) + c1 * lx + c2 * lx * lx;
    return x;
}

int main(int argc, char **argv) {
    int kmin = argc > 1 ? atoi(argv[1]) : 0, kmax = argc > 2 ? atoi(argv[2]) : 16;
    gauss_legendre();
    const double a = log(2.0), c2 = 1.0 / (2 * a);
    const double rho1 = 0.661322602060565615;
    const double k0 = 1.5 + log(PI) / a;               /* kappa_0 */
    const double k1 = (log(PI) + a / 2 - log(rho1)) / a; /* kappa_1 */
    const double k2 = log(2 * PI) / a;                 /* kappa_2 */
    const double kinf = 1.5 + log(PI / sqrt(3.0)) / a; /* kappa_infinity */
    printf("# k    A1             A2sq           R1            R2            s1h           s1q           s2h"
           "           s2q         mean          var       meanP       supN              x_sup\n");
    for (int k = kmin; k <= kmax; k++) {
        long lo = 1L << k, hi = 1L << (k + 1);
        int H = k + 14; /* u = pi x 2^{-H} < pi 2^{-12}: the tail series is exact to 1e-17 */
        double sS1 = 0, sI1 = 0, sS2 = 0, sI2 = 0, sH1 = 0, sQ1 = 0, sH2 = 0, sQ2 = 0, sL = 0, sL2 = 0, sP = 0, best = -1e300;
        long bestm = lo;
#pragma omp parallel
        {
            double tS1 = 0, tI1 = 0, tS2 = 0, tI2 = 0, tH1 = 0, tQ1 = 0, tH2 = 0, tQ2 = 0, tL = 0, tL2 = 0, tP = 0, tb = -1e300;
            long tbm = lo;
#pragma omp for schedule(static)
            for (long m = lo; m < hi; m++) {
                double v, v1, v2;
                double x = lobe_max(m, H, 0.0, 0.0, &v); /* lobe height of |Phi| */
                lobe_max(m, H, k1, c2, &v1);             /* log sup N_1 */
                lobe_max(m, H, k2, c2, &v2);             /* log sup N_2 */
                double I1 = 0, I2 = 0, I0 = 0;
                for (int i = 0; i < NG; i++) {
                    double xx = m + gx[i], lx = log(xx), lr = logphi(xx, H, NULL, NULL), lv = lr + c2 * lx * lx;
                    I0 += gw[i] * exp(lr - v); /* int |Phi| / M_m over the cell */
                    I1 += gw[i] * exp(lv + k1 * lx);
                    I2 += gw[i] * exp(2 * (lv + k2 * lx));
                }
                double xh = m + 0.5, lh = log(xh), fh = logphi(xh, H, NULL, NULL) + c2 * lh * lh;
                double xq = m + 0.25, lq = log(xq), fq = logphi(xq, H, NULL, NULL) + c2 * lq * lq;
                double lm = log((double)m), lx = log(x);
                double l0 = v + c2 * lm * lm + k0 * lm;     /* log(M_m / E_{kappa_0}(m)) */
                double linf = v + c2 * lx * lx + kinf * lx; /* N_inf(xi_m): used to pick the best lobe */
                tS1 += exp(v1); tI1 += I1; tS2 += exp(2 * v2); tI2 += I2;
                tH1 += exp(fh + k1 * lh); tQ1 += exp(fq + k1 * lq);
                tH2 += exp(2 * (fh + k2 * lh)); tQ2 += exp(2 * (fq + k2 * lq));
                tL += l0; tL2 += l0 * l0; tP += 1.0 / I0;
                if (linf > tb) { tb = linf; tbm = m; }
            }
#pragma omp critical
            {
                sS1 += tS1; sI1 += tI1; sS2 += tS2; sI2 += tI2; sH1 += tH1; sQ1 += tQ1; sH2 += tH2; sQ2 += tQ2;
                sL += tL; sL2 += tL2; sP += tP;
                if (tb > best || (tb == best && tbm < bestm)) { best = tb; bestm = tbm; }
            }
        }
        /* refine: sup of N_inf over the best lobe and its two neighbours */
        double supN = -1e300, xsup = 0;
        for (long m = (bestm > lo ? bestm - 1 : bestm); m <= bestm + 1 && m < hi; m++) {
            double v, x = lobe_max(m, H, kinf, c2, &v);
            if (v > supN) { supN = v; xsup = x; }
        }
        double n = (double)(hi - lo), mean = sL / n, var = sL2 / n - mean * mean;
        printf("%2d  %.12f  %.12f  %.10f  %.10f  %.10f  %.10f  %.10f  %.10f  %+.8f  %10.6f  %.8f  %.12f  %.6f\n", k,
               sI1 / n, sI2 / n, sS1 / sI1, sS2 / sI2, sH1 / sI1, sQ1 / sI1, sH2 / sI2, sQ2 / sI2, mean, var, sP / n,
               exp(supN), xsup);
        fflush(stdout);
    }
    return 0;
}
