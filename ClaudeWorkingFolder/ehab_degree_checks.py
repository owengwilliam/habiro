r"""Degree (product-formula) reading of the theta module: archimedean size versus finite denominators of the
Taylor coefficients of the Hermitian theta function, and a check of the Hermitian constant.

Mode: exploratory, 2026-12-03.  Context: elliptic_habiro.tex, section 'What this might mean' (positivity).

Curve y^2 = 4x^3 - 140x - 392 (= Y^2 = X^3 - 35X - 98), CM by O_K, K = Q(sqrt-7), wp = x.
G1 (Hermitian constant, archimedean): compute the real period w1 numerically, check that the lattice w1 (Z + Z omega),
   omega = (1+sqrt-7)/2, reproduces g2 = 140, g3 = 392 via Eisenstein series, and compute
   c = (pi^2/(3 w1^2)) E2*(omega), E2* = E2 - 3/(pi Im omega).  Prediction: c = 1 (Lemma hermitian; Bannai-Kobayashi
   e_2^* = u/2 with u = 2).
G2 (degree balance of Taylor coefficients): theta_c(z) = exp(-c z^2/2) sigma(z) = sum theta_n z^n (n odd, rational).
   For c = 1 (Hermitian) and c = 0 (classical, control), n odd <= NMAX, report as fractions of log n!:
     arch  = log|theta_n|                         (prediction for c = 1: -1/2, the Gaussian / order-2 type pi/2A)
     dsplit, dinert, dbad = sum over p in class of v_p(denominator) log p   (bad = {2, 7})
     num   = log|numerator|                       (product formula: num = arch + total denominators)
   Prediction for c = 1 ('degree zero to leading order'): dsplit -> 1/2 (height one: full v_p(n!)),
   dinert small (height two), arch -> -1/2, hence num/log n! -> 0.  For c = 0 the classical sigma has the
   denominators of n! at all primes.
   OUTCOME (recorded in the research log): the naive prediction fails; num/log n! ~ 1/2 for both c.  Kept as a
   negative result: a single section obeys the product formula trivially, and positivity must be sought in an
   evaluation map on a space of sections (Bost), not in the coefficients of one function.
G3 (archimedean growth type): an entire function of order 2 and type tau has log|a_n| ~ -(n/2) log n + (n/2) log(2 e tau)
   along its nonzero coefficients.  Prediction: the Hermitian theta has the minimal type tau = pi/(2A) (Gaussian /
   Bargmann-Fock scale), the classical sigma has tau = pi/(2A) + 1/2 (extra factor e^{z^2/2}).  Report the ratio of
   the measured log|theta_n| to the two predictions for n = 101, 201, 301.
"""
import sys
from fractions import Fraction as Fr
from math import lgamma, log
import mpmath as mp
from cm7_checks import wp_coeffs

def G1():
    mp.mp.dps = 40
    f = lambda x: 1 / mp.sqrt(4 * x ** 3 - 140 * x - 392)
    w1 = 2 * mp.quad(f, [7, 8, 20, mp.inf])
    tau = (1 + mp.sqrt(-7)) / 2
    q = mp.exp(2j * mp.pi * tau)
    E2 = 1 - 24 * mp.nsum(lambda n: n * q ** n / (1 - q ** n), [1, mp.inf])
    E4 = 1 + 240 * mp.nsum(lambda n: n ** 3 * q ** n / (1 - q ** n), [1, mp.inf])
    E6 = 1 - 504 * mp.nsum(lambda n: n ** 5 * q ** n / (1 - q ** n), [1, mp.inf])
    g2 = (2 * mp.pi / w1) ** 4 * E4 / 12
    g3 = (2 * mp.pi / w1) ** 6 * E6 / 216
    E2s = E2 - 3 / (mp.pi * mp.im(tau))
    c = mp.pi ** 2 / (3 * w1 ** 2) * E2s
    area = w1 ** 2 * mp.im(tau)
    ok = abs(g2 - 140) < 1e-15 and abs(g3 - 392) < 1e-15 and abs(c - 1) < 1e-15
    print('G1 w1 = %s; lattice w1*O_K gives g2 = %s, g3 = %s; c = (pi^2/3w1^2) E2*(omega) = %s  %s'
          % (mp.nstr(w1, 15), mp.nstr(mp.re(g2), 15), mp.nstr(mp.re(g3), 15), mp.nstr(c, 15), 'ok' if ok else 'FAIL'))
    return ok, float(area)

def theta_coeffs(N, c):
    cw = wp_coeffs(N // 2 + 2, 140, 392)
    M = N // 2 + 1
    g = [Fr(0)] * (M + 1)
    g[1] = Fr(-c, 2)
    for k in range(1, M):
        g[k + 1] = -Fr(cw[k]) / ((2 * k + 1) * (2 * k + 2))
    f = [Fr(1)] + [Fr(0)] * M
    for n in range(1, M + 1):
        f[n] = sum(k * g[k] * f[n - k] for k in range(1, n + 1)) / n
    return f                            # theta_{2j+1} = f[j]

def primes(n): return [p for p in range(2, n + 1) if all(p % r for r in range(2, int(p ** 0.5) + 1))]
def vp(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    return v

def G2(NMAX, ns=(51, 101, 151, 201, 251, 301)):
    P = primes(NMAX + 50)
    split = [p for p in P if p not in (2, 7) and pow(-7 % p, (p - 1) // 2, p) == 1]
    inert = [p for p in P if p not in (2, 7) and pow(-7 % p, (p - 1) // 2, p) == p - 1]
    rows = {}
    for c in (1, 0):
        f = theta_coeffs(NMAX, c)
        for n in ns:
            if n > NMAX: continue
            x = f[(n - 1) // 2]
            num, den = abs(x.numerator), x.denominator
            L = lgamma(n + 1)
            arch = log(num) - log(den)
            ds = sum(vp(den, p) * log(p) for p in split)
            di = sum(vp(den, p) * log(p) for p in inert)
            db = sum(vp(den, p) * log(p) for p in (2, 7))
            rows[(c, n)] = (arch / L, ds / L, di / L, db / L, log(num) / L)
    print('G2 fractions of log n!:  c  n    arch    dsplit  dinert  dbad    num')
    for (c, n), r in sorted(rows.items(), key=lambda kv: (-kv[0][0], kv[0][1])):
        print('                         %d %4d  %+.3f  %.3f   %.3f   %.3f   %.3f' % ((c, n) + r))
    return rows

def G3(area, NMAX):
    tH = 3.141592653589793 / (2 * area); tC = tH + 0.5
    ok = True
    for c, tau in ((1, tH), (0, tC)):
        f = theta_coeffs(NMAX, c)
        out = []
        for n in (101, 201, 301):
            x = f[(n - 1) // 2]
            meas = log(abs(x.numerator)) - log(x.denominator)
            pred = -(n / 2) * log(n) + (n / 2) * log(2 * 2.718281828459045 * tau)
            out.append(meas / pred)
        good = abs(out[-1] - 1) < 0.01
        ok &= good
        print('G3 c = %d: measured log|theta_n| / predicted with type %.4f, n = 101, 201, 301: %s  %s'
              % (c, tau, ', '.join('%.4f' % r for r in out), 'ok' if good else 'FAIL'))
    return ok

if __name__ == '__main__':
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 301
    ok, area = G1()
    G2(NMAX)
    G3(area, NMAX)
    print('area of C/Lambda = %.10f; pi/(2A) = %.6f' % (area, 3.141592653589793 / (2 * area)))
