r"""tc_inert_normalform.py -- Theta Chains, Section 5.3 (remark after Corollary 5.4).

Curve E: Y^2 = X^3 - 35X - 98, c(Lambda) = 1. For an inert prime p let varpi have v(varpi) = 1/(p^2-1)
and c_varpi = varpi^(p+1)/p. For theta_c(z) = exp(-c z^2/2) sigma(z) we build a decomposition
    theta_c(varpi z)/(varpi z) = W(z) exp(c_varpi Xi'(z))
degree by degree: at the first degree n where the remaining factor has a non-integral coefficient, we add
the single term of Xi' that removes it. Every series is homogeneous (its z^n coefficient is r_n varpi^n with
r_n rational), so valuations are exact.

Claims checked:
  (a) for c = 1 and for c in {1+p, 1-p, 1+p^2}, Xi' uses only the coupling degrees (p^e + 1) p^j, e odd
      (consistent with Theorem 5.3 of the paper);
  (b) for c in {0, 2}, Xi' has a term at degree 2p (and, for p = 3, at 54) whose coefficient has valuation
      exactly 1/(p+1), so Xi' is not of the coupling shape modulo p;
  (c) the same for the Hermitian translate by the point (7, 0) of order two, whose square is
      (wp(z) - 7) theta_c(z)^2 (Lemma 2.1);
  (d) for c = 1/p the construction fails at degree 2 (c not p-integral).
Primes: p in {3, 5, 13, 17}; degrees up to DEG for p <= 5 and up to min(DEG, 50) for p >= 13.

Run: python3 tc_inert_normalform.py [DEG]   (the paper uses DEG = 80)
"""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tc_theta_origin as M


def log_G(c, n):
    ck = M.wp_coeffs(n // 2 + 3)
    L = [Fr(0)] * (n + 1)
    L[2] -= c / 2
    for k, v in ck.items():
        if 2 * k <= n:
            L[2 * k] -= v / ((2 * k - 1) * (2 * k))
    return L


def log_series(a, n):
    """log of a series a with a[0] = 1."""
    da = [(i + 1) * a[i + 1] for i in range(n)] + [Fr(0)]
    q = [Fr(0)] * (n + 1)
    for i in range(n):
        q[i] = (da[i] - sum(q[j] * a[i - j] for j in range(i))) / a[0]
    return [Fr(0)] + [q[i - 1] / i for i in range(1, n + 1)]


def log_G_translate(e):
    """log of theta^L(z)/(theta^L-normalization) via theta^L^2 = (wp(z) - e) theta_c(z)^2."""
    def lg(c, n):
        L = log_G(c, n)
        ck = M.wp_coeffs(n // 2 + 3)
        a = [Fr(0)] * (n + 1); a[0] = Fr(1); a[2] -= e
        for k, v in ck.items():
            if 2 * k <= n:
                a[2 * k] += v
        Lw = log_series(a, n)
        return [L[i] + Lw[i] / 2 for i in range(n + 1)]
    return lg


def coupling_degrees(p, D):
    s = set(); e = 1
    while p ** e + 1 <= D:
        j = 0
        while (p ** e + 1) * p ** j <= D:
            s.add((p ** e + 1) * p ** j); j += 1
        e += 2
    return s


def run(p, c, DEG, logG=None):
    e = Fr(1, p * p - 1)
    vnu = Fr(p + 1, p * p - 1) - 1
    def val(r, n):
        return M.vp(r, p) + n * e if r != 0 else Fr(10**9)
    L = (logG or log_G)(c, DEG)
    Xi = [Fr(0)] * (DEG + 1)           # stores nu*Xi coefficients r_n (homogeneous)
    used = []
    while True:
        H = M.exp_series([L[i] - Xi[i] for i in range(DEG + 1)], DEG + 1)
        bad = next((n for n in range(1, DEG + 1) if val(H[n], n) < 0), None)
        if bad is None:
            return ('pass', used)
        if val(H[bad], bad) < vnu:
            return ('fail', used + [(bad, float(val(H[bad], bad) - vnu))])
        Xi[bad] += H[bad]
        used.append((bad, float(val(H[bad], bad) - vnu)))   # (degree, v(xi_degree))


def main():
    DEG = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    for label, lg in [('origin theta_c(z)/z', None), ('translate P=(7,0)', log_G_translate(Fr(7)))]:
        for p in [3, 5, 13, 17]:
            D = DEG if p < 13 else min(DEG, 50)
            cd = coupling_degrees(p, D)
            for c in [Fr(1), Fr(1 + p), Fr(1 - p), Fr(1 + p * p), Fr(0), Fr(2), Fr(1, p)]:
                res, used = run(p, c, D, lg)
                bad = [(n, round(v, 4)) for n, v in used if n not in cd]
                lean = res == 'pass' and all(v >= 1 for n, v in bad)
                print(f'{label}: p={p} D={D} c={c}: greedy {res}; Xi degrees {[n for n, v in used]}; '
                      f'non-coupling (deg, v(xi)) {bad}; Lean shape mod p: {lean}')


if __name__ == '__main__':
    main()
