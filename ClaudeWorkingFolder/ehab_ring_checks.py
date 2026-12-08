r"""Checks behind the construction of the elliptic Habiro ring H_E (elliptic_habiro.tex, section 'The ring').

Mode: exploratory, 2026-12-03.

Curve Y^2 = X^3 - 35X - 98 (g2 = 140, g3 = 392), CM by O_K, K = Q(omega), omega^2 = omega - 2.
R1 (full-series equivariance).  sigma_c with (log sigma_c)'' = -(wp + c), c = 1 (Weil normalization), and
   psi_alpha(u) = sigma_c(alpha u)/sigma_c(u)^{N alpha}.  Claim: psi_alpha^2 = alpha^2 B_alpha(wp(u)) as Laurent
   series, where B_alpha is the monic polynomial with roots wp(R), R in E[alpha] \ 0 (from the multiplication
   formula).  Checked through u^{2D}.  For N alpha odd, B_alpha is a square and psi_alpha = alpha f_alpha(wp) is an
   elliptic function; for N alpha even, B_alpha is NOT a square (the 2-torsion point of E[alpha] occurs once),
   so psi_alpha is a section of a nontrivial 2-torsion line bundle and only psi_alpha^2 is elliptic.
   Control: c = 0 (classical sigma) must fail for alpha not in Z.
R2 (Lambda_{O_K}-structure on the levels).  For a Frobenius element pi at P, the multiplication formula
   x o [pi] = A_pi(x)/B_pi(x) satisfies A_pi(x) == x^{N pi} B_pi(x) mod P coefficientwise, i.e. [pi]^* f == f^{N P}
   mod P on functions of x.  Primes: pi = -3 (P = 3, inert), pi = 3 - 2 omega (P over 11, split); control:
   1 + 2 omega (not Frobenius at that prime) must fail.
R3 (the cluster at O is a formal-group Habiro ring).  In the integral coordinate T = -X/Y = -2 wp/wp', the series
   [alpha]_F(T) = T(alpha z(T)) has P-integral coefficients, and its Weierstrass degree mod P (index of the first
   unit coefficient) is N(P)^{v_P(alpha)}: so near O the factorial divisor sum_{k<=n} E[k] is cut out by
   prod_{k<=n} [k]_F(T), the analogue of (q;q)_n = +-prod_{k<=n} [k]_{G_m}(q - 1), whose Weierstrass degrees are
   p^{v_p(k)}.  Checked: P = 3 (inert; alpha = 2, 3, -3, 6, omega), P over 11 (split; alpha = 3 - 2 omega,
   1 + 2 omega, 11), through T^24.
"""
from fractions import Fraction as Fr
from cm7_checks import wp_coeffs
import ehab_equivariance_checks as eq
from ehab_equivariance_checks import K, ONE, ZERO, kadd, ksub, kmul, kdiv, knorm, iszero, mult_formula, poly_sqrt, vP

D = 14  # check through u^{2D}

def ser_mul(a, b):
    r = [ZERO] * (D + 1)
    for i, x in enumerate(a):
        if iszero(x): continue
        for j in range(D + 1 - i):
            r[i + j] = kadd(r[i + j], kmul(x, b[j]))
    return r

def ser_exp(g):   # g[0] = 0, series in v = u^2
    f = [ONE] + [ZERO] * D
    for n in range(1, D + 1):
        acc = ZERO
        for k in range(1, n + 1):
            acc = kadd(acc, kmul(K(k), kmul(g[k], f[n - k])))
        f[n] = kdiv(acc, K(n))
    return f

def R1():
    cw = wp_coeffs(D + 3, 140, 392)
    ok = True
    for name, al in (('omega', K(0, 1)), ('1+omega', K(1, 1)), ('2 omega', K(0, 2)), ('2+omega', K(2, 1)),
                     ('sqrt-7', K(-1, 2)), ('3-2omega', K(3, -2)), ('1+2omega', K(1, 2)), ('-3', K(-3))):
        N, B = mult_formula(al)
        a2 = kmul(al, al)
        res = {}
        for c in (1, 0):
            # 2 * (log psi - log alpha - (1-N) log u) as a series in v
            g = [ZERO] * (D + 1)
            g[1] = kmul(K(-c), ksub(a2, K(N)))                    # 2 * (-c (a^2 - N) u^2 / 2)
            p = a2
            for k in range(1, D):
                p = kmul(p, a2)                                    # alpha^{2k+2}
                if cw[k] == 0: continue
                g[k + 1] = kmul(K(Fr(-2 * cw[k], (2 * k + 1) * (2 * k + 2))), ksub(p, K(N)))
            lhs = ser_exp(g)                                       # psi^2 u^{2N-2} / alpha^2
            # rhs = u^{2N-2} B(wp(u)) = sum_j B_j (u^2 wp)^j u^{2(N-1-j)}
            W = [ONE] + [K(Fr(cw[k])) for k in range(1, D + 1)]    # u^2 wp as series in v (shifted)
            W = [ONE] + [K(Fr(cw[k - 1])) if k >= 2 else ZERO for k in range(1, D + 1)]
            rhs = [ZERO] * (D + 1)
            Wp = [ONE] + [ZERO] * D
            for j in range(N):
                for i in range(D + 1):
                    sh = i + (N - 1 - j)
                    if sh <= D: rhs[sh] = kadd(rhs[sh], kmul(B[j], Wp[i]))
                Wp = ser_mul(Wp, W)
            res[c] = all(lhs[i] == rhs[i] for i in range(D + 1))
        try:
            poly_sqrt(B); sq = True
        except AssertionError:
            sq = False
        good = res[1] and (not res[0] or al[1] == 0)
        ok &= good
        print('R1 alpha = %-9s N = %2d: psi^2 = alpha^2 B(wp) through u^%d: Weil c=1 %s, classical c=0 %s; '
              'B a square (psi elliptic): %s  %s' % (name, N, 2 * D, res[1], res[0], sq, 'ok' if good else 'FAIL'))
    return ok

def R2():
    ok = True
    p = 11
    r0 = next(r for r in range(p) if (r * r + 7) % p == 0)
    M = p ** 30; rr = r0
    for _ in range(40): rr = (rr - (rr * rr + 7) * pow(2 * rr, -1, M)) % M
    for name, al, prime, r in (('-3', K(-3), 3, None), ('3-2omega', K(3, -2), 11, rr), ('1+2omega', K(1, 2), 11, rr)):
        N, B = mult_formula(al)
        A = mult_formula.A
        isfrob = vP(al, prime, r) >= 1
        b0 = B[0]
        An = [kdiv(a, b0) for a in A]; Bn = [kdiv(b, b0) for b in B]
        # x o [pi] = (A/B0)/(B/B0); Frobenius reduction: A/B0 == x^q and B/B0 == 1 mod P
        vb = min([vP(Bn[j], prime, r) for j in range(1, N) if not iszero(Bn[j])] or [99])
        va = min([vP(An[j], prime, r) for j in range(N) if not iszero(An[j])] or [99])
        lead = vP(ksub(An[N], ONE), prime, r) >= 1
        good = (min(va, vb) >= 1 and lead) if isfrob else (min(va, vb) < 1 or not lead)
        ok &= good
        print('R2 pi = %-9s (q = %2d, %s): (A/B(0), B/B(0)) == (x^q, 1) mod P: min v_P of other coeffs %s, %s; '
              'x^q coefficient == 1: %s  %s' % (name, N, 'Frobenius at P' if isfrob else 'not Frobenius at P', va, vb,
                                    lead, 'ok' if good else 'FAIL'))
    return ok

def R3(DEG=24):
    cw = wp_coeffs(DEG + 4, 140, 392)
    # T(z) = z * (1 + sum_k c_k z^{2k+2}) / (1 - sum_k k c_k z^{2k+2}); series in z, index = power of z
    num = [ZERO] * (DEG + 2); den = [ZERO] * (DEG + 2)
    num[1] = ONE; den[0] = ONE
    for k in range(1, DEG):
        if 2 * k + 3 <= DEG + 1: num[2 * k + 3] = K(Fr(cw[k]))
        if 2 * k + 2 <= DEG + 1: den[2 * k + 2] = K(Fr(-k * cw[k]))
    def smul(a, b, n=DEG + 1):
        r = [ZERO] * (n + 1)
        for i, x in enumerate(a[:n + 1]):
            if iszero(x): continue
            for j, y in enumerate(b[:n + 1 - i]):
                if not iszero(y): r[i + j] = kadd(r[i + j], kmul(x, y))
        return r
    def sinv(a, n=DEG + 1):
        r = [ZERO] * (n + 1); r[0] = kdiv(ONE, a[0])
        for m in range(1, n + 1):
            acc = ZERO
            for i in range(1, m + 1):
                if i < len(a) and not iszero(a[i]): acc = kadd(acc, kmul(a[i], r[m - i]))
            r[m] = kdiv(ksub(ZERO, acc), a[0])
        return r
    Tz = smul(num, sinv(den))
    # compositional inverse z(T) by fixed point z = T - sum_{j>=2} t_j z^j
    def compose(f, g, n=DEG + 1):   # f(g), g[0] = 0
        r = [ZERO] * (n + 1); p = [ONE] + [ZERO] * n
        for j in range(1, n + 1):
            p = smul(p, g, n)
            if not iszero(f[j]):
                for i in range(n + 1): r[i] = kadd(r[i], kmul(f[j], p[i]))
        return r
    zT = [ZERO, ONE] + [ZERO] * DEG
    for _ in range(DEG + 1):
        c = compose(Tz, zT)
        zT = [ksub(zT[i], c[i]) if i != 1 else ksub(kadd(zT[i], ONE), c[i]) for i in range(DEG + 2)]
    assert compose(Tz, zT)[:DEG + 2] == [ZERO, ONE] + [ZERO] * DEG
    ok = True
    p = 11
    r0 = next(r for r in range(p) if (r * r + 7) % p == 0)
    M = p ** 30; rr = r0
    for _ in range(40): rr = (rr - (rr * rr + 7) * pow(2 * rr, -1, M)) % M
    for prime, r, q, alphas in ((3, None, 9, (K(2), K(3), K(-3), K(6), K(0, 1))),
                                (11, rr, 11, (K(3, -2), K(1, 2), K(11)))):
        for al in alphas:
            az = [kmul(al, zT[j]) for j in range(DEG + 2)]
            ser = compose(Tz, az)
            vals = [vP(c, prime, r) if not iszero(c) else 99 for c in ser[1:DEG + 1]]
            integral = min(vals) >= 0
            wdeg = next((i + 1 for i, v in enumerate(vals) if v == 0), None)
            va = vP(al, prime, r)
            pred = q ** va
            good = integral and wdeg == pred
            ok &= good
            print('R3 P | %2d, alpha = %s + %s omega: [alpha]_F integral: %s; Weierstrass degree %s, predicted N(P)^v = %d  %s'
                  % (prime, al[0], al[1], integral, wdeg, pred, 'ok' if good else 'FAIL'))
    return ok

if __name__ == '__main__':
    r = [R1(), R2(), R3()]
    print('ALL CHECKS PASSED' if all(r) else 'SOME CHECK FAILED')
