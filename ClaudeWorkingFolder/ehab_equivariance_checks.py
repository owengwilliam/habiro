r"""CM-equivariance and the Dwork condition for the Hermitian theta function of the CM curve.

Mode: exploratory, 2026-12-03.  Context: elliptic_habiro.tex, section on theta-lift chains.

Curve Y^2 = X^3 - 35X - 98 (X = wp, g2 = 140, g3 = 392), CM by O_K, K = Q(omega), omega^2 = omega - 2.
theta with -(log theta)'' = wp + c (c the quadratic normalization).  For alpha in O_K the ratio
theta(alpha z)/theta(z)^{N alpha} has second log-derivative alpha^2 (wp(alpha z) + c) - N (wp(z) + c); it is the
logarithm of an elliptic function (the alpha-division function) iff
        c (alpha^2 - N alpha) = sum_{R in E[alpha] \ 0} wp(R),
by comparing constant terms in z.  For the Hermitian (Weil) normalization the ratio is elliptic for every alpha,
because H(alpha l, alpha z) = N(alpha) H(l, z).
Check E1: compute sum_{R in E[alpha]\0} wp(R) exactly, from the denominator B(X) of the CM multiplication
formula wp(alpha u) = A(wp(u))/B(wp(u)) (B monic of degree N - 1, A of degree N), solved by linear algebra on
Laurent series; report c(alpha) = (sum of roots of B)/(alpha^2 - N).  Prediction: c(alpha) = 1 for all alpha
tested with alpha^2 != N alpha.
Check E2 (Dwork condition at torsion points): for a Frobenius element pi at a prime P of K and a torsion point P0
of order prime to P (here the three 2-torsion points), the ratio f(X)/f(x0), f(X) = prod_{R in E[pi]\0 mod +-}
(X - wp(R)), expanded in X - x0, is 1 mod P: every coefficient of (X - x0)^k, k >= 1, has P-adic valuation >= 1.
Inert p in {3, 5} (pi = -p, f from the p-division polynomial); split p = 11 (pi in {3 - 2 omega, 1 + 2 omega},
f = sqrt(B)); for the split prime the non-Frobenius generator is a control and must fail.
Check E3 (why E2 holds everywhere): for a Frobenius element pi at P, the kernel polynomial f_pi(X), divided by its
constant term, is 1 mod P as a polynomial (every non-constant coefficient has P-valuation >= 1).  Then the ratio
f(X)/f(x0) is 1 mod P at EVERY P-integral x0, in particular at every torsion point of order prime to P (orders 5
and 15 at p = 3, orders 3 and 15 at p = 5, ...), not only at the 2-torsion point t used in the Lean source.
Inert p in {3, 5, 13} (f = p-division polynomial), split p in {11, 23} (f = kernel polynomial of pi and, as a
control, of the non-Frobenius generator, which must fail).
"""
from fractions import Fraction as Fr
from cm7_checks import wp_coeffs

# ---- K arithmetic: (a, b) = a + b omega
def kadd(u, v): return (u[0] + v[0], u[1] + v[1])
def ksub(u, v): return (u[0] - v[0], u[1] - v[1])
def kmul(u, v):
    a, b = u; c, d = v
    return (a * c - 2 * b * d, a * d + b * c + b * d)
def kinv(u):
    a, b = u; n = a * a + a * b + 2 * b * b
    return (Fr(a + b) / n, Fr(-b) / n)
def kdiv(u, v): return kmul(u, kinv(v))
ONE = (Fr(1), Fr(0)); ZERO = (Fr(0), Fr(0))
def K(a, b=0): return (Fr(a), Fr(b))
def knorm(u): a, b = u; return a * a + a * b + 2 * b * b
def iszero(u): return u[0] == 0 and u[1] == 0

G2, G3 = 140, 392

# Laurent series in v = u^2, stored as dict exponent -> K element
def lmul(s, t, lo, hi):
    r = {}
    for i, a in s.items():
        for j, b in t.items():
            k = i + j
            if lo <= k <= hi:
                r[k] = kadd(r.get(k, ZERO), kmul(a, b))
    return r

def wp_series(alpha, M):
    c = wp_coeffs(M + 2, G2, G3)    # wp = u^-2 + sum_k c_k u^{2k}
    a2 = kmul(alpha, alpha)
    s = {-1: kinv(a2)}
    p = ONE
    for k in range(1, M + 1):
        p = kmul(p, a2)
        if c[k] != 0: s[k] = kmul((Fr(c[k]), Fr(0)), p)
    return s

def solve(Mat, rhs):
    n = len(Mat[0]); A = [row[:] + [r] for row, r in zip(Mat, rhs)]
    piv_cols = []; r = 0
    for col in range(n):
        pr = next((i for i in range(r, len(A)) if not iszero(A[i][col])), None)
        if pr is None: continue
        A[r], A[pr] = A[pr], A[r]
        inv = kinv(A[r][col]); A[r] = [kmul(x, inv) for x in A[r]]
        for i in range(len(A)):
            if i != r and not iszero(A[i][col]):
                f = A[i][col]; A[i] = [ksub(x, kmul(f, y)) for x, y in zip(A[i], A[r])]
        piv_cols.append(col); r += 1
    assert len(piv_cols) == n, 'underdetermined'
    for i in range(r, len(A)): assert iszero(A[i][n]), 'inconsistent'
    sol = [ZERO] * n
    for i, col in enumerate(piv_cols): sol[col] = A[i][n]
    return sol

def mult_formula(alpha):
    N = int(knorm(alpha))
    M = 3 * N + 12
    P1 = wp_series(ONE, M); Pa = wp_series(alpha, M)
    lo, hi = -2 * N - 2, M - 1
    pw = [{0: ONE}]
    for j in range(1, N + 1): pw.append(lmul(pw[-1], P1, lo, hi))
    # unknowns: b_0..b_{N-2} (B monic deg N-1), a_0..a_N
    cols = []
    for j in range(N - 1): cols.append(lmul(Pa, pw[j], lo, hi))
    for j in range(N + 1): cols.append({k: (-x[0], -x[1]) for k, x in pw[j].items()})
    const = lmul(Pa, pw[N - 1], lo, hi)     # b_{N-1} = 1 term moved to rhs
    ks = sorted(set(k for c in cols for k in c) | set(const))
    ks = [k for k in ks if k <= hi - 2 * N - 4]
    Mat = [[c.get(k, ZERO) for c in cols] for k in ks]
    rhs = [(-const.get(k, ZERO)[0], -const.get(k, ZERO)[1]) for k in ks]
    sol = solve(Mat, rhs)
    B = sol[:N - 1] + [ONE]
    mult_formula.A = sol[N - 1:]
    return N, B

def E1():
    ok = True
    for name, al in (('omega', K(0, 1)), ('omega-bar', K(1, -1)), ('1+omega', K(1, 1)), ('2 omega', K(0, 2)),
                     ('2 omega - 1 = sqrt-7', K(-1, 2)), ('3 - 2 omega', K(3, -2)), ('1 + 2 omega', K(1, 2)),
                     ('2 + omega', K(2, 1))):
        N, B = mult_formula(al)
        s = (-B[N - 2][0], -B[N - 2][1])                # sum of roots of B = sum over E[alpha]\0 of wp(R)
        den = ksub(kmul(al, al), K(N))
        c = kdiv(s, den)
        good = c == ONE
        ok &= good
        print('E1 alpha = %-22s N = %2d: sum wp(R) = %s + %s omega; c(alpha) = %s + %s omega  %s'
              % (name, N, s[0], s[1], c[0], c[1], 'ok' if good else 'MISMATCH'))
    return ok

# ---- E2 ----
def poly_sqrt(B):
    # B monic of degree 2k over K, B = f^2 with f monic
    n = len(B) - 1; k = n // 2
    f = [ZERO] * (k + 1); f[k] = ONE
    for i in range(k - 1, -1, -1):
        # coefficient of X^{k+i} in f^2: 2 f_k f_i + sum_{j>i, j+l=k+i, j,l in (i,k)} f_j f_l
        acc = ZERO
        for j in range(i + 1, k):
            l = k + i - j
            if i < l < k: acc = kadd(acc, kmul(f[j], f[l]))
        f[i] = kdiv(ksub(B[k + i], acc), K(2))
    # verify
    sq = [ZERO] * (2 * k + 1)
    for a in range(k + 1):
        for b in range(k + 1): sq[a + b] = kadd(sq[a + b], kmul(f[a], f[b]))
    assert sq == B, 'not a square'
    return f

def taylor_at(f, x0):
    # coefficients of f(x0 + Y) in Y
    n = len(f) - 1
    out = []
    from math import comb
    for k in range(n + 1):
        acc = ZERO
        p = ONE
        # sum_j f_j C(j,k) x0^{j-k}
        for j in range(k, n + 1):
            pw = ONE
            for _ in range(j - k): pw = kmul(pw, x0)
            acc = kadd(acc, kmul(kmul(f[j], K(comb(j, k))), pw))
        out.append(acc)
    return out

def vP(u, p, r):
    """valuation at the prime above p cut out by sqrt-7 -> r (split), or at p (inert; omega basis integral)"""
    a, b = u
    def v(x):
        if x == 0: return 10 ** 6
        n, d = x.numerator, x.denominator; k = 0
        while n % p == 0: n //= p; k += 1
        while d % p == 0: d //= p; k -= 1
        return k
    if r is None:
        return min(v(a), v(b))
    # split: valuation of a + b omega at P: omega -> (1 + r)/2 in Z_p, compute via norm trick
    # v_P(u) = v_p(a + b w) with w a p-adic root; use high-precision residue
    M = p ** 30
    w = (1 + r) * pow(2, -1, M) % M
    def red(x):
        return x.numerator * pow(x.denominator, -1, M) % M if x.denominator % p else None
    if red(a) is None or red(b) is None:
        # pull out denominators
        da = max(0, -v(a)); db = max(0, -v(b)); e = max(da, db)
        a2, b2 = a * p ** e, b * p ** e
        return vP((a2, b2), p, r) - e
    val = (red(a) + red(b) * w) % M
    if val == 0: return 30
    k = 0
    while val % p == 0: val //= p; k += 1
    return k

def two_torsion():
    # X^3 - 35X - 98 = (X - 7)(X^2 + 7X + 14); roots (-7 +- sqrt-7)/2 = omega^2 - 2 and its conjugate
    w2m2 = ksub(kmul(K(0, 1), K(0, 1)), K(2))
    conj = ksub(kmul(K(1, -1), K(1, -1)), K(2))
    return {'t (x=7)': K(7), 'x = omega^2 - 2': w2m2, 'x = conj': conj}

def E2():
    from habiro_checks import division_polys
    ok = True
    pts = two_torsion()
    for x0 in pts.values():
        assert iszero(kadd(kadd(kmul(kmul(x0, x0), x0), kmul(K(-35), x0)), K(-98)))
    # inert primes
    for p in (3, 5):
        psi = division_polys(p)[p][0]               # integer poly, leading coeff p
        f = [K(Fr(c, p)) for c in psi]               # monic
        for name, x0 in pts.items():
            T = taylor_at(f, x0)
            mins = min(vP(kdiv(T[k], T[0]), p, None) for k in range(1, len(T)) if not iszero(T[k]))
            good = mins >= 1
            ok &= good
            print('E2 inert p=%d, P0 %-16s: min_k>=1 v_p(coef of (X-x0)^k in f/f(x0)) = %d  %s'
                  % (p, name, mins, 'ok' if good else 'FAIL'))
    # split p = 11
    p = 11
    r = next(r for r in range(p) if (r * r + 7) % p == 0)
    # Hensel-lift r to high precision for vP
    M = p ** 30; rr = r
    for _ in range(40): rr = (rr - (rr * rr + 7) * pow(2 * rr, -1, M)) % M
    for name, al in (('3 - 2 omega', K(3, -2)), ('1 + 2 omega', K(1, 2))):
        N, B = mult_formula(al)
        f = poly_sqrt(B)
        isfrob = vP(al, p, rr) >= 1
        res = []
        for pn, x0 in pts.items():
            T = taylor_at(f, x0)
            mins = min(vP(kdiv(T[k], T[0]), p, rr) for k in range(1, len(T)) if not iszero(T[k]))
            res.append(mins)
        good = (min(res) >= 1) if isfrob else (min(res) < 1)
        ok &= good
        print('E2 split p=11, alpha = %-12s (%s at the chosen prime): min valuations at the three 2-torsion points %s  %s'
              % (name, 'Frobenius' if isfrob else 'not Frobenius', res, 'ok' if good else 'FAIL'))
    return ok

def E3():
    from habiro_checks import division_polys
    ok = True
    for p in (3, 5, 13):
        psi = division_polys(p)[p][0]
        c0 = Fr(psi[0])
        vals = []
        for k in range(1, len(psi)):
            if psi[k]:
                x = Fr(psi[k]) / c0
                n, d = x.numerator, x.denominator; v = 0
                while n % p == 0: n //= p; v += 1
                while d % p == 0: d //= p; v -= 1
                vals.append(v)
        good = min(vals) >= 1 and Fr(psi[0]).numerator % p != 0
        ok &= good
        print('E3 inert p=%2d: psi_p / psi_p(0): min valuation of non-constant coefficients %d, constant term a unit: %s'
              % (p, min(vals), 'ok' if good else 'FAIL'))
    for p, gens in ((11, (K(3, -2), K(1, 2))), (23, None)):
        if gens is None:
            gens = tuple(K(a, b) for a in range(-12, 13) for b in range(-12, 13) if a * a + a * b + 2 * b * b == p)[:4]
        r0 = next(r for r in range(p) if (r * r + 7) % p == 0)
        M = p ** 30; rr = r0
        for _ in range(40): rr = (rr - (rr * rr + 7) * pow(2 * rr, -1, M)) % M
        seen = set()
        for al in gens:
            N, B = mult_formula(al)
            f = poly_sqrt(B)
            key = tuple(f[0])
            if key in seen: continue
            seen.add(key)
            isfrob = vP(al, p, rr) >= 1
            m = min(vP(kdiv(f[k], f[0]), p, rr) for k in range(1, len(f)) if not iszero(f[k]))
            good = (m >= 1) if isfrob else (m < 1)
            ok &= good
            print('E3 split p=%2d, alpha = %s + %s omega (%s): min valuation of f/f(0) non-constant coefficients %d  %s'
                  % (p, al[0], al[1], 'Frobenius' if isfrob else 'not Frobenius', m, 'ok' if good else 'FAIL'))
    return ok

if __name__ == '__main__':
    r = [E1(), E2(), E3()]
    print('ALL CHECKS PASSED' if all(r) else 'SOME CHECK FAILED')
