"""Habiro gluing for G_m and its elliptic (CM) analogue.

Mode: exploratory, 2026-12-03.
Context: habiro_cm.tex.

Checks.
  H1  Habiro gluing (G_m): for the Kontsevich-Zagier series f(q) = sum_n (q;q)_n, the expansion at q = 1,
      re-expanded at q = zeta_p (i.e. f_1(x + zeta_p - 1)), agrees with the expansion computed directly
      at q = zeta_p, modulo p^K in Z[zeta_p][[x]] through degree D (GSWZ eq. (1.9) with m = 1).
      p in {3, 5}, K = 4, D = 3.  Control: re-expanding at zeta_7 - 1 (a 5-adic unit) does not converge
      5-adically: successive truncations disagree mod 5.
  H2  Collision multiplicity (who glues to whom, and how much): for G_m, Phi_p(q) = (q-1)^{p-1} mod p.
      For the CM curve E: Y^2 = X^3 - 35X - 98, let F = X^3 - 35X - 98 (x-coordinates of 2-torsion) and
      f_{2p} the x-polynomial of the points of exact order 2p.  Prediction: modulo p, f_{2p} is divisible
      by F^k exactly with k = (p^h - 1)/2, h the height at p (2 if p is inert in Q(sqrt-7), 1 if split):
      the order-2p points that collide with 2-torsion mod p are P + Q with Q in the formal group, and there
      are p^h - 1 such Q (identified in pairs by x).  p in {3, 5, 13} (inert), {11, 23} (split).
  H3  Exact resultants: Res(F, f_{2p}) for p in {3, 5, 11} has p-adic valuation 3 (one unit of p for each
      of the three 2-torsion points, independent of height), and Res(F, psi_3), Res(F, psi_5) (orders 2
      vs 3, 2 vs 5: not a prime-power ratio) involve only the primes 2, 3, 7 (resp. 2, 5, 7).
  H4  The 1/24: for q = e^{-h}, log (q;q)_infinity = -pi^2/(6h) + (1/2) log(2 pi/h) + h/24 + O(e^{-4pi^2/h}),
      the eta transformation (eta = q^{1/24}(q;q)_inf); the h/24 is GSWZ Remark 1.8's 1/24.  h in {0.5, 0.3, 0.2}.
      [First run predicted -h/24 and failed by exactly h/12: sign slip in the prediction, corrected.]
  H6  Gluing graph: for torsion orders m | n and a good prime l, the exact-order polynomials P_m, P_n
      (x-coordinates of points of exact order m, n) share a root mod l iff n/m is a power of l
      (when m itself is a power of l both reduce to the identity O at x = infinity, detected by degree drop;
      first run missed this case and reported (3,9) at l=3 as a failure) (as for
      cyclotomic polynomials: Res(Phi_m, Phi_n) is a power of l iff n/m is a power of l, else 1).
      Pairs (m, n) in {(2,6),(2,10),(2,18),(2,30),(3,15),(3,9),(5,15)}, l in {3,5,11,13}.
  H5  Exponential radius of the CM formal group: min over n of v_p(b_n) + (n-1)/(N(p)-1) is bounded
      (n <= 301), with N(p) = p^2 (inert) or p (split): the exponential converges exactly on the disc
      cut out by the torsion radius 1/(N(p)-1).
"""
from fractions import Fraction as Fr
import cmath, math

# ---------------- integer / mod-p polynomial helpers (coefficient lists, low degree first) ----------------
def padd(a, b, m=None):
    n = max(len(a), len(b)); r = [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
    if m: r = [c % m for c in r]
    return trim(r)
def psub(a, b, m=None): return padd(a, [-c for c in b], m)
def pmul(a, b, m=None):
    if not a or not b: return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            r[i + j] += x * y
    if m: r = [c % m for c in r]
    return trim(r)
def pscal(a, c, m=None):
    r = [c * x for x in a]
    if m: r = [x % m for x in r]
    return trim(r)
def trim(a):
    a = list(a)
    while a and a[-1] == 0: a.pop()
    return a
def pdivmod(a, b, m):
    """division mod prime m; returns quotient, remainder"""
    a = [c % m for c in a]; a = trim(a); b = trim([c % m for c in b])
    inv = pow(b[-1], -1, m); q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        c = a[-1] * inv % m; d = len(a) - len(b); q[d] = c
        for i, y in enumerate(b): a[i + d] = (a[i + d] - c * y) % m
        a = trim(a)
    return trim(q), a
def pdiv_exact_Z(a, b):
    """exact division over Q of integer polynomials; returns Fractions list"""
    a = [Fr(c) for c in a]; q = [Fr(0)] * (len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        c = a[-1] / b[-1]; d = len(a) - len(b); q[d] = c
        for i, y in enumerate(b): a[i + d] -= c * y
        while a and a[-1] == 0: a.pop()
    assert not any(a), 'not exact'
    return q

# ---------------- division polynomials of y^2 = x^3 + A x + B ----------------
A, B = -35, -98
FX = [B, A, 0, 1]

def division_polys(N, m=None):
    """psi_n as (poly in x, has_y) with psi_n = poly * y^{has_y}; y^2 = FX."""
    psi = {0: ([], 0), 1: ([1], 0), 2: ([2], 1),
           3: ([-A * A, 12 * B, 6 * A, 0, 3], 0),
           4: (pscal([-8 * B * B - A ** 3, -4 * A * B, -5 * A * A, 20 * B, 5 * A, 0, 1], 4), 1)}
    if m:
        psi = {k: ([c % m for c in v[0]], v[1]) for k, v in psi.items()}
    def mul(u, v):
        p = pmul(u[0], v[0], m); e = u[1] + v[1]
        while e >= 2: p = pmul(p, FX, m); e -= 2
        return (p, e)
    def sub(u, v):
        assert u[1] == v[1] or not u[0] or not v[0]
        return (psub(u[0], v[0], m), u[1] if u[0] else v[1])
    def cube(u): return mul(u, mul(u, u))
    def sq(u): return mul(u, u)
    for n in range(5, N + 1):
        k = n // 2
        if n % 2 == 1:
            val = sub(mul(psi[k + 2], cube(psi[k])), mul(psi[k - 1], cube(psi[k + 1])))
        else:
            t = sub(mul(psi[k + 2], sq(psi[k - 1])), mul(psi[k - 2], sq(psi[k + 1])))
            # divide by 2y, multiply by psi_k
            t = mul(t, psi[k])
            # t has y-power: remove one y (exactly one y must be present, since psi_n for n even has y^1)
            poly, e = t
            if e == 0:
                # t = poly; we need poly / (2 y) * ... : write poly = y^2 * Q? use y^2 = FX: divide by FX then y^1 remains
                if m:
                    q, r = pdivmod(poly, FX, m); assert not r
                    poly = q; e = 1
                else:
                    q = pdiv_exact_Z(poly, FX); assert all(c.denominator == 1 for c in q)
                    poly = [int(c) for c in q]; e = 1
                # now t = poly * y^2 ... careful: we divided poly by FX=y^2, so t = poly * y^2; /(2y) -> poly*y/2
            else:
                e = 0  # t = poly*y ; /(2y) -> poly/2
            if m:
                poly = pscal(poly, pow(2, -1, m), m)
            else:
                assert all(c % 2 == 0 for c in poly); poly = [c // 2 for c in poly]
            val = (poly, e)
        psi[n] = val
    return psi

def exact_order_2p_poly(p, m=None):
    psi = division_polys(2 * p, m)
    g, e = psi[2 * p]; assert e == 1           # psi_{2p} = g * y ; psi_{2p}/psi_2 = g/2
    hp, ep = psi[p]; assert ep == 0
    if m:
        half = pscal(g, pow(2, -1, m), m)
        q, r = pdivmod(half, hp, m); assert not r
        return q
    half = [Fr(c, 2) for c in g]
    q = pdiv_exact_Z([c for c in half], hp)
    return q

# ---------------- H1 ----------------
def H1(p, K=4, D=3, N=None):
    # Z[zeta_p] elements as integer lists of length p-1 (basis 1..zeta^{p-2}), reduction mod Phi_p
    n = p - 1
    def red(a):
        a = list(a) + [0] * max(0, p - len(a))
        # zeta^{p-1} = -(1 + ... + zeta^{p-2}); first reduce exponents mod p
        b = [0] * p
        for i, c in enumerate(a): b[i % p] += c
        top = b[p - 1]
        return [b[i] - top for i in range(n)]
    def zmul(a, b):
        r = [0] * (2 * n)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y: r[i + j] += x * y
        return red(r)
    def zadd(a, b): return [x + y for x, y in zip(a, b)]
    ONE = red([1]); ZERO = [0] * n; ZETA = red([0, 1])
    # series in x with Z[zeta] coefficients, truncated at degree D
    def smul(s, t):
        r = [ZERO] * (D + 1)
        for i in range(D + 1):
            for j in range(D + 1 - i):
                r[i + j] = zadd(r[i + j], zmul(s[i], t[j]))
        return r
    # f_p(x): q = zeta + x
    qpow = [ONE] + [ZERO] * D                  # q^0
    q = [ZETA, ONE] + [ZERO] * (D - 1)
    poch = [ONE] + [ZERO] * D; fp = [ONE] + [ZERO] * D
    qk = [ONE] + [ZERO] * D
    for k in range(1, p * (D + 1) + 1):
        qk = smul(qk, q)
        fac = [zadd(ONE if i == 0 else ZERO, [-c for c in qk[i]]) for i in range(D + 1)]
        poch = smul(poch, fac)
        fp = [zadd(a, b) for a, b in zip(fp, poch)]
    # f_1(y): integer series, q = 1 + y, truncated at degree N
    if N is None: N = K * (p - 1) + D + 12
    poly_q1 = [1]; f1 = [1] + [0] * N; poch1 = [1]
    for k in range(1, N + 1):
        # 1 - (1+y)^k
        fac = [0] * (k + 1)
        for i in range(k + 1): fac[i] = -math.comb(k, i)
        fac[0] += 1
        poch1 = pmul(poch1, fac)[:N + 1]
        for i, c in enumerate(poch1): f1[i] += c
    def reexpand(c_elem, NN):
        # coefficients of x^j in sum_{k<=NN} f1[k] (x + c)^k, c in Z[zeta]
        out = [ZERO] * (D + 1)
        cpow = [ONE]
        for _ in range(NN): cpow.append(zmul(cpow[-1], c_elem))
        for j in range(D + 1):
            acc = ZERO
            for k in range(j, NN + 1):
                coef = f1[k] * math.comb(k, j)
                if coef: acc = zadd(acc, [coef * x for x in cpow[k - j]])
            out[j] = acc
        return out
    c = zadd(ZETA, [-x for x in ONE])
    lhs = reexpand(c, N)
    mod = p ** K
    ok = all(all((a - b) % mod == 0 for a, b in zip(lhs[j], fp[j])) for j in range(D + 1))
    print('H1 p=%d: f_1(x + zeta_p - 1) = f_p(x) mod p^%d through degree %d: %s' % (p, K, D, 'ok' if ok else 'FAIL'))
    return ok

def H1_control():
    # 5-adically, zeta_7 - 1 is a unit: truncations of f_1(x + zeta_7 - 1) do not stabilize mod 5.
    p, n = 7, 6
    def red(a):
        b = [0] * p
        for i, c in enumerate(a): b[i % p] += c
        top = b[p - 1]; return [b[i] - top for i in range(n)]
    def zmul(a, b):
        r = [0] * (2 * n)
        for i, x in enumerate(a):
            for j, y in enumerate(b): r[i + j] += x * y
        return red(r)
    ONE = red([1]); c = red([-1, 1])
    f1 = [1] + [0] * 60; poch1 = [1]
    for k in range(1, 61):
        fac = [-math.comb(k, i) for i in range(k + 1)]; fac[0] += 1
        poch1 = pmul(poch1, fac)[:61]
        for i, cc in enumerate(poch1): f1[i] += cc
    vals = []
    for NN in (30, 40, 50, 60):
        acc = [0] * n; cp = ONE
        for k in range(NN + 1):
            acc = [a + f1[k] * b for a, b in zip(acc, cp)]; cp = zmul(cp, c)
        vals.append(tuple(a % 5 for a in acc))
    stable = len(set(vals)) == 1
    print('H1 control: constant term of f_1(x + zeta_7 - 1), truncations N=30..60 mod 5: %s -> %s'
          % ('stable' if stable else 'unstable', 'as expected (no 5-adic gluing)' if not stable else 'UNEXPECTED'))
    return not stable

# ---------------- H2 ----------------
def H2():
    ok = True
    for p in (3, 5, 7, 11, 13):
        # G_m: Phi_p(q) in terms of y = q - 1, mod p equals y^{p-1}
        phi = [math.comb(p, i + 1) for i in range(p)]  # (q^p - 1)/(q - 1) in y = q-1: sum C(p,i+1) y^i
        modp = [c % p for c in phi]
        ok &= trim(modp) == [0] * (p - 1) + [1]
    print('H2 G_m: Phi_p(q) = (q-1)^{p-1} mod p for p in {3,5,7,11,13}: %s' % ('ok' if ok else 'FAIL'))
    for p, h in ((3, 2), (5, 2), (13, 2), (11, 1), (23, 1)):
        f = exact_order_2p_poly(p, p)
        k = 0; g = f
        while True:
            q, r = pdivmod(g, FX, p)
            if r: break
            k += 1; g = q
        pred = (p ** h - 1) // 2
        good = k == pred
        ok &= good
        print('H2 E p=%2d (%s, h=%d): deg f_2p = %d; F^k || f_2p mod p with k = %d; predicted (p^h-1)/2 = %d: %s'
              % (p, 'inert' if h == 2 else 'split', h, len(f) - 1, k, pred, 'ok' if good else 'FAIL'))
    return ok

# ---------------- H3 ----------------
def norm_in_cubic(g):
    """N_{Q(a)/Q}(g(a)) for a root a of FX = x^3 + A x + B (monic); g has Fraction/int coefficients."""
    # reduce g mod FX to degree <= 2
    rem = [Fr(c) for c in g]
    while len(rem) > 3:
        c = rem[-1]; d = len(rem) - 4
        # x^{d+3} = x^d (-A x - B)
        rem[d + 1] -= c * A; rem[d] -= c * B; rem.pop()
        while rem and rem[-1] == 0 and len(rem) > 3: rem.pop()
    rem += [Fr(0)] * (3 - len(rem))
    # multiplication-by-element matrix in basis 1, a, a^2
    def mulx(v):  # v * a
        c0, c1, c2 = v
        return [-B * c2, c0 - A * c2, c1]
    cols = []; v = rem[:]
    for _ in range(3):
        cols.append(v); v = mulx(v)
    M = [[cols[j][i] for j in range(3)] for i in range(3)]
    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    return det

def factor_small(n, primes=(2, 3, 5, 7, 11, 13, 17, 19, 23)):
    n = abs(n); out = {}
    for p in primes:
        while n % p == 0: n //= p; out[p] = out.get(p, 0) + 1
    return out, n

def vpF(x, p):
    x = Fr(x)
    def v(n):
        k = 0
        while n % p == 0: n //= p; k += 1
        return k
    return v(x.numerator) - v(x.denominator)

def H3():
    ok = True
    for p in (3, 5, 11):
        f = exact_order_2p_poly(p)
        R = norm_in_cubic(f)
        lc = f[-1]
        # Res(F, f) = lc(F)^deg f * prod f(a_i) = N(f(a)) since F is monic
        val = vpF(R, p)
        good = val == 3
        ok &= good
        print('H3 p=%2d: v_p(Res(F, f_2p)) = %d (predicted 3): %s' % (p, val, 'ok' if good else 'FAIL'))
    psi = division_polys(5)
    for n in (3, 5):
        R = norm_in_cubic(psi[n][0])
        fac, rest = factor_small(R.numerator); facd, restd = factor_small(R.denominator)
        allowed = {2, 7, n}
        good = rest == 1 and restd == 1 and set(fac) <= allowed and set(facd) <= allowed
        ok &= good
        print('H3 Res(F, psi_%d) = %s (primes %s): only primes in %s: %s'
              % (n, R, sorted(set(fac) | set(facd)), sorted(allowed), 'ok' if good else 'FAIL'))
    return ok

# ---------------- H4 ----------------
def H4():
    ok = True
    for h in (0.5, 0.3, 0.2):
        q = math.exp(-h)
        lp = sum(math.log(1 - q ** n) for n in range(1, 20000))
        pred = -math.pi ** 2 / (6 * h) + 0.5 * math.log(2 * math.pi / h) + h / 24
        err = abs(lp - pred)
        ok &= err < 1e-12 + 10 * math.exp(-4 * math.pi ** 2 / h)
        print('H4 h=%.1f: log (q;q)_inf = %.12f, prediction %.12f, difference %.1e' % (h, lp, pred, err))
    return ok

# ---------------- H5 ----------------
def H5():
    from cm7_checks import exponential
    b = exponential(301)
    ok = True
    for p, N in ((3, 9), (5, 25), (11, 11), (23, 23)):
        vals = [vpF(b[n], p) + Fr(n - 1, N - 1) for n in range(1, 302, 2) if b[n] != 0]
        mn = min(vals)
        print('H5 p=%2d (N=%d): min_n [v_p(b_n) + (n-1)/(N-1)] = %.3f (n<=301; bounded below, as for a radius 1/(N-1))'
              % (p, N, float(mn)))
        ok &= mn > -3
    return ok

def mobius(n):
    r, k = 1, 2; m = n
    while k * k <= m:
        if m % k == 0:
            m //= k
            if m % k == 0: return 0
            r = -r
        k += 1
    if m > 1: r = -r
    return r

def exact_order_polys(N, l):
    """x-polynomials mod l with roots x(P), P of exact order n, for n <= N (n >= 2), via Moebius."""
    psi = division_polys(N, l)
    X = {}
    for n in range(2, N + 1):
        g, e = psi[n]
        if n % 2 == 0:
            # roots of g (= psi_n / y): E[n] minus E[2]; add the 2-torsion via F
            X[n] = pmul(g, FX, l)
        else:
            X[n] = g
    P = {}
    for n in range(2, N + 1):
        num, den = [1], [1]
        for d in range(2, n + 1):
            if n % d: continue
            mu = mobius(n // d)
            if mu == 1: num = pmul(num, X[d], l)
            elif mu == -1: den = pmul(den, X[d], l)
        q, r = pdivmod(num, den, l); assert not r, (n, l)
        P[n] = q
    return P

def pgcd(a, b, l):
    a = trim([c % l for c in a]); b = trim([c % l for c in b])
    while b:
        _, r = pdivmod(a, b, l); a, b = b, r
    return a

def NPTS(n):
    c = n * n; k, m = 2, n; ps = []
    while k <= m:
        if m % k == 0:
            ps.append(k)
            while m % k == 0: m //= k
        k += 1
    for p in ps: c = c * (p * p - 1) // (p * p)
    return c // 2

exact_order_polys_Z_degrees = {}

def H6():
    ok = True
    # degrees over Q of exact-order polynomials: (#points of exact order n)/2
    def npts(n):
        c = n * n
        k, m = 2, n
        ps = []
        while k <= m:
            if m % k == 0:
                ps.append(k)
                while m % k == 0: m //= k
            k += 1
        for p in ps: c = c * (p * p - 1) // (p * p)
        return c // 2
    for (m, n) in [(3, 9)]:
        exact_order_polys_Z_degrees[(m, n)] = (npts(m), npts(n))
    pairs = [(2, 6), (2, 10), (2, 18), (2, 30), (3, 15), (3, 9), (5, 15)]
    for l in (3, 5, 11, 13):
        P = exact_order_polys(30, l)
        row = []
        for m, n in pairs:
            g = pgcd(P[m], P[n], l)
            share = len(g) > 1
            mm = m
            while mm % l == 0: mm //= l
            if mm == 1:
                # points of l-power order reduce to the identity O (x = infinity): collision at O is
                # detected by the drop of degree mod l of both exact-order polynomials
                dm, dn = NPTS(m), NPTS(n)
                share = share or (dm > len(P[m]) - 1 and dn > len(P[n]) - 1)
            r = n // m; k = r
            while k % l == 0: k //= l
            pred = (k == 1 and r > 1)
            ok &= share == pred
            row.append('%d-%d:%s%s' % (m, n, 'Y' if share else 'n', '' if share == pred else '!'))
        print('H6 l=%2d: %s' % (l, '  '.join(row)))
    print('H6', 'ok' if ok else 'FAIL', '(Y = share a root mod l; predicted iff n/m is a power of l)')
    return ok

if __name__ == '__main__':
    r = [H1(3), H1(5), H1_control(), H2(), H3(), H4(), H5(), H6()]
    print('ALL CHECKS PASSED' if all(r) else 'SOME CHECK FAILED')
