"""Checks for Jugendtraum, Section on Borger--de Smit's Question 7 (cotangent spaces).

Claims tested
-------------
Q1  Over Q, real-cyclotomic context: for R((n)) = Z[mu_n]^sigma (sigma: q -> q^{-1}) and
    I_n = ker(evaluation at q = 1), the group I_n/I_n^2 is Z/n + Z/2 if 4 | n and Z/n otherwise.
    Exact integer computation (Smith normal form over Z), n <= 24.  Control: Z[mu_n] gives Z/n.
Q2  Local cotangent dimension d(a) = dim_k I/(I^2 + pi I), where
        B_a = O[[T]]/([pi^a]_F(T)),  A_a = B_a^G,  I = ker(A_a -> O, T -> 0),
    F the Lubin--Tate formal O-module of e(T) = pi T + T^q, and G a finite group of roots of
    unity in O acting by [zeta]_F.  p-adic computation (Smith normal forms over Z_p at
    working precision), for the local data occurring for imaginary quadratic fields:
      split 2 (O = Z_2, pi = 2, q = 2, G = +-1)               a <= 4
      inert 2 (O = Z_4, pi = 2, q = 4, G = +-1)               a <= 2
      ramified 2 (Q_2(sqrt-2), Q_2(sqrt-5), Q_2(sqrt-6) types,
                  q = 2, G = +-1)                              a <= 5
      Q(i) at 1+i (O = Z_2[i], pi = 1+i, q = 2, G = mu_4)      a <= 5
      Q(sqrt-3) at 2 (O = Z_4, pi = 2, q = 4, G = mu_6)        a <= 2
      Q(sqrt-3) at sqrt-3 (O = Z_3[w], pi = 1-w, q = 3, G = mu_6) a <= 3
      control p = 3, G = +-1 (O = Z_3, pi = 3, q = 3)          a <= 2
    Expected (Theorem D and the table after it): d(a) = 1 + #{j >= 1 : mu_{p^j} in G and
    v_pi(zeta_{p^j} - 1) < a}.
Q3  The Lubin--Tate series [zeta]_F computed by the recursion commutes with e(T) (to the
    working precision) in four of the cases above.
Q4  Orders in T of the reduction A_a/pi A_a inside k[[T]]/(T^(q^a)) (the set of leading
    exponents), for Q(sqrt-3) at sqrt-3 (a <= 3) and Q(i) at 1+i (a <= 4).  Expected
    (observed pattern, recorded in the paper as data): {0} u 6Z u {q^a - 1} below q^a for the
    first, {0} u 4Z u {q^a - 2, q^a - 1} below q^a for the second, for a >= 2 resp. a >= 3.

Method notes: [zeta]_F is computed mod T^(K q^a) and reduced modulo the monic polynomial
[pi^a](T) = e^{o a}(T); the truncation error lies in pi^K B_a, so p-adic valuations at or
above about K/e(O/Z_p) are treated as zero.  The case split 2 is the multiplicative group
(e(T) = 2T + T^2 = (1+T)^2 - 1), and its values agree with Q1 for n = 2^a.

Run: python3 jt_q7_checks.py   (sympy needed for Q1).  Prints ALL OK at the end.
"""
import sys
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from itertools import combinations_with_replacement


# ---------------------------------------------------------------- Q1 (exact, over Z)
def _mult_mu(a, b, n):
    c = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[(i + j) % n] += x * y
    return c


def cotangent_mu(n, invariant):
    """invariant factors (!= 1) of I/I^2 for Z[mu_n] or Z[mu_n]^sigma at q = 1"""
    B = []
    if invariant:
        for k in range(0, n // 2 + 1):
            v = [0] * n
            v[k] += 1
            if (-k) % n != k:
                v[(-k) % n] += 1
            B.append(v)
    else:
        for k in range(n):
            v = [0] * n
            v[k] = 1
            B.append(v)
    one = [1] + [0] * (n - 1)
    Ib = []
    for v in B:
        e = sum(v)
        w = [x - e * o for x, o in zip(v, one)]
        if any(w):
            Ib.append(w)
    if not Ib:
        return []
    Imat = sp.Matrix(Ib).T
    r = Imat.shape[1]
    prods = [_mult_mu(Ib[a], Ib[b], n) for a, b in combinations_with_replacement(range(r), 2)]
    P = sp.Matrix(prods).T
    C = (Imat.T * Imat).inv() * Imat.T * P
    assert Imat * C == P and all(x.is_integer for x in C)
    S = smith_normal_form(C.T, domain=sp.ZZ)
    d = [abs(S[i, i]) for i in range(min(S.shape))]
    return sorted(x for x in d if x != 1)


def check_Q1(nmax=24):
    ok = True
    for n in range(1, nmax + 1):
        full = cotangent_mu(n, False)
        inv = cotangent_mu(n, True)
        exp_full = [] if n == 1 else [n]
        exp_inv = ([2, n] if n % 4 == 0 else exp_full)
        good = (full == exp_full and inv == sorted(exp_inv))
        ok &= good
        print(f"Q1 n={n:2d}  Z[mu_n]: {full}   Z[mu_n]^sigma: {inv}   {'ok' if good else 'FAIL'}")
    return ok


# ---------------------------------------------------------------- p-adic helpers
class Ring:
    """O = Z_p (minpoly None) or Z_p[x]/(x^2 + c1 x + c0); elements are tuples mod p^M."""

    def __init__(s, p, M, minpoly=None):
        s.p, s.M, s.mod = p, M, p ** M
        s.mp = minpoly
        s.r = 1 if minpoly is None else 2

    def el(s, a0, a1=0):
        return (a0 % s.mod,) if s.r == 1 else (a0 % s.mod, a1 % s.mod)

    def add(s, a, b): return tuple((x + y) % s.mod for x, y in zip(a, b))
    def sub(s, a, b): return tuple((x - y) % s.mod for x, y in zip(a, b))
    def zero(s): return s.el(0)
    def one(s): return s.el(1)

    def mul(s, a, b):
        if s.r == 1:
            return ((a[0] * b[0]) % s.mod,)
        c0, c1 = s.mp
        t0 = a[0] * b[0]; t1 = a[0] * b[1] + a[1] * b[0]; t2 = a[1] * b[1]
        return ((t0 - c0 * t2) % s.mod, (t1 - c1 * t2) % s.mod)

    def conj(s, a):
        if s.r == 1:
            return a
        c0, c1 = s.mp
        return ((a[0] - c1 * a[1]) % s.mod, (-a[1]) % s.mod)

    def div(s, a, b):
        if s.r == 1:
            num, nb = a, b[0]
        else:
            num, nb = s.mul(a, s.conj(b)), s.mul(b, s.conj(b))[0]
        nb %= s.mod
        v = 0
        while nb % s.p == 0:
            nb //= s.p; v += 1
        pk = s.p ** v
        assert all(x % pk == 0 for x in num), "inexact division"
        num = tuple(x // pk for x in num)
        inv = pow(nb, -1, s.mod)
        return tuple((x * inv) % s.mod for x in num)


def showp(R, x, N):
    m = R.p ** N; h = m // 2
    return tuple((c % m) if (c % m) < h else (c % m) - m for c in x)


def ser_mul(R, f, g, D):
    h = [R.zero()] * D
    for i, a in enumerate(f):
        if any(a):
            for j in range(min(len(g), D - i)):
                if any(g[j]):
                    h[i + j] = R.add(h[i + j], R.mul(a, g[j]))
    return h


def ser_compose(R, f, g, D):
    res = [R.zero()] * D
    pw = [R.one()] + [R.zero()] * (D - 1)
    for k in range(min(len(f), D)):
        if k > 0:
            pw = ser_mul(R, pw, g, D)
        if any(f[k]):
            for j in range(D):
                if any(pw[j]):
                    res[j] = R.add(res[j], R.mul(f[k], pw[j]))
    return res


def LT_endo(R, pi, q, zeta, D):
    """[zeta]_F mod T^D for the Lubin--Tate group of e(T) = pi T + T^q:
    the unique series with leading term zeta T and e o [zeta] = [zeta] o e."""
    E = [[R.zero()] * D for _ in range(D)]
    E[0][0] = R.one()
    for k in range(1, D):
        prev, cur = E[k - 1], E[k]
        for n in range(D):
            a = prev[n]
            if any(a):
                if n + 1 < D: cur[n + 1] = R.add(cur[n + 1], R.mul(a, pi))
                if n + q < D: cur[n + q] = R.add(cur[n + q], a)
    g = [R.zero()] * D
    g[1] = zeta
    P = [None] + [[R.zero()] * D for _ in range(q)]
    P[1] = g
    pin = pi
    for n in range(2, D):
        for m in range(2, q + 1):
            s = R.zero()
            for j in range(1, n):
                if any(P[m - 1][j]) and any(g[n - j]):
                    s = R.add(s, R.mul(P[m - 1][j], g[n - j]))
            P[m][n] = s
        rhs = R.zero()
        for k in range(1, n):
            if any(g[k]) and any(E[k][n]):
                rhs = R.add(rhs, R.mul(g[k], E[k][n]))
        pin = R.mul(pin, pi)
        g[n] = R.div(R.sub(rhs, P[q][n]), R.sub(pi, pin))
    return g


def poly_mod(R, f, P):
    f = list(f); d = len(P) - 1
    for i in range(len(f) - 1, d - 1, -1):
        c = f[i]
        if any(c):
            for j in range(d + 1):
                if any(P[j]):
                    f[i - d + j] = R.sub(f[i - d + j], R.mul(c, P[j]))
    f = f[:d]
    return f + [R.zero()] * (d - len(f))


def pmul(R, f, g, P):
    h = [R.zero()] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if any(a):
            for j, b in enumerate(g):
                if any(b):
                    h[i + j] = R.add(h[i + j], R.mul(a, b))
    return poly_mod(R, h, P)


def val(x, p, cap):
    if x == 0: return cap
    v = 0
    while x % p == 0 and v < cap:
        x //= p; v += 1
    return v


def smith(A, p, M, zcap):
    """U A V = diag(p^d_1, ..., p^d_k, 0, ...); entries of valuation >= zcap count as 0."""
    mod = p ** M
    m = len(A); n = len(A[0]) if m else 0
    A = [[x % mod for x in row] for row in A]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    diag = []; k = 0
    while k < min(m, n):
        best = None
        for i in range(k, m):
            for j in range(k, n):
                v = val(A[i][j], p, zcap)
                if v < zcap and (best is None or v < best[0]):
                    best = (v, i, j)
                    if v == 0: break
            if best and best[0] == 0: break
        if best is None: break
        v, i, j = best
        A[k], A[i] = A[i], A[k]; U[k], U[i] = U[i], U[k]
        for row in A: row[k], row[j] = row[j], row[k]
        for row in V: row[k], row[j] = row[j], row[k]
        pv = p ** v
        ui = pow((A[k][k] // pv) % mod, -1, mod)
        A[k] = [(x * ui) % mod for x in A[k]]; U[k] = [(x * ui) % mod for x in U[k]]
        for i2 in range(m):
            if i2 != k and A[i2][k] % mod:
                c = (A[i2][k] // pv) % mod
                A[i2] = [(x - c * y) % mod for x, y in zip(A[i2], A[k])]
                U[i2] = [(x - c * y) % mod for x, y in zip(U[i2], U[k])]
        for j2 in range(n):
            if j2 != k and A[k][j2] % mod:
                c = (A[k][j2] // pv) % mod
                for row in A: row[j2] = (row[j2] - c * row[k]) % mod
                for row in V: row[j2] = (row[j2] - c * row[k]) % mod
        diag.append(v); k += 1
    return diag, U, V, k


def transpose(A): return [list(r) for r in zip(*A)]


def kernel(A, p, M, zcap):
    diag, U, V, k = smith(A, p, M, zcap)
    n = len(A[0])
    return [[V[i][j] for i in range(n)] for j in range(k, n)]


def coords(Bcols, S, p, M, zcap):
    mod = p ** M
    diag, U, V, k = smith(transpose(Bcols), p, M, zcap)
    r = len(Bcols)
    assert k == r
    out = []
    for s in S:
        y = [sum(U[i][t] * s[t] for t in range(len(s))) % mod for i in range(len(U))]
        assert all(val(y[i], p, zcap) >= zcap - 5 for i in range(r, len(y))), "not in span"
        z = []
        for i in range(r):
            pv = p ** diag[i]
            assert y[i] % pv == 0, "not in lattice"
            z.append((y[i] // pv) % mod)
        out.append([sum(V[i][j] * z[j] for j in range(r)) % mod for i in range(r)])
    return out


def quotient_invariants(Lb, Sgens, p, M, zcap):
    C = coords(Lb, Sgens, p, M, zcap)
    diag, U, V, k = smith(transpose(C), p, M, zcap)
    return [d for d in diag if d > 0] + ['inf'] * (len(Lb) - k)


def local_d(p, mp, pi, q, zetas, a, f, e, K=48):
    """d(a) = dim_k I/(I^2 + pi I) for A_a = (O[[T]]/[pi^a])^G; f = residue degree of O/Z_p,
    e = ramification index of O/Z_p."""
    M = K + 60; zcap = K // e - 6
    R = Ring(p, M, mp); r = R.r
    piE = R.el(*pi)
    D0 = q ** a
    ev = [R.zero()] * (q + 1); ev[1] = piE; ev[q] = R.add(ev[q], R.one())
    P = [R.zero(), R.one()]
    for _ in range(a):
        P = ser_compose(R, ev, P + [R.zero()] * (D0 + 1 - len(P)), D0 + 1)
    P = P[:D0 + 1]
    gens = [poly_mod(R, LT_endo(R, piE, q, R.el(*z), D0 * K), P) for z in zetas]
    xs = [R.el(1)] if r == 1 else [R.el(1), R.el(0, 1)]
    flat = lambda poly: [c[t] for c in poly for t in range(r)]
    unflat = lambda v: [tuple(v[j * r + t] for t in range(r)) for j in range(D0)]
    n = D0 * r
    rows = []
    for gr in gens:
        pows = [[R.one()] + [R.zero()] * (D0 - 1)]
        for j in range(1, D0):
            pows.append(pmul(R, pows[-1], gr, P))
        cols = [flat([R.mul(xs[t], c) for c in pows[j]]) for j in range(D0) for t in range(r)]
        Mg = transpose(cols)
        for i in range(n):
            Mg[i][i] = (Mg[i][i] - 1) % R.mod
        rows += Mg
    inv = kernel(rows, p, M, zcap)
    comb = kernel([[v[t] for v in inv] for t in range(r)], p, M, zcap)
    Ib = [[sum(c[k] * inv[k][i] for k in range(len(inv))) % R.mod for i in range(n)] for c in comb]
    Ip = [unflat(v) for v in Ib]
    I2 = [flat(pmul(R, Ip[i], Ip[j], P)) for i in range(len(Ib)) for j in range(i, len(Ib))]
    piI = [flat([R.mul(piE, c) for c in poly]) for poly in Ip]
    cot = quotient_invariants(Ib, I2 + piI, p, M, zcap)
    assert all(x == 1 for x in cot)
    assert len(cot) % f == 0
    return len(cot) // f


CASES = [
    # name, p, minpoly, pi, q, generators of G, f, e, [(zeta exponents p^j: v_pi(zeta-1))], amax
    ("split 2, G=+-1",            2, None,   (2,),   2, [(-1,)],         1, 1, [1],    4),
    ("inert 2, G=+-1",            2, (1, 1), (2, 0), 4, [(-1, 0)],       2, 1, [1],    2),
    ("ramified Q2(sqrt-2), G=+-1", 2, (2, 0), (0, 1), 2, [(-1, 0)],       1, 2, [2],    5),
    ("ramified Q2(sqrt-5), G=+-1", 2, (5, 0), (1, 1), 2, [(-1, 0)],       1, 2, [2],    5),
    ("ramified Q2(sqrt-6), G=+-1", 2, (6, 0), (0, 1), 2, [(-1, 0)],       1, 2, [2],    5),
    ("Q(i) at 1+i, G=mu4",         2, (1, 0), (1, 1), 2, [(0, 1)],        1, 2, [2, 1], 6),
    ("Q(sqrt-3) at 2, G=mu6",      2, (1, 1), (2, 0), 4, [(0, -1), (-1, 0)], 2, 1, [1], 2),
    ("Q(sqrt-3) at sqrt-3, G=mu6", 3, (1, 1), (1, -1), 3, [(0, -1), (-1, 0)], 1, 2, [1], 4),
    ("control p=3, G=+-1",         3, None,   (3,),   3, [(-1,)],         1, 1, [],     2),
]


def expected_d(a, thresholds):
    if a == 0:
        return 0
    return 1 + sum(1 for c in thresholds if c < a)


def check_Q2():
    ok = True
    for name, p, mp, pi, q, z, f, e, thr, amax in CASES:
        for a in range(1, amax + 1):
            K = 48 if q ** a <= 16 else 30
            d = local_d(p, mp, pi, q, z, a, f, e, K=K)
            ex = expected_d(a, thr)
            ok &= (d == ex)
            print(f"Q2 {name:30s} a={a}: d={d} expected {ex}  {'ok' if d == ex else 'FAIL'}", flush=True)
    return ok


def check_Q3():
    ok = True
    for name, p, mp, pi, q, zeta in [("Z4", 2, (1, 1), (2, 0), 4, (-1, 0)),
                                     ("Z2[i]", 2, (1, 0), (1, 1), 2, (0, 1)),
                                     ("Z2[sqrt-2]", 2, (2, 0), (0, 1), 2, (-1, 0)),
                                     ("Z3[w]", 3, (1, 1), (1, -1), 3, (0, -1))]:
        R = Ring(p, 200, mp); D = 30
        g = LT_endo(R, R.el(*pi), q, R.el(*zeta), D)
        ev = [R.zero()] * D; ev[1] = R.el(*pi); ev[q] = R.add(ev[q], R.one())
        lhs = ser_compose(R, ev, g, D); rhs = ser_compose(R, g, ev, D)
        good = all(showp(R, R.sub(x, y), 100) == (0,) * R.r for x, y in zip(lhs, rhs))
        ok &= good
        print(f"Q3 {name}: e o [zeta] = [zeta] o e mod T^{D}, p^100: {'ok' if good else 'FAIL'}")
    return ok


def leading_orders(p, mp, pi, q, zetas, a, e, K=48):
    """leading T-exponents of the reduction mod pi of B_a^G (residue field F_p, r = 2)"""
    M = K + 60; zcap = K // e - 6
    R = Ring(p, M, mp); r = R.r; piE = R.el(*pi); D0 = q ** a
    ev = [R.zero()] * (q + 1); ev[1] = piE; ev[q] = R.add(ev[q], R.one())
    P = [R.zero(), R.one()]
    for _ in range(a):
        P = ser_compose(R, ev, P + [R.zero()] * (D0 + 1 - len(P)), D0 + 1)
    P = P[:D0 + 1]
    gens = [poly_mod(R, LT_endo(R, piE, q, R.el(*z), D0 * K), P) for z in zetas]
    xs = [R.el(1), R.el(0, 1)]
    flat = lambda poly: [c[t] for c in poly for t in range(r)]
    rows = []
    for gr in gens:
        pows = [[R.one()] + [R.zero()] * (D0 - 1)]
        for j in range(1, D0):
            pows.append(pmul(R, pows[-1], gr, P))
        cols = [flat([R.mul(xs[t], c) for c in pows[j]]) for j in range(D0) for t in range(r)]
        Mg = transpose(cols)
        for i in range(D0 * r):
            Mg[i][i] = (Mg[i][i] - 1) % R.mod
        rows += Mg
    inv = kernel(rows, p, M, zcap)
    # reduction O -> F_p: the generator x of O is = 1 mod pi in both cases used here
    vecs = [[(v[2 * j] + v[2 * j + 1]) % p for j in range(D0)] for v in inv]
    piv = {}
    for v in vecs:
        v = v[:]
        while True:
            nz = [i for i, x in enumerate(v) if x]
            if not nz:
                break
            o = nz[0]
            if o in piv:
                b = piv[o]
                c = v[o] * pow(b[o], -1, p) % p
                v = [(x - c * y) % p for x, y in zip(v, b)]
            else:
                piv[o] = v
                break
    return sorted(piv), D0


def check_Q4():
    ok = True
    for a in (2, 3):
        o, Q = leading_orders(3, (1, 1), (1, -1), 3, [(0, -1), (-1, 0)], a, 2)
        ex = sorted({0} | {x for x in range(6, Q, 6)} | {Q - 1})
        ok &= (o == ex)
        print(f"Q4 Q(sqrt-3) at sqrt-3 a={a}: orders {o} expected {ex}  {'ok' if o == ex else 'FAIL'}")
    for a in (3, 4):
        o, Q = leading_orders(2, (1, 0), (1, 1), 2, [(0, 1)], a, 2)
        ex = sorted({0} | {x for x in range(4, Q, 4)} | {Q - 2, Q - 1})
        ok &= (o == ex)
        print(f"Q4 Q(i) at 1+i a={a}: orders {o} expected {ex}  {'ok' if o == ex else 'FAIL'}")
    return ok


if __name__ == "__main__":
    results = [check_Q1(), check_Q3(), check_Q2(), check_Q4()]
    print("ALL OK" if all(results) else "SOME CHECK FAILED")
    sys.exit(0 if all(results) else 1)
