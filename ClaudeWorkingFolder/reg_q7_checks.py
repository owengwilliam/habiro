"""[exploratory] R3: elliptic analogue of the GSWZ Dwork condition at split primes.
Used in: Theta Chains, Section 7.2, and Regulator, Observation 3.7 (run with REG_INERT=1; REG_INERT_COUPLING=1 adds all coupling degrees (p^e+1)p^j at once: the inert-prime ansatz with monomial corrections, solver solve_affine); Regulator paper.

Curve E: y^2 = x^3 - 35x - 98 (CM by O_K, K = Q(sqrt-7)).  Torsion divisor beta = 2(Q) - 2(-Q),
Q a 4-torsion point with x(Q) = 7 + 4 sqrt7 (halving the 2-torsion point (7,0)); F_beta = l_Q / l_{-Q}
(tangent lines), regular and equal to 1 at the origin.  g(z) = log F_beta in the formal logarithm z.

GSWZ analogue of the Pochhammer expansion (Euler-Maclaurin with shift 1/2, polar part omitted):
    N(z) = sum_n c_n z^n,   c_n = -B_{n+1}(1/2)/(n+1) * [z^n] g.
At a prime p split in K, p-adically with Q in E(Q_p), the Frobenius-normalized generator pi of the
prime above p (Tr pi = a_p, v(pi) = 1 in the chosen embedding) fixes Q, the Frobenius lift is z -> pi z,
and the Dwork expression is
    D(z) = N(pi z) - p N(z) = sum_n c_n (pi^n - p) z^n.
Test: valuations of the coefficients of D(z(t)) in the integral formal parameter t = -x/y.
Prediction P1 (reg_design.md): all coefficients of t^n, n >= 1, have v_p >= 1 (GSWZ (21): log in (p/x)R[[x]]),
possibly after a polar correction c/z.
Control: the same with the shift 1/2 replaced by 0 (B_{n+1}(0)), and a non-normalized pi (pi-bar).
Run: python3 reg_q7_checks.py [p] [DEG]
"""
import sys
from fractions import Fraction as Fr

P = int(sys.argv[1]) if len(sys.argv) > 1 else 29
DEG = int(sys.argv[2]) if len(sys.argv) > 2 else 40
PREC = 80
MOD = P ** PREC
A4, A6 = -35, -98


def vp_int(n):
    if n == 0:
        return 10 ** 9
    v = 0
    while n % P == 0:
        n //= P
        v += 1
    return v


class Pa:
    """p-adic number p^v * u, u an integer unit mod P^PREC (or zero)."""
    __slots__ = ('v', 'u')

    def __init__(self, v, u):
        if u % MOD == 0:
            self.v, self.u = 10 ** 9, 0
            return
        while u % P == 0:
            u //= P
            v += 1
        self.v, self.u = v, u % MOD

    @staticmethod
    def of(q):
        q = Fr(q)
        if q == 0:
            return Pa(0, 0)
        a, b = q.numerator, q.denominator
        va, vb = vp_int(a), vp_int(b)
        a //= P ** va
        b //= P ** vb
        return Pa(va - vb, a * pow(b, -1, MOD))

    def iszero(self):
        return self.u == 0

    def __add__(s, o):
        if s.iszero(): return o
        if o.iszero(): return s
        if s.v <= o.v:
            return Pa(s.v, s.u + o.u * P ** (o.v - s.v))
        return o + s

    def __neg__(s):
        return Pa(s.v, -s.u) if not s.iszero() else s

    def __sub__(s, o):
        return s + (-o)

    def __mul__(s, o):
        if s.iszero() or o.iszero():
            return Pa(0, 0)
        return Pa(s.v + o.v, s.u * o.u)

    def inv(s):
        return Pa(-s.v, pow(s.u, -1, MOD))

    def __truediv__(s, o):
        return s * o.inv()


ZERO, ONE = Pa(0, 0), Pa(0, 1)


def sqrt_p(a):
    """Square root of a p-adic unit integer mod P^PREC (Hensel)."""
    a %= MOD
    r = next((r for r in range(1, P) if (r * r - a) % P == 0), None)
    if r is None:
        return None
    for _ in range(PREC.bit_length() + 2):
        r = (r - (r * r - a) * pow(2 * r, -1, MOD)) % MOD
    return r


# ---------- power series (lists of Pa), truncated at degree DEG ----------
def smul(f, g, D=DEG):
    h = [ZERO] * (D + 1)
    for i, a in enumerate(f[:D + 1]):
        if a.iszero(): continue
        for j, b in enumerate(g[:D + 1 - i]):
            if b.iszero(): continue
            h[i + j] = h[i + j] + a * b
    return h


def sadd(f, g):
    return [a + b for a, b in zip(f, g)]


def sscal(c, f):
    return [c * a for a in f]


def slog1p(u, D=DEG):
    """log(1 + u) for u with zero constant term."""
    res = [ZERO] * (D + 1)
    pw = u[:]
    for k in range(1, D + 1):
        c = Pa.of(Fr((-1) ** (k + 1), k))
        res = sadd(res, sscal(c, pw))
        pw = smul(pw, u, D)
        if all(a.iszero() for a in pw): break
    return res


def scompose(f, g, D=DEG):
    """f(g(t)), g with zero constant term."""
    res = [ZERO] * (D + 1)
    pw = [ONE] + [ZERO] * D
    for k in range(D + 1):
        if not f[k].iszero():
            res = sadd(res, sscal(f[k], pw))
        pw = smul(pw, g, D)
    return res


def sinvert(f, D=DEG):
    """compositional inverse of f = t + ..."""
    g = [ZERO, ONE] + [ZERO] * (D - 1)
    for n in range(2, D + 1):
        c = scompose(f, g, D)[n]
        g[n] = g[n] - c
    return g


# ---------- formal group of y^2 = x^3 + A4 x + A6 (integral) ----------
def formal_group(D):
    # w = t^3 + A4 t w^2 + A6 w^3, as exact integer series to degree D + 6
    M = D + 8
    w = [0] * (M + 1)
    w[3] = 1
    for _ in range(M):
        w2 = [0] * (M + 1)
        for i, a in enumerate(w):
            if a:
                for j, b in enumerate(w[:M + 1 - i]):
                    if b: w2[i + j] += a * b
        w3 = [0] * (M + 1)
        for i, a in enumerate(w2):
            if a:
                for j, b in enumerate(w[:M + 1 - i]):
                    if b: w3[i + j] += a * b
        new = [0] * (M + 1)
        new[3] = 1
        for i in range(M):
            new[i + 1] += A4 * w2[i]
        for i in range(M + 1):
            new[i] += A6 * w3[i]
        if new == w: break
        w = new
    # 1/w = t^{-3} (1/(w/t^3)); x = t/w, y = -1/w as Laurent series: store t^2 x and t^3 y
    W = [Fr(a) for a in w[3:]]  # w/t^3
    invW = [Fr(0)] * len(W)
    invW[0] = Fr(1)
    for n in range(1, len(W)):
        invW[n] = -sum(W[k] * invW[n - k] for k in range(1, n + 1))
    t2x = invW  # x = t^{-2} * invW
    t3y = [-a for a in invW]  # y = -t^{-3} * invW
    return t2x, t3y


def admissible_c(Dt, pol, nmin=-1):
    """All c in Q_p (as a finite set of classes) with v(Dt_n + c pol_n) >= 1 for every n >= nmin listed.
    Dt, pol: dicts n -> Pa.  Returns (L, k, list of c mod p^k as integers u with c = p^L u)."""
    ns = [n for n in Dt if not (Dt[n].iszero() and pol[n].iszero())]
    pols = [pol[n].v for n in ns if not pol[n].iszero()]
    if not pols:
        return None
    m = min(pols)
    dmin = min([Dt[n].v for n in ns if not Dt[n].iszero()] + [1])
    L = min(dmin, 1) - max(pols)
    k = (1 - m) - L
    if k <= 0:
        k = 1
    # digit-by-digit search: constraint n only depends on c mod p^(1 - v(pol_n)) (absolute precision)
    need = {n: (1 - pol[n].v) if not pol[n].iszero() else None for n in ns}
    sols = []

    def ok_upto(c, prec):
        for n in ns:
            if need[n] is None:
                if Dt[n].v < 1: return False
            elif need[n] <= prec:
                if (Dt[n] + c * pol[n]).v < 1: return False
        return True

    def dfs(u, j):
        if len(sols) > 5: return
        prec = L + j
        c = Pa(L, u) if u else ZERO
        if not ok_upto(c, prec): return
        if j == k:
            sols.append(u); return
        for d in range(P):
            dfs(u + d * P ** j, j + 1)
    dfs(0, 0)
    return L, k, sols


def solve_affine(Dt, cols, nrange):
    """Is there x in Q_p^r with v(Dt_n + sum_i x_i cols[i][n]) >= 1 for all n in nrange?
    Scales unknowns so that they are p-adic integers, reduces to a linear system mod p^K and solves it
    by p-adic Gaussian elimination.  Returns (solvable, scale exponents)."""
    r = len(cols)
    # scale x_i = p^{L_i} X_i with X_i integral: L_i = 1 - max over n of (- v(col_i[n]))... choose L_i = 1 - min_n v(col_i[n]) - B
    vmin_D = min([Dt[n].v for n in nrange if not Dt[n].iszero()] + [1])
    Ls = []
    for col in cols:
        vs = [col[n].v for n in nrange if not col[n].iszero()]
        Ls.append(min(vmin_D, 1) - max(vs) if vs else 0)
    rows = []
    for n in nrange:
        entries = [cols[i][n] * Pa(Ls[i], 1) for i in range(r)]
        vals = [e.v for e in entries if not e.iszero()] + ([Dt[n].v] if not Dt[n].iszero() else [])
        if not vals:
            continue
        rows.append((entries, Dt[n]))
    if not rows:
        return True, Ls
    vlow = min(min([e.v for e in ent if not e.iszero()] + [d.v if not d.iszero() else 10 ** 9]) for ent, d in rows)
    shift = -vlow if vlow < 0 else 0
    K = 1 + shift
    MODK = P ** K
    def toint(x):
        if x.iszero(): return 0
        e = x.v + shift
        assert e >= 0
        return (x.u * P ** e) % MODK if e < K else 0
    A = [[toint(e) for e in ent] for ent, d in rows]
    b = [(-toint(d)) % MODK for ent, d in rows]
    # solve A X = b mod p^K (X integral): elimination by minimal valuation pivots
    m = len(A)
    A = [row[:] + [bb] for row, bb in zip(A, b)]
    col_used = []
    rowi = 0
    def vp_mod(x):
        x %= MODK
        if x == 0: return K
        v = 0
        while x % P == 0: x //= P; v += 1
        return v
    for _ in range(r):
        best = None
        for i in range(rowi, m):
            for j in range(r):
                if j in col_used: continue
                v = vp_mod(A[i][j])
                if v < K and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None: break
        v, i, j = best
        A[rowi], A[i] = A[i], A[rowi]
        piv = A[rowi][j]
        u = (piv // P ** v) % MODK
        uinv = pow(u, -1, MODK)
        for i2 in range(m):
            if i2 == rowi: continue
            f = A[i2][j]
            if f % MODK == 0: continue
            assert vp_mod(f) >= v
            mult = ((f // P ** v) * uinv) % MODK
            A[i2] = [(a - mult * c) % MODK for a, c in zip(A[i2], A[rowi])]
        col_used.append(j)
        rowi += 1
    # remaining rows: need rhs 0 mod p^K; pivot rows: need rhs divisible by p^v (solvable for X_j)
    for i in range(rowi, m):
        if A[i][r] % MODK != 0:
            return False, Ls
    for i in range(rowi):
        j = col_used[i]
        if vp_mod(A[i][r]) < vp_mod(A[i][j]):
            return False, Ls
    return True, Ls


def main_inert():
    """Inert prime: Frobenius lift z -> (+-p) z, norm p^2; g = an integral series in t over Z_p."""
    t2x, t3y = formal_group(DEG + 4)
    X = [Pa.of(a) for a in t2x[:DEG + 4]]
    Y = [Pa.of(a) for a in t3y[:DEG + 4]]
    invY = [ZERO] * (DEG + 4)
    invY[0] = Y[0].inv()
    for n in range(1, DEG + 4):
        acc = ZERO
        for k in range(1, n + 1):
            acc = acc + Y[k] * invY[n - k]
        invY[n] = -(acc * invY[0])
    dX = [Pa.of(i) * X[i] for i in range(len(X))]
    numw = [Pa.of(-2) * X[i] + dX[i] for i in range(len(X))]
    om = sscal(Pa.of(Fr(1, 2)), smul(numw, invY, DEG + 3))
    z_t = [ZERO] + [om[n - 1] / Pa.of(n) for n in range(1, DEG + 1)]
    z_t = sscal(z_t[1].inv(), z_t)
    t_z = sinvert(z_t)
    from sympy import bernoulli, Rational
    g_t = [ZERO] * (DEG + 1)
    g_t[1] = ONE; g_t[3] = Pa.of(2); g_t[4] = ONE
    import os, random
    inp = os.environ.get('REG_INERT_INPUT', '')
    if inp.startswith('logunit'):
        seed = int(inp[7:] or 0)
        random.seed(seed)
        Fs = [ZERO] * (DEG + 1)
        if seed:
            for n in range(1, DEG + 1):
                Fs[n] = Pa.of(random.randint(0, 10 ** 6))
        else:
            Fs[1] = ONE
        g_t = slog1p(Fs)
        print('   INPUT: g = log F, F integral unit series (seed %d)' % seed)
    elif inp.startswith('mono'):
        g_t = [ZERO] * (DEG + 1)
        g_t[int(inp[4:])] = ONE
        print('   INPUT: g = t^%s' % inp[4:])
    g_z = scompose(g_t, t_z)
    Z = z_t[1:] + [ZERO]
    invZ = [ZERO] * (DEG + 1)
    invZ[0] = Z[0].inv()
    for n in range(1, DEG + 1):
        acc = ZERO
        for k in range(1, n + 1):
            acc = acc + Z[k] * invZ[n - k]
        invZ[n] = -(acc * invZ[0])
    for sgn in (-1, 1):
        PI = Pa.of(sgn * P)
        c = [ZERO] * (DEG + 1)
        for n in range(1, DEG + 1):
            B = Fr(str(bernoulli(n + 1, Rational(1, 2))))
            if B == 0 or g_z[n].iszero(): continue
            c[n] = Pa.of(-B / (n + 1)) * g_z[n]
        Dz = [ZERO] * (DEG + 1)
        pin = ONE
        for n in range(1, DEG + 1):
            pin = pin * PI
            Dz[n] = c[n] * (pin - Pa.of(P * P))
        Dt = scompose(Dz, z_t)
        pol = [(PI.inv() - Pa.of(P * P)) * invZ[n + 1] for n in range(DEG)] + [ZERO]
        cval = ZERO
        for _ in range(12):
            bad = next((n for n in range(1, DEG + 1) if not Dt[n].iszero() and Dt[n].v < 1), None)
            if bad is None or pol[bad].iszero(): break
            d2 = -(Dt[bad] / pol[bad])
            Dt = [Dt[n] + d2 * pol[n] for n in range(DEG + 1)]
            cval = cval + d2
        vals = [(n, Dt[n].v) for n in range(1, DEG + 1) if not Dt[n].iszero()]
        badl = [(n, v) for n, v in vals if v < 1]
        # rescaled-coordinate test (Lean normal form): z = varpi z', v(varpi) = 1/(p^2-1);
        # D in z-coefficients Dz_n; in z' the coefficient has valuation v(Dz_n) + n/(p^2-1).
        from fractions import Fraction as _F
        rho = _F(1, P * P - 1)
        resc = [(n, _F(Dz[n].v) + n * rho) for n in range(1, DEG + 1) if not Dz[n].iszero()]
        worst = sorted(resc, key=lambda x: x[1])[:6]
        print('   RESCALED z = varpi z\': min over n of v(Dz_n) + n/(p^2-1) = %s at n = %s; worst %s'
              % (worst[0][1] if worst else None, worst[0][0] if worst else None, [(n, str(v)) for n, v in worst]))
        print('inert p=%d, Frobenius lift z -> %+d p z: greedy c with v=%s; coefficients with v<1 after greedy c: %s'
              % (P, sgn, cval.v if not cval.iszero() else None, badl[:10]))
        Dt0 = scompose(Dz, z_t)
        Dd = {n: Dt0[n] for n in range(1, DEG)}
        Dd[0] = ZERO
        Dd[-1] = ZERO
        pd = {n: pol[n] for n in range(1, DEG)}
        pd[0] = pol[0]
        pd[-1] = (PI.inv() - Pa.of(P * P)) * invZ[0]
        res = admissible_c(Dd, pd)
        print('   exhaustive search: c = p^L u, u mod p^k: L=%d k=%d, admissible classes: %s' % (res[0], res[1], res[2]))
        # extended ansatz: polar constant c/z plus free multiples of z^k for k in a set S (Frobenius-twisted: coefficient ((+-p)^k - p^2))
        nr = list(range(1, DEG - 1))
        def zk_col(kk):
            ser = [ZERO] * (DEG + 1)
            ser[kk] = PI ** kk if False else ONE
            pk = ONE
            for _ in range(kk): pk = pk * PI
            ser[kk] = pk - Pa.of(P * P)
            return scompose(ser, z_t)
        polcol = {n: pol[n] for n in range(DEG)}
        Slist = [[], [P + 1], [P], [P + 2], [P + 1, 2 * (P + 1)], [P - 1], [2, P + 1], [P + 1, 2 * P + 1]]
        if os.environ.get('REG_INERT_COUPLING'):
            # coupling degrees (p^e + 1) p^j of the Lean normal form, e odd, within the degree range
            cd = sorted({(P ** e + 1) * P ** j for e in (1, 3) for j in range(4) if (P ** e + 1) * P ** j <= DEG - 2})
            Slist = [cd]
        for S in Slist:
            cols = [polcol] + [zk_col(kk) for kk in S if kk <= DEG]
            okk, Ls = solve_affine(Dt0, cols, nr)
            print('   ansatz c/z + span{z^k : k in %s}: solvable = %s (scales %s)' % (S, okk, Ls))


def main_gm():
    """Validation on the multiplicative group: q = 1 + t, z = log q, Frobenius z -> p z, zeta in mu_{p-1}
    (Teichmueller lift, fixed by Frobenius).  Input g = log(1 - zeta q) - log(1 - zeta).  GSWZ predict the
    polar constant +-D_p(zeta) with p^-2 D_p(zeta) = li_{2,p}(zeta)/(zeta - 1) mod p (GSWZ Prop 3.2, zeta^p = zeta)."""
    # z(t) = log(1 + t)
    z_t = [ZERO] + [Pa.of(Fr((-1) ** (n + 1), n)) for n in range(1, DEG + 1)]
    t_z = sinvert(z_t)
    Z = z_t[1:] + [ZERO]
    invZ = [ZERO] * (DEG + 1)
    invZ[0] = Z[0].inv()
    for n in range(1, DEG + 1):
        acc = ZERO
        for k in range(1, n + 1):
            acc = acc + Z[k] * invZ[n - k]
        invZ[n] = -(acc * invZ[0])
    from sympy import bernoulli, Rational, primitive_root
    g0 = primitive_root(P)
    for ex in (1, 2, 3):
        zr = pow(g0, ex, P)
        # Teichmueller lift
        zeta = zr
        for _ in range(PREC + 2):
            zeta = pow(zeta, P, MOD)
        Zt = Pa(0, zeta)
        one_m = ONE - Zt
        coef = -(Zt / one_m)          # log(1 - zeta(1+t)) - log(1 - zeta) = log(1 + coef * t)
        u = [ZERO] * (DEG + 1); u[1] = coef
        g_t = slog1p(u)
        g_z = scompose(g_t, t_z)
        PI = Pa.of(P)
        c = [ZERO] * (DEG + 1)
        for n in range(1, DEG + 1):
            B = Fr(str(bernoulli(n + 1, Rational(1, 2))))
            if B == 0 or g_z[n].iszero(): continue
            c[n] = Pa.of(-B / (n + 1)) * g_z[n]
        Dz = [ZERO] * (DEG + 1)
        pin = ONE
        for n in range(1, DEG + 1):
            pin = pin * PI
            Dz[n] = c[n] * (pin - Pa.of(P))
        Dt0 = scompose(Dz, z_t)
        pol = [(PI.inv() - Pa.of(P)) * invZ[n + 1] for n in range(DEG)] + [ZERO]
        Dd = {n: Dt0[n] for n in range(1, DEG)}
        Dd[0] = ZERO; Dd[-1] = ZERO
        pd = {n: pol[n] for n in range(0, DEG)}
        pd[-1] = (PI.inv() - Pa.of(P)) * invZ[0]
        res = admissible_c(Dd, pd)
        # prediction: p^2 li_{2,p}(zeta)/(zeta - 1) mod p^3
        li = sum(pow(zeta, k, MOD) * pow(k * k, -1, MOD) for k in range(1, P)) % MOD
        pred = Pa(2, li * pow((zeta - 1) % MOD, -1, MOD))
        if res and res[2]:
            cfit = Pa(res[0], res[2][0])
            d1 = (cfit - pred); d2 = (cfit + pred)
            print('GM p=%d zeta=Teich(%d): fitted c v=%d; v(c - pred)=%s, v(c + pred)=%s (pred = p^2 li2p/(zeta-1))'
                  % (P, zr, cfit.v, d1.v, d2.v))
        else:
            print('GM p=%d zeta=Teich(%d): NO admissible c' % (P, zr))


def main():
    s7 = sqrt_p(-7)
    r7 = sqrt_p(7)
    if s7 is None or r7 is None:
        print('p=%d: need sqrt(-7) and sqrt(7) in Q_p' % P); return
    # a_p and the Frobenius-normalized pi
    npts = 1 + sum(1 for X in range(P) for Y in range(P) if (Y * Y - (X ** 3 + A4 * X + A6)) % P == 0)
    ap = P + 1 - npts
    # pi = (ap + b sqrt-7)/2 with ap^2 + 7 b^2 = 4p
    b2 = Fr(4 * P - ap * ap, 7)
    b = int(round(float(b2) ** 0.5))
    assert b * b == b2
    cands = [Pa.of(Fr(ap, 2)) + Pa.of(Fr(sg * b, 2)) * Pa(0, s7) for sg in (1, -1)]
    pi = [c for c in cands if c.v == 1][0]
    pibar = [c for c in cands if c.v == 0][0]
    print('p=%d a_p=%d, pi has v=1' % (P, ap))
    # 4-torsion point Q with x = 7 + 4 sqrt7 (either sign whose y lies in Q_p)
    Q = None
    for sg in (1, -1):
        xq = (7 + sg * 4 * r7) % MOD
        y2 = (xq ** 3 + A4 * xq + A6) % MOD
        yq = sqrt_p(y2) if y2 % P else None
        if yq is not None:
            Q = (Pa(0, xq), Pa(0, yq)); break
    if Q is None:
        print('no 4-torsion point over Q_p with that x'); return
    xQ, r = Q
    u = (Pa.of(3) * xQ * xQ + Pa.of(A4)) / Pa.of(2)
    # series in t: X = t^2 x, Y = t^3 y (integral)
    t2x, t3y = formal_group(DEG + 4)
    X = [Pa.of(a) for a in t2x[:DEG + 4]]
    Y = [Pa.of(a) for a in t3y[:DEG + 4]]
    # A/(r y) = (r^2 + u (x - xQ)) / (r y) = t * (r^2 t^2 + u (X - xQ t^2)) / (r Y)
    num = [ZERO] * (DEG + 4)
    for i in range(DEG + 4):
        num[i] = u * X[i]
    num[2] = num[2] + r * r - u * xQ
    invY = [ZERO] * (DEG + 4)
    invY[0] = Y[0].inv()
    for n in range(1, DEG + 4):
        acc = ZERO
        for k in range(1, n + 1):
            acc = acc + Y[k] * invY[n - k]
        invY[n] = -(acc * invY[0])
    ratio = sscal(r.inv(), smul(num, invY, DEG + 3))
    a_over = [ZERO] + ratio[:DEG]  # times t
    g_t = sadd(slog1p(sscal(Pa.of(-1), a_over)), sscal(Pa.of(-1), slog1p(a_over)))
    # formal log z(t) = integral of omega, omega = dx / (2y) = (x'(t)/(2 y(t))) dt
    # x = t^{-2} X, x' = -2 t^{-3} X + t^{-2} X'; y = t^{-3} Y => x'/(2y) = (-2X + t X')/(2Y)
    dX = [Pa.of(i) * X[i] for i in range(len(X))]
    numw = [Pa.of(-2) * X[i] + dX[i] for i in range(len(X))]
    om = sscal(Pa.of(Fr(1, 2)), smul(numw, invY, DEG + 3))
    z_t = [ZERO] + [om[n - 1] / Pa.of(n) for n in range(1, DEG + 1)]
    lead = z_t[1]
    z_t = sscal(lead.inv(), z_t)  # normalize so z = t + ...
    t_z = sinvert(z_t)
    import os, random
    if os.environ.get('REG_CONTROL') == 'random':
        # control: a random series in t with integral coefficients, odd in z after composition
        random.seed(7)
        h_z = [ZERO] * (DEG + 1)
        for n in range(1, DEG + 1, 2):
            h_z[n] = Pa.of(random.randint(1, 10 ** 6))
        g_t = scompose(h_z, z_t)  # integral in z, not in t
        print('   CONTROL: random odd series with integral z-coefficients')
    elif os.environ.get('REG_CONTROL', '').startswith('mono'):
        nmono = int(os.environ['REG_CONTROL'][4:])
        g_t = [ZERO] * (DEG + 1)
        g_t[nmono] = ONE
        print('   INPUT: g = t^%d' % nmono)
    elif os.environ.get('REG_CONTROL', '').startswith('logunit'):
        # g = log F for an integral unit series F = 1 + a1 t + a2 t^2 + ... (random, seeded)
        seed = int(os.environ['REG_CONTROL'][7:] or 0)
        random.seed(seed)
        Fs = [ZERO] * (DEG + 1)
        for n in range(1, (DEG + 1) if seed else 2):
            Fs[n] = Pa.of(random.randint(0, 10 ** 6))
        if not seed:
            Fs[1] = ONE
        g_t = slog1p(Fs)
        print('   INPUT: g = log F, F integral unit series (seed %d)' % seed)
    elif os.environ.get('REG_CONTROL') == 'rest':
        g_t = g_t[:]
        g_t[1] = ZERO
        print('   CONTROL: log F minus its linear term')
    elif os.environ.get('REG_CONTROL') == 'linonly':
        a1 = g_t[1]
        g_t = [ZERO] * len(g_t)
        g_t[1] = a1
        print('   CONTROL: linear term of log F only')
    elif os.environ.get('REG_CONTROL') == 'perturb1':
        g_t = g_t[:]
        print('   [t^1] log F = unit*p^%d' % g_t[1].v)
        g_t[1] = g_t[1] + ONE
        print('   CONTROL: log F perturbed by t^1')
    elif os.environ.get('REG_CONTROL') == 'perturb':
        g_t = g_t[:]
        g_t[3] = g_t[3] + ONE
        print('   CONTROL: log F perturbed by t^3')
    g_z = scompose(g_t[:DEG + 1], t_z)
    # Bernoulli polynomials at 1/2 and 0
    from sympy import bernoulli, Rational
    for shift_lab, shift in (('1/2', Rational(1, 2)), ('0 (control)', 0)):
        alts = [('pi (normalized)', pi), ('p (control)', Pa.of(P)), ('2 pi (control)', Pa.of(2) * pi),
                ('pi + p^2 (control)', pi + Pa.of(P * P))]
        for pilab, PI in alts:
            c = [ZERO] * (DEG + 1)
            for n in range(1, DEG + 1):
                B = Fr(str(bernoulli(n + 1, shift)))
                if B == 0 or g_z[n].iszero(): continue
                c[n] = Pa.of(-B / (n + 1)) * g_z[n]
            Dz = [ZERO] * (DEG + 1)
            pin = ONE
            for n in range(1, DEG + 1):
                pin = pin * PI
                Dz[n] = c[n] * (pin - Pa.of(P))
            Dt = scompose(Dz, z_t)
            # polar correction c (1/PI - p) / z(t): 1/z = t^{-1} / Z, Z = z/t
            Z = z_t[1:] + [ZERO]
            invZ = [ZERO] * (DEG + 1)
            invZ[0] = Z[0].inv()
            for n in range(1, DEG + 1):
                acc = ZERO
                for k in range(1, n + 1):
                    acc = acc + Z[k] * invZ[n - k]
                invZ[n] = -(acc * invZ[0])
            pol = [(PI.inv() - Pa.of(P)) * invZ[n + 1] for n in range(DEG)] + [ZERO]  # coeff of t^n, n >= 0
            # choose c to kill the first coefficient of negative valuation (if any), then re-test
            first = next((n for n in range(1, DEG + 1) if not Dt[n].iszero() and Dt[n].v < 1), None)
            cval = ZERO
            if first is not None and not pol[first].iszero():
                cval = -(Dt[first] / pol[first])
                Dt = [Dt[n] + cval * pol[n] for n in range(DEG + 1)]
            if not cval.iszero():
                print('   polar constant c chosen to fix t^%d: v_p(c) = %d' % (first, cval.v))
                # successive corrections c -> c + delta at later failures (a single c overall)
                for _ in range(10):
                    second = next((n for n in range(1, DEG + 1) if not Dt[n].iszero() and Dt[n].v < 1), None)
                    if second is None or pol[second].iszero():
                        break
                    d2 = -(Dt[second] / pol[second])
                    print('   failure at t^%d (v(pol)=%d): correct c by delta with v=%d' % (second, pol[second].v, d2.v))
                    Dt = [Dt[n] + d2 * pol[n] for n in range(DEG + 1)]
                    cval = cval + d2
            Dt0 = scompose(Dz, z_t)
            Dd = {n: Dt0[n] for n in range(1, DEG)}
            Dd[0] = ZERO
            Dd[-1] = ZERO
            pd = {n: pol[n] for n in range(0, DEG)}
            pd[-1] = (PI.inv() - Pa.of(P)) * invZ[0]
            res = admissible_c(Dd, pd)
            print('   exhaustive search: c = p^L u, u mod p^k: L=%d k=%d, admissible classes: %s' % (res[0], res[1], res[2][:3]))
            if pilab.startswith('pi (') and res[2] and shift_lab.startswith('1/2'):
                cfit = Pa(res[0], res[2][0])
                gam = g_z[P - 2]
                ratio = (cfit / (Pa.of(P * P) * gam)) if not gam.iszero() else None
                hasse = ap % P
                print('   FINITE-DILOG TEST: v(gamma_{p-2}) = %s; (c/p^2)/gamma_{p-2} mod p = %s; a_p mod p = %d; pibar mod p = %d'
                      % (gam.v, (ratio.u % P if ratio is not None and ratio.v == 0 else ('v=%d' % ratio.v if ratio is not None else None)), hasse, pibar.u % P if pibar.v == 0 else -1))
            if pilab.startswith('pi (') and res[2]:
                u0 = res[2][0]
                vv = 0
                while u0 and u0 % P == 0: u0 //= P; vv += 1
                print('   CLASS c = %d^%d * %d (mod %d^%d), v(c) = %d' % (P, res[0] + vv, u0 % P ** (res[1] - vv), P, res[0] + res[1], res[0] + vv))
            okk, _ = solve_affine(Dt0, [{n: pol[n] for n in range(DEG)}], list(range(1, DEG - 1)))
            print('   linear solver (c only): solvable = %s' % okk)
            vals = [(n, Dt[n].v) for n in range(1, DEG + 1) if not Dt[n].iszero()]
            bad = [(n, v) for n, v in vals if v < 1]
            print('shift %-12s %-16s: min v over t^n (n<=%d) = %s; coefficients with v<1: %s'
                  % (shift_lab, pilab, DEG, min(v for _, v in vals) if vals else None, bad[:8]))
    # also report valuations of the raw N-coefficients in t for orientation
    vN = [c_.v for c_ in g_z[1:12]]
    print('v_p of [z^n] g, n=1..11:', vN)


if __name__ == '__main__':
    import os
    if os.environ.get('REG_GM'):
        main_gm()
    elif os.environ.get('REG_INERT'):
        main_inert()
    else:
        main()
