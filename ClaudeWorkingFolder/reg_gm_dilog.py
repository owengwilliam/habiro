"""reg_gm_dilog.py -- tests, on the multiplicative group, whether the polar constant c produced by
the Regulator paper's pipeline (Definition def:re-local with G_m in place of E) equals the GSWZ polar
coefficient D_p(zeta) = Li_2(zeta) (Coleman; log zeta = 0 for a root of unity) to the full precision
to which c is determined, not only modulo p^3 (Regulator Prop. 3.6 / GSWZ Prop. 3.2).

Setup (as reg_q7_checks.main_gm): q = 1 + t, z = log q, Frobenius z -> p z, zeta a Teichmueller lift
in mu_{p-1}, input g = log(1 - zeta q) - log(1 - zeta), shift 1/2.  The pipeline returns the class of
c modulo p^(L+k).  Independently,
   Li_2^{(p)}(zeta) := sum_{p not | n} zeta^n / n^2  (p-adically: integral of x^{-2} over Z_p^x
   against the measure mu_zeta(a + p^N Z_p) = zeta^a / (1 - zeta^{p^N}))
is computed by a Riemann sum at level p^N (error O(p^N)), and, since zeta^p = zeta,
   D_p(zeta) = Li_2(zeta) = Li_2^{(p)}(zeta) / (1 - p^{-2}).
Claim tested: c = +-D_p(zeta) modulo p^(L+k).
Scope: p in {13, 29}, three roots of unity each; DEG and N as in the run line.
Status: [exploratory].
Run: python3 reg_gm_dilog.py p DEG N
"""
import sys
p_arg = int(sys.argv[1]); deg_arg = int(sys.argv[2]); N = int(sys.argv[3])
sys.argv = [sys.argv[0], str(p_arg), str(deg_arg)]
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import reg_q7_checks as R
from fractions import Fraction as Fr

P, DEG, MOD = R.P, R.DEG, R.MOD
Pa, ZERO, ONE = R.Pa, R.ZERO, R.ONE


def fitted_c(zeta):
    z_t = [ZERO] + [Pa.of(Fr((-1) ** (n + 1), n)) for n in range(1, DEG + 1)]
    t_z = R.sinvert(z_t)
    Z = z_t[1:] + [ZERO]
    invZ = [ZERO] * (DEG + 1)
    invZ[0] = Z[0].inv()
    for n in range(1, DEG + 1):
        acc = ZERO
        for k in range(1, n + 1):
            acc = acc + Z[k] * invZ[n - k]
        invZ[n] = -(acc * invZ[0])
    from sympy import bernoulli, Rational
    Zt = Pa(0, zeta)
    coef = -(Zt / (ONE - Zt))
    u = [ZERO] * (DEG + 1); u[1] = coef
    g_z = R.scompose(R.slog1p(u), t_z)
    PI = Pa.of(P)
    c = [ZERO] * (DEG + 1)
    for n in range(1, DEG + 1):
        B = Fr(str(bernoulli(n + 1, Rational(1, 2))))
        if B == 0 or g_z[n].iszero():
            continue
        c[n] = Pa.of(-B / (n + 1)) * g_z[n]
    Dz = [ZERO] * (DEG + 1)
    pin = ONE
    for n in range(1, DEG + 1):
        pin = pin * PI
        Dz[n] = c[n] * (pin - Pa.of(P))
    Dt0 = R.scompose(Dz, z_t)
    pol = [(PI.inv() - Pa.of(P)) * invZ[n + 1] for n in range(DEG)] + [ZERO]
    Dd = {n: Dt0[n] for n in range(1, DEG)}
    Dd[0] = ZERO; Dd[-1] = ZERO
    pd = {n: pol[n] for n in range(0, DEG)}
    pd[-1] = (PI.inv() - Pa.of(P)) * invZ[0]
    return R.admissible_c(Dd, pd)


def coleman_li2(zeta):
    MODN = P ** (N + 4)
    s = 0
    for a in range(1, P ** N):
        if a % P:
            s = (s + pow(zeta, a, MODN) * pow(a * a, -1, MODN)) % MODN
    lip = (s * pow((1 - zeta) % MODN, -1, MODN)) % MODN       # Li_2^{(p)}(zeta) mod p^N
    # D_p = Li_2 = lip / (1 - p^-2) = p^2 lip / (p^2 - 1)
    return Pa(2, (lip * pow(P * P - 1, -1, MODN)) % MODN)


if __name__ == '__main__':
    from sympy import primitive_root
    g0 = primitive_root(P)
    for ex in (1, 2, 3):
        zr = pow(g0, ex, P)
        zeta = zr
        for _ in range(R.PREC + 2):
            zeta = pow(zeta, P, MOD)
        res = fitted_c(zeta)
        D = coleman_li2(zeta)
        if not res or not res[2]:
            print('p=%d zeta=Teich(%d): no admissible c' % (P, zr)); continue
        L, k, sols = res
        cfit = Pa(L, sols[0])
        prec = L + k
        d1, d2 = (cfit - D), (cfit + D)
        print('p=%d zeta=Teich(%d): c known mod p^%d (v(c)=%d, %d class(es)); v(c - D_p)=%s, v(c + D_p)=%s; D_p known mod p^%d'
              % (P, zr, prec, cfit.v, len(sols), d1.v if not d1.iszero() else 'inf', d2.v if not d2.iszero() else 'inf', N + 2), flush=True)
