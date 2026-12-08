r"""Checks for 'a home for the theta chains' (stepanov_home.tex).
Used in: Theta Chains, Example 3.7 (checks H1-H3).

Mode: exploratory, 2026-12-04.

Setting (the frame-product toy of elliptic_habiro.tex, Prop. 21): K = Q(omega), omega^2 = omega - 2, Lambda_E = O_K
(area A_E = Im omega), F = K(zeta), zeta = zeta_8, complex places tau_s: zeta -> zeta^s, s in {1,3,5,7}, trivial on K.
Frame u_k = zeta^k / (1 + sqrt-7), k = 0..7, m_k = 1, n = 1.

H1 (the lattice).  Lambda_A = {a in F (x) R : Tr_{F/K}(ubar_k a) in O_K for all k}, the lattice for which
   Theta(z) = prod_k theta(u_k^dag z) is quasi-periodic, z = (tau_s(a))_s.  It is the dual of the Z-span of the
   linear forms a -> coordinates of Tr_{F/K}(ubar_k a).  Claim tested: Lambda_A = ((1 - sqrt-7)/4) O_F.
H2 (the polarization).  By Parseval (Lean: IsResolution.sum_conj_mul), the Riemann form of Theta is
   H(z, w) = sum_tau z_tau conj(w_tau) / A_E, so E(a, b) = Im Tr_{F/K}(a bbar) / Im(omega) on Lambda_A.
   Compute the Gram matrix of E on a Z-basis of Lambda_A: integrality, determinant, elementary divisors.
   The degree of the polarization (= h^0 of the line bundle) is sqrt(det E).
H3 (the toy frame is a product).  u_{k+4} = -u_k, so (theta odd) Theta = +-prod_{k<4} theta(phi_k z)^2, and
   Phi = (phi_0, ..., phi_3): A -> E^4 is an isomorphism with E = 2 Phi^* E_std: the frame product of the toy is
   the square of a product of one-variable thetas in the coordinates x_k = phi_k(z).
Scope: this one frame.
"""
import sympy as sp

w, z = sp.symbols('w z')
MODW = w**2 - w + 2          # omega^2 = omega - 2
MODZ = z**4 + 1              # zeta_8

def red(e):
    e = sp.expand(e)
    e = sp.rem(sp.Poly(e, z), sp.Poly(MODZ, z)).as_expr()
    e = sp.rem(sp.Poly(sp.expand(e), w), sp.Poly(MODW, w)).as_expr()
    return sp.expand(e)

def conjF(e):   # complex conjugation: omega -> 1 - omega, zeta -> zeta^{-1} = -zeta^3
    return red(sp.expand(e).subs({w: 1 - w, z: -z**3}, simultaneous=True))

def tau(e, s):
    return red(sp.expand(e).subs(z, z**s))

def trFK(e):
    t = red(sum(tau(e, s) for s in (1, 3, 5, 7)))
    assert sp.Poly(t, z).degree() <= 0, t
    return t

def Kcoords(t):  # t in Q(omega) -> (x, y) with t = x + y omega
    p = sp.Poly(t, w)
    c = p.all_coeffs()[::-1] + [0, 0]
    return sp.Rational(c[0]), sp.Rational(c[1])

basis = [w**a * z**b for a in (0, 1) for b in range(4)]       # Z-basis of O_F = O_K[zeta_8]
sqrtm7 = 2 * w - 1                                            # sqrt(-7) = 2 omega - 1
inv1ps = None

def Finv_times(e, d):  # e / d for d in K: multiply by conj(d)/N(d)
    d = sp.sympify(d)
    dd = red(d * d.subs(w, 1 - w))
    return red(e * d.subs(w, 1 - w)) / dd

def H1_H2():
    u = [Finv_times(z**k, 1 + sqrtm7) for k in range(8)]
    ubar = [conjF(x) for x in u]
    # rows: for each k, the two O_K-coordinates of Tr(ubar_k a) as linear forms in the basis coordinates of a
    rows = []
    for k in range(8):
        xs, ys = [], []
        for bvec in basis:
            x, y = Kcoords(trFK(red(ubar[k] * bvec)))
            xs.append(x); ys.append(y)
        rows += [xs, ys]
    Mr = sp.Matrix(rows)                       # 16 x 8, rational
    # Z-span of rows: lattice R in Q^8; Lambda_A = dual lattice
    den = sp.ilcm(*[sp.Rational(x).q for x in Mr])
    Mi = (Mr * den).applyfunc(sp.Integer)
    from sympy.matrices.normalforms import hermite_normal_form
    Hn = hermite_normal_form(Mi.T).T           # rows generate the same Z-lattice (8 x 8 after HNF)
    Hn = sp.Matrix([list(Hn.row(i)) for i in range(Hn.rows) if any(Hn.row(i))])
    assert Hn.rows == 8, Hn.shape
    Rb = Hn / den                              # basis of R (rows)
    LamA = Rb.inv()                            # columns c with Rb c in Z^8: basis of the dual lattice
    lam = Finv_times(1 - sqrtm7, 4)            # claimed generator (1 - sqrt-7)/4
    # claimed lattice: lam * O_F, coordinates
    def coords(e):
        e = red(e); P = sp.Poly(e, w, z)
        return sp.Matrix([P.coeff_monomial(w**a * z**b) for a in (0, 1) for b in range(4)])
    Claim = sp.Matrix.hstack(*[coords(lam * b) for b in basis])
    T = LamA.inv() * Claim
    same = all(x.is_integer for x in T) and abs(T.det()) == 1
    print('H1 Lambda_A = ((1 - sqrt-7)/4) O_F:', same, '(index of claim in Lambda_A: %s)' % abs(T.det()))
    # H2: Gram matrix of E on Lambda_A basis
    elems = [sum(LamA[i, j] * basis[i] for i in range(8)) for j in range(8)]
    G = sp.zeros(8, 8)
    for i in range(8):
        for j in range(8):
            x, y = Kcoords(trFK(red(elems[i] * conjF(elems[j]))))
            G[i, j] = y                         # Im(x + y omega) / Im(omega) = y
    integral = all(g.is_integer for g in G)
    antisym = (G + G.T) == sp.zeros(8, 8)
    d = G.det()
    from sympy.matrices.normalforms import smith_normal_form
    S = smith_normal_form(G.applyfunc(sp.Integer), domain=sp.ZZ) if integral else None
    ed = sorted(abs(S[i, i]) for i in range(8)) if S is not None else None
    print('H2 E integral on Lambda_A: %s, alternating: %s, det E = %s, degree sqrt(det) = %s, elementary divisors %s'
          % (integral, antisym, d, sp.sqrt(d), ed))
    # H3: Phi = (phi_0, ..., phi_3), phi_k(a) = Tr(ubar_k a), maps Lambda_A onto O_K^4, and E = 2 Phi^* E_std
    print('H3 u_{k+4} = -u_k for all k:', all(red(u[k + 4] + u[k]) == 0 for k in range(4)))
    P = sp.zeros(8, 8)
    for j in range(8):
        for k in range(4):
            x, y = Kcoords(trFK(red(ubar[k] * elems[j])))
            P[2 * k, j], P[2 * k + 1, j] = x, y
    Pint = all(x.is_integer for x in P)
    # E_std on O_K^4 in coordinates (x_k + y_k omega): Im(a bbar)/Im(omega) for a = x + y w: E(1, w) = -1
    J1 = sp.Matrix([[0, -1], [1, 0]])
    Estd = sp.diag(*[J1] * 4)
    pull = P.T * Estd * P
    print('H3 Phi(Lambda_A) = O_K^4: integral %s, |det| = %s;  E == 2 Phi^* E_std: %s'
          % (Pint, abs(P.det()), G == 2 * pull))
    return same, integral, d, ed

if __name__ == '__main__':
    H1_H2()
