"""flat_check.py -- tests the claim (referee item C3) that the levels D_n(A) of
Construction Definition 11.1 are not flat for relative dimension g = 2.

Local model: the formal group G_m-hat^2 over Z_p (coordinates x, y; [p] acts by
x -> (1+x)^p - 1, y -> (1+y)^p - 1).  Near the origin, for a prime above p, the
ideal of D_p is m^{p-1} * I_p, where m = (x, y) and I_p is the ideal of the
p-torsion (A[k] is etale at the origin for k < p, so its ideal is m there).

We compare:
  generic length = dim_Q  Q[x,y]/J   (J = m^{p-1} I_p; all its zeros reduce to the origin)
  special length = dim_Fp Fp[x,y]/J  (J reduced mod p)
A finite flat Z_p-module has equal generic and special lengths; a strict
inequality special > generic means Z_p[x,y]/J has p-torsion, i.e. the level is
not flat.  The local argument in the referee report predicts
  special - generic = (p-1)(p-2)/2  (for any 2-dim formal group: only uses that
  [p]^* of the coordinates is a regular sequence in m^p mod p).
Also checks n = 2 (p = 2) where no defect is predicted.
Scope: p in {2, 3, 5, 7}.
"""
import itertools, sys
from sympy import symbols, groebner, expand, Poly, GF, QQ

x, y = symbols('x y')

def monomial_basis_dim(J_gens, domain):
    G = groebner(J_gens, x, y, order='grevlex', domain=domain)
    lead = [Poly(g, x, y).monoms(order='grevlex')[0] for g in G.exprs]
    # count standard monomials (finite since J is zero-dimensional)
    bound = 4 * max(a + b for a, b in lead) + 4
    cnt = 0
    for a in range(bound):
        for b in range(bound):
            if not any(a >= l[0] and b >= l[1] for l in lead):
                cnt += 1
    return cnt

def check(p):
    I = [expand((1 + x)**p - 1), expand((1 + y)**p - 1)]
    mpow = [x**i * y**(p - 1 - i) for i in range(p)]  # generators of m^{p-1}
    J = [expand(a * b) for a in mpow for b in I]
    gen = monomial_basis_dim(J, QQ)
    spec = monomial_basis_dim(J, GF(p))
    pred = (p - 1) * (p - 2) // 2
    return gen, spec, pred

if __name__ == '__main__':
    for p in [2, 3, 5, 7]:
        gen, spec, pred = check(p)
        from math import comb
        gen_pred = comb(p + 1, 2) + p * p - 1
        print(f"p={p}: generic={gen} (predicted {gen_pred}), special={spec}, "
              f"defect={spec-gen} (predicted {pred})")
