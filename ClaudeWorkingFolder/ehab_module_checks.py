r"""Checks that L = O(O) on the CM curve gives a Lambda_{O_K}-module over the elliptic Habiro ring.

Mode: exploratory, 2026-12-03.  Context: elliptic_habiro.tex, section 'Building the ring', modules.

Curve Y^2 = X^3 - 35X - 98, CM by O_K, K = Q(omega), omega^2 = omega - 2.  For alpha in O_K \ 0 let B_alpha be the
monic polynomial with roots X(R), R in E[alpha] \ 0, and A_alpha the numerator of X o [alpha] = A_alpha/B_alpha.
The candidate equivariant structure is phi_alpha: [alpha]^* L^2 -> L^{2 N alpha}, multiplication by
Psi_alpha := alpha^2 B_alpha(X) (= psi_alpha^2 for the Weil-normalized sigma, ehab_ring_checks.py R1).
M1 (cocycle = compatibility of the phi_alpha, needed for a Lambda-structure):
     Psi_{alpha beta} = Psi_beta o [alpha] * Psi_alpha^{N beta}, i.e. the exact polynomial identity
     alpha^{2 N beta - 2} B_alpha(X) sum_j b_j A_alpha^j B_alpha^{N beta - 1 - j} = B_{alpha beta}(X),  b_j = coeffs of B_beta.
     Pairs (alpha, beta) = (omega, omega-bar), (omega, 1+omega), (1+omega, omega), (sqrt-7, omega), (-3, omega).
M2 (Frobenius compatibility, needed for the Lambda-structure to be one): for a Frobenius element pi at P,
     Psi_pi == c_pi mod P coefficientwise in O_K[X], with c_pi = pi^2 B_pi(0) a P-unit; report c_pi mod P.
     Then phi_pi reduces to c_pi times the canonical isomorphism Frob^* L^2 = L^{2 NP}.
     pi = -3, -5 (inert), 3 - 2 omega (P | 11), -5 + 2 omega (P | 23) (split).
Exact arithmetic in K throughout.
"""
from fractions import Fraction as Fr
import ehab_equivariance_checks as eq
from ehab_equivariance_checks import K, ONE, ZERO, kadd, ksub, kmul, kdiv, knorm, iszero, mult_formula, vP

def pmul(a, b):
    r = [ZERO] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if iszero(x): continue
        for j, y in enumerate(b):
            r[i + j] = kadd(r[i + j], kmul(x, y))
    return r
def padd(a, b):
    n = max(len(a), len(b)); a = a + [ZERO] * (n - len(a)); b = b + [ZERO] * (n - len(b))
    return [kadd(x, y) for x, y in zip(a, b)]
def pscal(c, a): return [kmul(c, x) for x in a]
def ppow(a, n):
    r = [ONE]
    for _ in range(n): r = pmul(r, a)
    return r
def trim(a):
    while len(a) > 1 and iszero(a[-1]): a = a[:-1]
    return a

def AB(al):
    N, B = mult_formula(al)
    return N, list(mult_formula.A), list(B)

def M1():
    ok = True
    for (na, a), (nb, b) in ((('omega', K(0, 1)), ('omega-bar', K(1, -1))), (('omega', K(0, 1)), ('1+omega', K(1, 1))),
                             (('1+omega', K(1, 1)), ('omega', K(0, 1))), (('sqrt-7', K(-1, 2)), ('omega', K(0, 1))),
                             (('-3', K(-3)), ('omega', K(0, 1)))):
        Na, Aa, Ba = AB(a); Nb, Ab, Bb = AB(b)
        Nab, Aab, Bab = AB(kmul(a, b))
        S = [ZERO]
        for j, bj in enumerate(Bb):
            S = padd(S, pscal(bj, pmul(ppow(Aa, j), ppow(Ba, Nb - 1 - j))))
        a2 = kmul(a, a); c = ONE
        for _ in range(Nb - 1): c = kmul(c, a2)
        lhs = trim(pscal(c, pmul(Ba, S)))
        good = lhs == trim(Bab)
        ok &= good
        print('M1 alpha = %-8s beta = %-9s (N alpha beta = %2d): Psi_{alpha beta} = Psi_beta o [alpha] * Psi_alpha^{N beta}  %s'
              % (na, nb, Nab, 'ok' if good else 'FAIL'))
    return ok

def hensel(p):
    r0 = next(r for r in range(p) if (r * r + 7) % p == 0)
    M = p ** 30; rr = r0
    for _ in range(40): rr = (rr - (rr * rr + 7) * pow(2 * rr, -1, M)) % M
    return rr

def M2():
    ok = True
    for name, pi, p, r in (('-3', K(-3), 3, None), ('-5', K(-5), 5, None),
                           ('3-2omega', K(3, -2), 11, hensel(11)), ('-5+2omega', K(-5, 2), 23, hensel(23))):
        assert vP(pi, p, r) >= 1
        N, A, B = AB(pi)
        Psi = pscal(kmul(pi, pi), B)
        c = Psi[0]
        vc = vP(c, p, r)
        vrest = min(vP(x, p, r) for x in Psi[1:] if not iszero(x))
        # residue of c mod P: inert -> element of O_K/p = F_{p^2} as (a mod p, b mod p); split -> F_p via omega -> (1+r)/2
        if r is None:
            res = '(%d + %d omega) mod %d' % (c[0].numerator * pow(c[0].denominator, -1, p) % p,
                                            c[1].numerator * pow(c[1].denominator, -1, p) % p, p)
        else:
            w = (1 + r) * pow(2, -1, p) % p
            val = (c[0].numerator * pow(c[0].denominator, -1, p) + c[1].numerator * pow(c[1].denominator, -1, p) * w) % p
            res = '%d mod P' % val
        good = vc == 0 and vrest >= 1
        ok &= good
        print('M2 pi = %-10s (N P = %2d): v_P(c_pi) = %d, min v_P of the other coefficients of Psi_pi = %d; c_pi = %s  %s'
              % (name, N, vc, vrest, res, 'ok' if good else 'FAIL'))
    return ok

if __name__ == '__main__':
    r = [M1(), M2()]
    print('ALL CHECKS PASSED' if all(r) else 'SOME CHECK FAILED')
