r"""Computational checks for Paper 1 (habiro1_construction.tex).

Curve: Y^2 = X^3 - 35X - 98, CM by O_K, K = Q(omega), omega^2 = omega - 2 (Example 'the running example').
Exact arithmetic in O_K (no floating point).

R2  Claim (Example 'ex:frob'): the Frobenius element at the inert prime 3 is -3, and at p = (3 - 2 omega)
    (norm 11) it is 3 - 2 omega: the multiplication formula X o [pi] = A(X)/B(X), normalized by B(0) = 1,
    satisfies A == X^q and B == 1 mod p.  Control: 1 + 2 omega (generator of the conjugate prime) fails at p.
    Scope: these three elements only.
R3  Claim (Example 'ex:wdeg', Proposition 'prop:wdeg'): with T = -X/Y, the series [alpha]_F(T) is p-integral
    and its Weierstrass degree mod p is N(p)^{v_p(alpha)}.
    Scope: p = 3 with alpha = 2, 3, -3, 6, omega; p = (3 - 2 omega) with alpha = 3 - 2 omega, 1 + 2 omega, 11;
    series through T^24.

N1  Claim (Example 'ex:overlap' (1)): at 11 = P Pbar, P = (3 - 2 omega), the points of E[3 - 2 omega] \ 0 reduce to the
    origin mod P and to ten distinct points other than the origin mod Pbar; symmetrically for 1 + 2 omega.
    Scope: the split prime 11 only.
H2  Claim (Example 'ex:overlap' (2)): with F = X^3 - 35X - 98 and f_n the X-polynomial of the points of exact order n,
    F^k exactly divides f_{2p} mod p with k = (N(P) - 1)/2.  Scope: p = 3, 5, 13 (inert), 11, 23 (split).
H3  Claim (Example 'ex:overlap' (3)): v_p Res(F, f_{2p}) = 3 for p = 3, 5, 11; Res(F, psi_3), Res(F, psi_5) have
    prime factors in {2, 7} only.
H6  Claim (Example 'ex:overlap' (3)): f_m, f_n (origin included, detected by degree drop) share a root mod l iff
    n/m is a power of l.  Scope: (m, n) in (2,6),(2,10),(2,18),(2,30),(3,9),(3,15),(5,15); l in 3, 5, 11, 13.

M1  Claim (Example 'ex:thetarunning' (1)): g_{[alpha beta]} = [alpha]^* g_{[beta]} * g_{[alpha]}^{N beta}, g_{[alpha]} =
    alpha^2 B_alpha(X), as polynomials in X.  Scope: (omega, omegabar), (omega, 1+omega), (1+omega, omega),
    (sqrt-7, omega), (-3, omega).
M2  Claim (Example 'ex:thetarunning' (2)): pi^2 B_pi(X) == 1 mod p coefficientwise.  Scope: pi = -3, -5, 3 - 2 omega,
    -5 + 2 omega.
R1  Claim (Example 'ex:thetarunning' (3)): (theta(alpha z)/theta(z)^{N alpha})^2 = alpha^2 B_alpha(wp(z)) with c = 1,
    through z^28; fails for c = 0 unless alpha in Z.  Scope: alpha = omega, 1+omega, 2 omega, 2+omega, sqrt-7,
    3-2omega, 1+2omega, -3.
E1  Claim (Example 'ex:thetarunning' (3)): sum_{R in E[alpha] \ 0} wp(R) / (alpha^2 - N alpha) = 1 exactly.
    Scope: alpha = omega, omegabar, 1+omega, 2 omega, sqrt-7, 3 - 2 omega, 1 + 2 omega, 2 + omega.
G1  Claim (Example 'ex:thetarunning' (3)): c(Lambda) = (pi^2 / 3 w1^2) E2*(omega) = 1 numerically, for the lattice
    w1 O_K, which reproduces g2 = 140, g3 = 392.  Requires mpmath.

The implementations are in ehab_module_checks.py (M1, M2), ehab_equivariance_checks.py (E1),
ehab_degree_checks.py (G1) and ehab_ring_checks.py (R2, R3), ehab_number_ring_checks.py (N1) and habiro_checks.py
(H2, H3, H6), which this script runs.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ehab_ring_checks as rc
import ehab_number_ring_checks as nr
import habiro_checks as hc
import ehab_module_checks as mc
import ehab_equivariance_checks as eq
import ehab_degree_checks as dc

if __name__ == '__main__':
    g1 = dc.G1()
    ok = [rc.R2(), rc.R3(), nr.N1(), hc.H2(), hc.H3(), hc.H6(), mc.M1(), mc.M2(), rc.R1(), eq.E1(), g1[0] if isinstance(g1, tuple) else g1]
    print('ALL OK' if all(ok) else 'FAILED')
