r"""tc_glue_p11.py -- Theta Chains, Section 7.1, item (1).

Curve E: Y^2 = X^3 - 35X - 98, K = Q(sqrt -7), the split prime p = 11, and pi = 2 - sqrt(-7) with
v_11(pi) = 1 in the chosen embedding. Let P be a non-zero point of E[pi]; T(P) is a root of [pi](T)/T,
an Eisenstein polynomial of degree 10 over Z_11, found by Hensel's lemma.

Claim checked: (theta'/theta)_11(P) = e*_1(P), where the left side is the value at T = T(P) of the logarithmic
z-derivative of the 11-adically integral series theta_1(z(T)), and e*_1(P) = -(1/11) sum_{k=1}^{9} slope(kP, P)
is the value at P of the Eisenstein function zeta(z) - eta(z) (chord identity). The script prints the
11-adic valuation of the difference, which grows with the working precision (about 14 at DEG = 150, PREC = 50),
and of each side (-1/10). As a control it repeats the comparison for c = 0; since theta_c and theta_1 differ by
exp((1 - c) z^2/2) and the 11-adic logarithm vanishes at torsion points, the c = 0 value converges to the same
limit, slowly: the test does not distinguish normalizations.

Run: python3 tc_glue_p11.py [DEG] [PREC]   (the paper uses 150 50)
"""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tc_theta_origin as M
import cypari2

DEG = int(sys.argv[1]) if len(sys.argv) > 1 else 120
PREC = int(sys.argv[2]) if len(sys.argv) > 2 else 40
pari = cypari2.Pari()
pari.allocatemem(2 * 10**9)


def to_pari_poly(coeffs, var='T'):
    terms = []
    for i, c in enumerate(coeffs):
        if c:
            terms.append(f'({c.numerator}/{c.denominator})*{var}^{i}')
    return pari(' + '.join(terms) if terms else '0')


def main():
    p = 11
    pari(f'p = {p}; r = {PREC}')
    pari('s7 = sqrt(-7 + O(p^r)); if(valuation(s7 - 2, p) < 1, s7 = -s7); piK = 2 - s7')
    print('v(pi) =', pari('valuation(piK, p)'))
    # formal logarithm z(T) and theta(z(T))/T, exact rationals
    z = M.formal_log(DEG + 2)
    th = M.theta_over_T(Fr(1), DEG)
    pari.set_real_precision(38)
    pari(f'zT = {to_pari_poly(z)}')
    pari(f'thT = {to_pari_poly(th)}')
    # [pi](T) = exp_F(pi * log_F(T)); exp_F = inverse of z(T)
    pari(f'zs = zT + O(T^{DEG+1})')
    pari('ex = serreverse(zs)')
    pari('mulpi = subst(ex, T, piK*zs)')
    pari(f'g = truncate(mulpi)/T')
    pari('a1 = polcoef(g, 0, T); a11 = polcoef(g, 10, T)')
    print('v(a1), v(a11), v(a2..a10) min:', pari('[valuation(a1,p), valuation(a11,p), vecmin(vector(9,i,valuation(polcoef(g,i,T),p)))]'))
    pari('c = -a1/a11')
    pari('Fm = y^10 - c')
    # Hensel for u: h(u) = g(y u)/(a11 c), start u = 1
    pari('h(u) = Mod(subst(g, T, y*u), Fm)/(a11*c)')
    pari('dg = deriv(g, T)')
    pari('hp(u) = Mod(y*subst(dg, T, y*u), Fm)/(a11*c)')
    pari('u = Mod(1, Fm)')
    for i in range(12):
        pari('u = u - h(lift(u))/hp(lift(u))')
    pari('t0 = Mod(y*lift(u), Fm)')
    pari('res = lift(Mod(subst(g, T, lift(t0)), Fm))')
    print('residual valuation of g(t0):', pari('vecmin(vector(10,i,valuation(polcoef(res,i-1,y),p)))'))
    # LHS: (dlog theta/dz)(t0) = (thT'/thT + 1/T) / (dz/dT) at t0
    pari('om = deriv(zT, T)')
    pari('ev(f) = Mod(subst(f, T, lift(t0)), Fm)')
    pari('LHS = (ev(deriv(thT,T))/ev(thT) + 1/t0)/ev(om)')
    # point P: x = T/w, y = -1/w with w the formal w-series
    pari('E = ellinit([0,0,0,-35,-98])')
    pari(f'wT = ellformalw(E, {DEG}, T)')
    pari('wv = ev(truncate(wT))')
    pari('X1 = t0/wv; Y1 = -1/wv')
    print('check curve equation residual valuation:',
          pari('my(d = lift(Y1^2 - X1^3 + 35*X1 + 98)); vecmin(vector(10,i,valuation(polcoef(d,i-1,y),p)))'))
    # e*_1 = -(1/11) * sum_{k=1}^{9} slope(kP, P)
    pari('lam = (3*X1^2 - 35)/(2*Y1); S = lam; Xk = lam^2 - 2*X1; Yk = lam*(X1 - Xk) - Y1')
    pari('for(k = 2, 9, lam = (Yk - Y1)/(Xk - X1); S += lam; X3 = lam^2 - Xk - X1; Y3 = lam*(X1 - X3) - Y1; Xk = X3; Yk = Y3)')
    print('check 10P = -P: x10 - x1 valuation:',
          pari('my(d = lift(Xk - X1)); vecmin(vector(10,i,valuation(polcoef(d,i-1,y),p)))'))
    pari('e1 = -S/11')
    pari('vv(a) = my(d = lift(a)); vecmin(vector(10,i,valuation(polcoef(d,i-1,y),p) + (i-1)/10))')
    print('v(LHS) =', pari('vv(LHS)'), ' v(e1) =', pari('vv(e1)'))
    print('v(LHS - e1) =', pari('vv(LHS - e1)'))
    print('v(LHS + e1) =', pari('vv(LHS + e1)'))
    # control: the same with c = 0 (classical sigma) should not match
    th0 = M.theta_over_T(Fr(0), DEG)
    pari(f'th0 = {to_pari_poly(th0)}')
    pari('L0 = (ev(deriv(th0,T))/ev(th0) + 1/t0)/ev(om)')
    print('control c = 0: v(L0 - e1) =', pari('vv(L0 - e1)'))


if __name__ == '__main__':
    main()
