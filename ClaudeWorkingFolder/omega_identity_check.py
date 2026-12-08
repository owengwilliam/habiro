r"""Check of the functional-equation identity used in stepanov_home.tex, Section 2.
Used in: Theta Chains, Lemma 8.2.

Mode: exploratory, 2026-12-04.

Claim: for an imaginary quadratic field K of discriminant d < 0 and chi = chi_K (odd),
    gamma - L'/L(1, chi) = L'/L(0, chi) + log(|d| / (2 pi)),
so the Lean constant Omega = exp(gamma - Re L'/L(1, chi_K)) * 2 pi / rd_E equals exp(L'/L(0, chi_K)) * |d| / rd_E.
Derivation: Lambda(s) = (|d|/pi)^{(s+1)/2} Gamma((s+1)/2) L(s, chi) = Lambda(1 - s), differentiate at s = 0.
Scope: d = -7, -3, -4, -8, -11, -23 (numerically, 50 digits); s = 1 via digamma and Stieltjes constants.
Control: d = -4 against the closed form L'/L(1) = gamma + 2 log 2 + 3 log pi - 4 log Gamma(1/4).
"""
import mpmath as mp
mp.mp.dps = 50

def kron(d, n):
    import sympy
    return int(sympy.functions.combinatorial.numbers.kronecker_symbol(d, n))

def Ls(s, chi, q):
    """L(s, chi) and L'(s, chi) via Hurwitz zeta: L = q^-s sum chi(a) zeta(s, a/q)."""
    A = sum(chi[a] * mp.zeta(s, mp.mpf(a) / q) for a in range(1, q))
    dA = sum(chi[a] * mp.zeta(s, mp.mpf(a) / q, 1) for a in range(1, q))
    L = q ** (-s) * A
    dL = q ** (-s) * (dA - mp.log(q) * A)
    return L, dL

def check(d):
    q = abs(d)
    chi = [kron(d, n) for n in range(q)]
    # at s = 1: zeta(s, a) = 1/(s-1) - psi(a) - gamma_1(a)(s-1) + ..., and sum chi(a) = 0 kills the pole
    A1 = -sum(chi[a] * mp.digamma(mp.mpf(a) / q) for a in range(1, q))
    dA1 = -sum(chi[a] * mp.stieltjes(1, mp.mpf(a) / q) for a in range(1, q))
    r1 = (dA1 - mp.log(q) * A1) / A1
    L0, dL0 = Ls(mp.mpf(0), chi, q)
    lhs = mp.euler - r1
    rhs = dL0 / L0 + mp.log(q / (2 * mp.pi))
    return lhs, rhs, abs(lhs - rhs)

if __name__ == '__main__':
    ok = True
    for d in (-7, -3, -4, -8, -11, -23):
        lhs, rhs, err = check(d)
        ok &= err < mp.mpf(10) ** -20
        print('d = %4d: gamma - L\'/L(1) = %s, L\'/L(0) + log(|d|/2pi) = %s, |diff| = %s' % (d, mp.nstr(lhs, 15), mp.nstr(rhs, 15), mp.nstr(err, 3)))
    c = mp.euler - (mp.euler + 2*mp.log(2) + 3*mp.log(mp.pi) - 4*mp.log(mp.gamma(mp.mpf(1)/4)))
    lhs, rhs, err = check(-4)
    ok &= abs(lhs - c) < mp.mpf(10) ** -20
    print('control d = -4 closed form: |diff| = %s' % mp.nstr(abs(lhs - c), 3))
    print('ALL OK' if ok else 'FAILED')
