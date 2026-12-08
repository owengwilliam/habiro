r"""tc_theta_twotorsion.py -- Theta Chains, Section 4.2.

Curve E: Y^2 = X^3 - 35X - 98, c(Lambda) = 1, and the rational point P = (7, 0) of order two.
The Hermitian translate T_P theta(w) = theta(z_P + w) exp(-(pi/A) conj(z_P) w) / theta(z_P) has
log T_P theta(w) = - int_0^w int_0^u (wp(z_P + v) + c) dv du, with rational coefficients
(wp(z_P) = 7, wp'(z_P) = 0, wp'' = 6 wp^2 - g2/2). It is the theta function of the Lean source
for this curve, up to a homothety (Lemma 2.1 of the paper).

Claim checked: in the formal parameter at P, the series S_P(T) = T_P theta(z(T)) lies in Z_p[[T]] for the
split primes 11 <= p <= 71 through T^DEG, for c = 1; for c = 0 it does not. Inert primes are printed as a control.

Run: python3 tc_theta_twotorsion.py [DEG]   (default DEG = 80; the paper uses 80)
"""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tc_theta_origin as M

DEG = int(sys.argv[1]) if len(sys.argv) > 1 else 80
G2 = Fr(140)


def wp_at_twotorsion(e, n):
    """Taylor series of wp(z_P + v) in v, with wp = e, wp' = 0 at v = 0 (even series)."""
    a = [Fr(0)] * n
    a[0] = e
    # wp'' = 6 wp^2 - g2/2 ; coefficients a_k of v^k
    for k in range(2, n):
        sq = M.mul(a, a, k - 1)  # need (wp^2) coefficient of v^{k-2}
        rhs = 6 * sq[k - 2] - (G2 / 2 if k - 2 == 0 else 0)
        a[k] = rhs / (k * (k - 1))
    return a


def translate_series(e, cconst, n):
    wpP = wp_at_twotorsion(e, n)
    f = [x for x in wpP]
    f[0] += cconst
    # L(w) = - double integral
    L = [Fr(0)] * n
    for k in range(n - 2):
        L[k + 2] = -f[k] / ((k + 1) * (k + 2))
    z = M.formal_log(n)
    LoT = M.compose(L, z, n)
    return M.exp_series(LoT, n)


def main():
    split = [11, 23, 29, 37, 43, 53, 67, 71]
    inert = [3, 5, 13, 17, 19, 31]
    for cc in [Fr(1), Fr(0)]:
        s = translate_series(Fr(7), cc, DEG)
        print('P=(7,0), c =', cc, 'const', s[0])
        print('  split first bad:', {p: M.first_bad(s, p) for p in split})
        print('  inert first bad:', {p: M.first_bad(s, p) for p in inert})


if __name__ == '__main__':
    main()
