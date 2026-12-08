r"""reg_inert_bernoulli.py -- Regulator paper, remark after Observation 3.7.

Claim checked: for an odd prime p, the coefficients B_m(1/2)/m of the elliptic Euler--Maclaurin series
(m = n + 1, n the degree in the formal logarithm) have p-adic valuation >= -1 for m < p(p-1), and
valuation exactly -2 at m = p(p-1). The first such m is where the inert-prime ansatz of the Regulator
paper first fails (degree n = p^2 - p - 1: 19 at p = 5, 155 at p = 13).

Explanation: by von Staudt--Clausen, p divides the denominator of B_m exactly when (p-1) | m, with exponent 1;
B_m(1/2) = (2^{1-m} - 1) B_m has the same denominator at odd p up to a factor 2^{1-m}-1 that can only add
positive valuation; dividing by m adds v_p(m). The first m with (p-1) | m and p | m is m = p(p-1).

Run: python3 reg_inert_bernoulli.py
"""
from sympy import bernoulli, Rational, multiplicity


def vp(x, p):
    x = Rational(x)
    if x == 0:
        return 10 ** 9
    return multiplicity(p, x.p) - multiplicity(p, x.q)


def main():
    for p in [5, 7, 11, 13]:
        first = {}
        for m in range(2, p * p + 5):
            v = vp(bernoulli(m, Rational(1, 2)) / m, p)
            for k in (1, 2):
                if v <= -k and k not in first:
                    first[k] = (m, v)
        print(f'p={p}: first m with v<=-1: {first.get(1)}; first m with v<=-2: {first.get(2)}; p(p-1) = {p*(p-1)}')


if __name__ == '__main__':
    main()
