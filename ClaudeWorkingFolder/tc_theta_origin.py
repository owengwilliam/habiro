r"""tc_theta_origin.py -- Theta Chains, Section 4 (Observation 4.2) and Section 5.1.

Curve E: Y^2 = X^3 - 35X - 98, with complex multiplication by the integers of K = Q(sqrt -7);
X = wp(z), Y = wp'(z)/2, g2 = 140, g3 = 392, and c(Lambda) = 1 (Construction, Example 8.9).
Formal parameter T = -X/Y; z(T) is the formal logarithm, z = T + O(T^2).
For a constant c, theta_c(z) = exp(-c z^2/2) sigma(z); theta_1 is the Hermitian theta function.

Claims checked (exact rational arithmetic):
  (a) split primes p in {11,23,29,37,43,53,67,71,79,107}: theta_1(z(T))/T lies in Z_p[[T]] through T^DEG
      (Observation 4.2(1); an instance of Bannai-Kobayashi, Theorem 4.1 of the paper);
  (b) for c in {0, 2, 1/2} the series is not p-integral at the split primes below 43, first at T^(p+1)
      (Observation 4.2(2); an instance of Proposition 4.2);
  (c) control: z(T)/T is not p-integral, first at T^(p-1) (Observation 4.2(3));
  (d) inert primes p in {3,5,13,17,19,31,41,47}: theta_1(z(T))/T fails first at T^(p+1)
      (Section 5.1; an instance of Bannai-Kobayashi-Yasuda, Theorem 5.1 of the paper);
  (e) at p = 5 and 13, none of the 75 values c = 1 + a, 1 + a/p, 1 + a/p^2 (a = -12..12) makes the series
      integral beyond T^(p+1).
For each p and c the script prints the first degree with a coefficient of negative p-adic valuation
(None if there is none up to the degree computed).

Run: python3 tc_theta_origin.py [DEG]   (default DEG = 110; the paper uses 110)
"""
import sys
from fractions import Fraction as Fr

DEG = int(sys.argv[1]) if len(sys.argv) > 1 else 110
A4, A6 = Fr(-35), Fr(-98)


def mul(a, b, n):
    r = [Fr(0)] * n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n - i]):
                if y:
                    r[i + j] += x * y
    return r


def compose(f, g, n):
    """f(g(t)), g has zero constant term; series as lists."""
    r = [Fr(0)] * n
    p = [Fr(1)] + [Fr(0)] * (n - 1)
    for k in range(n):
        if f[k] if k < len(f) else 0:
            for i in range(n):
                r[i] += f[k] * p[i]
        p = mul(p, g, n)
    return r


def exp_series(a, n):
    """exp of series a with a[0]=0."""
    r = [Fr(0)] * n
    r[0] = Fr(1)
    # r' = a' r
    da = [(i + 1) * a[i + 1] for i in range(n - 1)] + [Fr(0)]
    for k in range(1, n):
        s = Fr(0)
        for i in range(k):
            s += da[i] * r[k - 1 - i]
        r[k] = s / k
    return r


def formal_log(n):
    # w = t^3 + a4 t w^2 + a6 w^3, iterate
    w = [Fr(0)] * (n + 6)
    N = n + 6
    for _ in range(N):
        w2 = mul(w, w, N)
        w3 = mul(w2, w, N)
        new = [Fr(0)] * N
        new[3] += 1
        for i in range(N - 1):
            new[i + 1] += A4 * w2[i]
        for i in range(N):
            new[i] += A6 * w3[i]
        if new == w:
            break
        w = new
    # x = t / w, y = -1/w ; omega = dx/(2y).  Use Laurent via w = t^3 u
    u = w[3:3 + n + 3]
    # 1/u
    inv = [Fr(0)] * len(u)
    inv[0] = 1 / u[0]
    for k in range(1, len(u)):
        s = sum(u[i] * inv[k - i] for i in range(1, k + 1))
        inv[k] = -s / u[0]
    # x = t^{-2} inv ; dx/dt = sum (k-2) inv[k] t^{k-3}; 2y = -2/w = -2 t^{-3} inv
    # omega/dt = dx/dt / (2y) = sum (k-2) inv[k] t^{k-3} / (-2 t^{-3} inv) = -(1/2) (sum (k-2) inv[k] t^k) / inv
    num = [Fr(k - 2) * inv[k] for k in range(len(inv))]
    q = mul(num, u, len(inv))  # num * u = num / inv
    omega = [-x / 2 for x in q]
    z = [Fr(0)] * n
    for k in range(n - 1):
        z[k + 1] = omega[k] / (k + 1)
    return z


def wp_coeffs(n):
    g2, g3 = -4 * A4, -4 * A6
    c = {2: g2 / 20, 3: g3 / 28}
    for k in range(4, n):
        s = sum(c[m] * c[k - m] for m in range(2, k - 1))
        c[k] = Fr(3, (2 * k + 1) * (k - 3)) * s
    return c


def theta_over_T(cconst, n):
    z = formal_log(n + 2)
    ck = wp_coeffs(n // 2 + 3)
    # log(sigma(z)/z) = -sum_{k>=2} c_k z^{2k}/((2k-1)(2k));  log theta = that - c z^2/2
    L = [Fr(0)] * (n + 2)
    L[2] -= cconst / 2
    for k, v in ck.items():
        if 2 * k < n + 2:
            L[2 * k] -= v / ((2 * k - 1) * (2 * k))
    LoT = compose(L, z, n + 2)
    E = exp_series(LoT, n + 2)
    # z/T
    zt = z[1:n + 2] + [Fr(0)]
    return mul(E, zt, n + 1)


def vp(x, p):
    if x == 0:
        return 10**9
    v = 0
    a, b = x.numerator, x.denominator
    while a % p == 0:
        a //= p; v += 1
    while b % p == 0:
        b //= p; v -= 1
    return v


def first_bad(series, p):
    for k, x in enumerate(series):
        if vp(x, p) < 0:
            return k
    return None


def main():
    split = [11, 23, 29, 37, 43, 53, 67, 71, 79, 107]
    inert = [3, 5, 13, 17, 19, 31, 41, 47]
    s1 = theta_over_T(Fr(1), DEG)
    print('(a) c = 1, constant term', s1[0], '; split first bad:', {p: first_bad(s1, p) for p in split})
    for cc in [Fr(0), Fr(2), Fr(1, 2)]:
        s = theta_over_T(cc, DEG)
        print('(b) c =', cc, '; split first bad:', {p: first_bad(s, p) for p in split if p < 43})
    z = formal_log(DEG + 2)
    print('(c) control z(T)/T; split first bad:', {p: first_bad(z[1:], p) for p in split})
    print('(d) c = 1; inert first bad:', {p: first_bad(s1, p) for p in inert})
    for p in [5, 13]:
        D = 3 * p + 6
        best = 0
        for a in range(-12, 13):
            for cc in {Fr(1 + a), Fr(1) + Fr(a, p), Fr(1) + Fr(a, p * p)}:
                fb = first_bad(theta_over_T(cc, D), p)
                best = max(best, fb if fb is not None else 10 ** 6)
        print('(e) p =', p, ': largest first-bad degree over the grid of c:', best, '(p+1 =', p + 1, ')')


if __name__ == '__main__':
    main()
