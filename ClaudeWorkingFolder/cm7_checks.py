"""Arithmetic multiplicity for complex multiplication by Q(sqrt(-7)): the setting d = 7 = 7 mod 8 of the
readable Lean edition (theta_dual_pairs.tex, Sections 3.1-3.2).

Mode: exploratory, 2026-12-03.

Curve: E: Y^2 = X^3 - 35 X - 98 (CM by Z[(1+sqrt(-7))/2], j = -3375, discriminant -2^12 7^3), so good
reduction away from 2 and 7.  With X = wp(z), Y = wp'(z)/2: wp'^2 = 4 wp^3 - g2 wp - g3, g2 = 140, g3 = 392.
Formal parameter t = -X/Y = -2 wp / wp'; t(z) = sum b_n z^n (n odd) is the formal-group exponential in
the parameter t.  Put A_n = n! b_n.

Checks (n <= NMAX):
  H   Hurwitz integrality: the denominators of A_n involve only the primes 2 and 7 (and we record which).
  I   inert primes (p/7 Legendre = -1: p in 3, 5, 13, 17, 19, 31): v_p(A_n) - n p/(p^2-1) stays bounded
      (report min, max).
  S   split primes (p in 11, 23, 29, 37, 43, 53): report max v_p(A_n) and fraction of n with p | A_n.
  F   height: with z(t) the logarithm (inverse series), [p](t) = t(p z(t)); reduce mod p.  Prediction:
      inert p -> [p](t) = u t^{p^2} + (higher terms in t^{p^2}) mod p, i.e. all nonzero coefficients mod p
      are in degrees divisible by p^2 and the first is in degree p^2 (height 2);
      split p -> first nonzero coefficient mod p in degree p (height 1).
      p in {3, 5} (inert) and {11, 23} (split), degrees <= DEG_F = 60.
  B   budget: D(n) = sum over inert p of v_p(A_n) log p, divided by log|A_n'|, where A_n' is A_n with the
      2- and 7-parts removed.  Prediction from the lemniscate case: ratio -> 1/2.
"""
from fractions import Fraction
from math import factorial, log

NMAX = 601
DEG_F = 60

def vp(x, p):
    if x == 0: return 10**9
    v = 0
    while x % p == 0: x //= p; v += 1
    return v

def vpF(q, p):
    if q == 0: return 10**9
    return vp(q.numerator, p) - vp(q.denominator, p)

def wp_coeffs(K, g2, g3):
    # wp = z^-2 + sum_{k>=1} c_k z^{2k}; c1 = g2/20, c2 = g3/28, c_k = 3/((2k+3)(k-2)) sum_{j=1}^{k-2} c_j c_{k-1-j}
    c = [Fraction(0)] * (K + 1)
    c[1] = Fraction(g2, 20); c[2] = Fraction(g3, 28)
    for k in range(3, K + 1):
        s = sum((c[j] * c[k - 1 - j] for j in range(1, k - 1)), Fraction(0))
        c[k] = Fraction(3, (2 * k + 3) * (k - 2)) * s
    return c

def exponential(N, g2=140, g3=392):
    K = N // 2 + 2
    c = wp_coeffs(K, g2, g3)
    # P(z) = z^2 wp = 1 + sum c_k z^{2k+2};  Q(z) = -z^3 wp'/2 = 1 - sum k c_k z^{2k+2}
    L = N + 4
    Pz = [Fraction(0)] * L; Qz = [Fraction(0)] * L
    Pz[0] = Fraction(1); Qz[0] = Fraction(1)
    for k in range(1, K + 1):
        if 2 * k + 2 < L:
            Pz[2 * k + 2] = c[k]
            Qz[2 * k + 2] = -k * c[k]
    # t = -2 wp / wp' = z * P / Q
    R = [Fraction(0)] * L  # R = P / Q
    for n in range(L):
        s = Pz[n] - sum((R[i] * Qz[n - i] for i in range(n) if Qz[n - i]), Fraction(0))
        R[n] = s  # Qz[0] = 1
    b = [Fraction(0)] * (N + 1)
    for n in range(1, N + 1):
        b[n] = R[n - 1]
    return b

def inverse_series(b, N):
    # Lagrange inversion: z_n = (1/n) [w^{n-1}] h(w)^n with h(w) = w / t(w)
    tw = b[1:N + 1] + [Fraction(0)]          # t(w)/w as a series: coefficients b_1, b_2, ...
    h = [Fraction(0)] * N; h[0] = Fraction(1) / tw[0]
    for n in range(1, N):
        h[n] = -sum((tw[i] * h[n - i] for i in range(1, n + 1) if tw[i]), Fraction(0)) / tw[0]
    z = [Fraction(0)] * (N + 1)
    pw = [Fraction(1)] + [Fraction(0)] * (N - 1)
    for n in range(1, N + 1):
        new = [Fraction(0)] * N
        for i, a in enumerate(pw):
            if a == 0: continue
            for j in range(N - i):
                if h[j]: new[i + j] += a * h[j]
        pw = new
        z[n] = pw[n - 1] / n
    return z

def compose(f, g, N):
    # f(g(t)), g(0) = 0
    r = [Fraction(0)] * (N + 1)
    pw = [Fraction(0)] * (N + 1); pw[0] = Fraction(1)
    for k in range(1, N + 1):
        new = [Fraction(0)] * (N + 1)
        for i, a in enumerate(pw):
            if a == 0: continue
            for j in range(1, N + 1 - i):
                if g[j]: new[i + j] += a * g[j]
        pw = new
        if f[k]:
            for i in range(N + 1): r[i] += f[k] * pw[i]
    return r

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

if __name__ == '__main__':
    b = exponential(NMAX)
    A = {n: b[n] * factorial(n) for n in range(1, NMAX + 1, 2)}
    dens = set()
    for n, a in A.items():
        if a == 0: continue
        d = a.denominator
        for q in (2, 7):
            while d % q == 0: d //= q
        assert d == 1, (n, a.denominator)
        if a.denominator > 1: dens.add(a.denominator)
    print('H ok: denominators of A_n are products of 2 and 7 only; max denominator 2-adic/7-adic:',
          max(vp(x, 2) for x in dens) if dens else 0, max(vp(x, 7) for x in dens) if dens else 0)
    # integer parts away from 2, 7
    Aint = {}
    for n, a in A.items():
        num = abs(a.numerator)
        for q in (2, 7):
            while num and num % q == 0: num //= q
        Aint[n] = num
    inert = [p for p in range(3, 200) if all(p % r for r in range(2, int(p**0.5) + 1)) and legendre(-7, p) == -1]
    split = [p for p in range(3, 60) if all(p % r for r in range(2, int(p**0.5) + 1)) and legendre(-7, p) == 1]
    print('inert primes < 200:', inert[:12], '...; split < 60:', split)
    for p in (3, 5, 13, 17, 19, 31):
        assert p in inert
        d = [vp(Aint[n], p) - n * p / (p * p - 1) for n in Aint if Aint[n]]
        print('I inert p=%2d  min %.2f  max %.2f' % (p, min(d), max(d)))
    for p in (11, 23, 29, 37, 43, 53):
        assert p in split
        vs = [vp(Aint[n], p) for n in Aint if Aint[n]]
        print('S split p=%2d  max v_p %d  fraction divisible %.3f' % (p, max(vs), sum(1 for v in vs if v) / len(vs)))
    nz = sum(1 for n in Aint if Aint[n] == 0)
    print('  (number of n with A_n = 0:', nz, ')')
    zt = inverse_series(b, DEG_F)
    for p in (3, 5, 11, 23):
        pz = [Fraction(p) * c for c in zt]
        mult = compose(b, pz, DEG_F)   # [p](t) = t(p z(t))
        degs = []
        for k in range(1, DEG_F + 1):
            if mult[k] != 0 and vpF(mult[k], p) <= 0:
                degs.append(k)
        assert all(vpF(c, p) >= 0 for c in mult if c != 0), 'non-integral [p]'
        kind = 'inert' if p in inert else 'split'
        print('F p=%2d (%s): degrees <= %d with unit coefficient in [p](t) mod p: %s' % (p, kind, DEG_F, degs[:8]))
    allin = [p for p in range(3, NMAX + 1) if all(p % r for r in range(2, int(p**0.5) + 1)) and legendre(-7, p) == -1]  # [Correction 21: was inert primes < 200 only]
    for n in (101, 201, 301, 401, 501, 601):
        if Aint[n] == 0: continue
        D = sum(vp(Aint[n], p) * log(p) for p in allin)
        print('B n=%d  D(n)=%.1f  log|A_n|=%.1f  ratio %.3f' % (n, D, log(Aint[n]), D / log(Aint[n])))
