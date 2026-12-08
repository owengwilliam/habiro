r"""Checks for the elliptic Habiro ring of an etale algebra (ehab_number_ring.tex).

Mode: exploratory, 2026-12-03.

Curve Y^2 = X^3 - 35X - 98, CM by O_K, K = Q(omega), omega^2 = omega - 2.

N1 (the gluing graph is indexed by primes of K, not of Q).  At the split prime 11 = P Pbar, with pi = 3 - 2 omega
   the Frobenius element at P, the claim is: the points of E[pi] \ 0 reduce to the origin modulo P (they lie in the
   formal group at P), while modulo Pbar they reduce to N(pi) - 1 = 10 distinct points different from the origin
   (E[pi] is etale at Pbar).  Symmetrically for pibar = 3 - 2 omegabar at Pbar.
   Test: B_pi (monic, roots wp(R), R in E[pi] \ 0, from the multiplication formula) satisfies
   (a) B_pi / B_pi(0) == 1 mod P   (all roots have negative valuation above P: reduction to O), and
   (b) B_pi is Pbar-integral and sqrt(B_pi) is separable mod Pbar (5 distinct x-coordinates, i.e. 10 distinct
       points +-R, none equal to O).
   Consequence used in the note: the completions of O(E) along E[d]^prim and E[d']^prim meet only over primes P of K
   with d'/d a power of P, so at a split p the gluing joins d to Pd and to Pbar d separately.
   Scope: the one split prime 11, both primes above it.
"""
from ehab_equivariance_checks import K, ONE, ZERO, kmul, kdiv, ksub, iszero, mult_formula, poly_sqrt, vP

def red_mod(u, p, r):
    """reduce a + b omega (assumed integral at the prime cut out by sqrt-7 -> r) to F_p, via a p-adic embedding"""
    a, b = u
    M = p ** 30
    w = (1 + r) * pow(2, -1, M) % M
    e = 0
    for x in (a, b):
        d = x.denominator
        k = 0
        while d % p == 0: d //= p; k += 1
        e = max(e, k)
    f = lambda x: (x * p ** e).numerator * pow((x * p ** e).denominator, -1, M) % M
    val = (f(a) + f(b) * w) % M
    assert val % p ** e == 0, 'not integral at this prime'
    return (val // p ** e) % p

def polygcd_deg(f, p):
    def trim(g):
        while g and g[-1] % p == 0: g = g[:-1]
        return g
    def pmod(a, b):
        a = a[:]
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            c = a[-1] * inv % p; s = len(a) - len(b)
            for i, x in enumerate(b): a[s + i] = (a[s + i] - c * x) % p
            a = trim(a)
            if not a: break
        return a
    a = trim(f); b = trim([(i * f[i]) % p for i in range(1, len(f))])
    while b:
        a, b = b, pmod(a, b)
    return len(a) - 1

def N1():
    p = 11
    r0 = next(r for r in range(p) if (r * r + 7) % p == 0)
    M = p ** 30; rr = r0
    for _ in range(40): rr = (rr - (rr * rr + 7) * pow(2 * rr, -1, M)) % M
    ok = True
    for name, al in (('3-2omega', K(3, -2)), ('1+2omega', K(1, 2))):
        N, B = mult_formula(al)
        # which of the two primes is P (where al is Frobenius)?
        rP, rQ = (rr, (-rr) % M) if vP(al, p, rr) >= 1 else ((-rr) % M, rr)
        b0 = B[0]
        Bn = [kdiv(b, b0) for b in B]
        va = min(vP(Bn[j], p, rP) for j in range(1, N) if not iszero(Bn[j]))
        integral_Q = min(vP(B[j], p, rQ) for j in range(N) if not iszero(B[j])) >= 0
        f = poly_sqrt(B)
        fr = [red_mod(c, p, rQ) for c in f]
        g = polygcd_deg(fr, p)
        a_ok = va >= 1
        b_ok = integral_Q and g == 0
        good = a_ok and b_ok
        ok &= good
        print('N1 pi = %-9s: at the prime where pi is Frobenius, B/B(0) == 1 (min v = %d): %s; '
              'at the other prime B integral: %s, gcd(sqrt B, its derivative) has degree %d (separable: %s)  %s'
              % (name, va, a_ok, integral_Q, g, g == 0, 'ok' if good else 'FAIL'))
    return ok

if __name__ == '__main__':
    print('ALL OK' if N1() else 'SOME FAILED')
