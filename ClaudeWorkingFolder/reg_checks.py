"""[exploratory] Checks for the Regulator warm-up (reg_warmup.tex).

W1. Pochhammer distribution identity:
    prod_{eta^g = 1} (eta x; q)_inf = (x^g; q^g)_inf,
    tested numerically at random complex x and |q| < 1, for g = 2, 3, 5, 6.
W2. Distribution relation for the Bloch-Wigner dilogarithm D:
    sum_{w^g = z} D(w) = D(z^g) / g ... the correct normalization is
    determined numerically (we test D(z^g) = g * sum_{w^g = z^g} D(w)).
W3. Consequence used in the warm-up: for xi = [zeta^j] the pullback
    q -> q^g of the generator (q^{1/2} zeta^j; q)_inf is the product of
    generators over the g-th roots w of zeta^j, whose Bloch class
    sum_w [w] has regulator D(zeta^j)/g; i.e. psi_g^* L_xi = L_{xi/g}
    at the level of regulators (matches GSWZ Prop 1.5(d)).
Run: python3 reg_checks.py   (needs mpmath)
"""
import mpmath as mp
import random

mp.mp.dps = 40


def poch(x, q, N=4000):
    p = mp.mpc(1)
    t = mp.mpc(1)
    for k in range(N):
        p *= (1 - x * t)
        t *= q
        if abs(t) < mp.mpf(10) ** (-45):
            break
    return p


def W1():
    random.seed(1)
    ok = True
    for g in (2, 3, 5, 6):
        for _ in range(3):
            x = mp.mpc(random.uniform(-1, 1), random.uniform(-1, 1))
            q = mp.mpc(random.uniform(-.6, .6), random.uniform(-.6, .6))
            lhs = mp.mpc(1)
            for k in range(g):
                lhs *= poch(mp.exp(2j * mp.pi * k / g) * x, q)
            rhs = poch(x ** g, q ** g)
            err = abs(lhs - rhs) / abs(rhs)
            ok &= err < mp.mpf(10) ** (-30)
    print("W1 Pochhammer distribution:", "OK" if ok else "FAIL")
    return ok


def D(z):
    # Bloch-Wigner dilogarithm
    return mp.im(mp.polylog(2, z)) + mp.arg(1 - z) * mp.log(abs(z))


def W2():
    random.seed(2)
    ok = True
    for g in (2, 3, 4, 5):
        for _ in range(3):
            z = mp.mpc(random.uniform(-2, 2), random.uniform(-2, 2))
            s = sum(D(mp.exp(2j * mp.pi * k / g) * z) for k in range(g))
            ok &= abs(D(z ** g) - g * s) < mp.mpf(10) ** (-25)
    print("W2 D(z^g) = g * sum_{w^g = z^g} D(w):", "OK" if ok else "FAIL")
    return ok


def W3():
    ok = True
    for N, j in ((6, 1), (5, 2), (12, 5)):
        zeta = mp.exp(2j * mp.pi * j / N)
        for g in (2, 3, 5):
            roots = [mp.exp(2j * mp.pi * (j / N + k) / g) for k in range(g)]
            s = sum(D(w) for w in roots)
            ok &= abs(s - D(zeta) / g) < mp.mpf(10) ** (-25)
    print("W3 regulator of sum_{w^g = zeta} [w] equals D(zeta)/g:", "OK" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    r = [W1(), W2(), W3()]
    print("ALL OK" if all(r) else "SOME FAILED")
