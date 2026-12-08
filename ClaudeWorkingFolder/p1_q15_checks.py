r"""Checks for the class-number-two running example of Paper 1 (habiro1_construction.tex, Example ex:q15).

K = Q(sqrt -15), class number 2; Hilbert class field H = K(sqrt 5) = Q(phi, w), phi = (1 + sqrt 5)/2,
w = (-1 + sqrt -3)/2.  The curve (a global minimal model over O_H):
    E:  y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6,
    a1 = -phi w,  a2 = -2 + phi - 2w + phi w,  a3 = 0,  a4 = w(54 phi - 87),  a6 = 301 - 186 phi.
p = the prime of K over 2 with p^2 = ((1 + sqrt -15)/2) (non-principal); sigma = Artin symbol of p,
the nontrivial element of Gal(H/K) (sqrt 5 -> -sqrt 5, sqrt -15 fixed).

Q1  j(E) = (-191025 + 85995 sqrt 5)/2, and its complex conjugate under the other embedding is
    j((1 + sqrt -15)/2) numerically (so E has CM by O_K).
Q2  The discriminant of the model has norm 3^12, and the conductor is P_3^2, P_3 the unique prime of H over 3:
    E has good reduction away from 3 (N = 3).
Q3  Shimura type (Lemma lem:cyclic): exactly two of the three 2-isogenous curves have j = sigma(j), and both
    are isomorphic to sigma^*E over H (the test 'u^2 = (c6'/c6)/(c4'/c4) is a square in H').
Q4  E[p] and the Frobenius lift: the 2-torsion point T with x(T) of negative valuation at the prime P of H
    over p (and positive at the prime over pbar) spans E[p]; the composite E -> E/<T> = sigma^*E has x-map
    reducing to x -> x^2 modulo P (exact comparison of the reduced rational function), and on every finite
    point of the reduced curve over F_4 it equals (x, y) -> (x^2, y^2), landing on the reduced sigma^*E, for exactly
    one of the two isomorphisms E/<T> = sigma^*E (they differ by [-1]; the other gives -Frobenius).
    Control: modulo the prime over pbar the x-map is not x -> x^2.

Q5  The theta-module function at p (Theorem thm:theta): with T = -x/y on E and sigma^*T on sigma^*E, the leading
    coefficient lambda of Psi_p^* T = lambda T + ... satisfies lambda^{-2} = lim X_t / x, X_t the x-map of
    E -> sigma^*E.  The normalized function g_p = lambda^2 (x - x(T)), of divisor 2 E[p] - 4 O, is == 1 modulo P on
    the special fibre: v_P(lambda^2) >= 1 and -lambda^2 x(T) == 1 mod P.  Control: not == 1 modulo Pbar.

Scope: this one curve; Q4, Q5 at the primes over 2.  Requires cypari2.
"""
import cypari2

pari = cypari2.Pari()
pari.allocatemem(10**9)
gp = lambda s: pari(s)


def setup():
    gp('P = subst(polredabs(polcompositum(y^2-5, y^2+3)[1]), y, t)')
    gp('bnf = bnfinit(P,1); nf = bnf.nf')
    gp('r5 = Mod(nfroots(nf, x^2-5)[1],P); r3 = Mod(nfroots(nf, x^2+3)[1],P); rm15 = r5*r3')
    gp('phi = (1+r5)/2; w = (-1+r3)/2')
    gp('G = nfgaloisconj(nf); sig = 0; for(i=1,#G, my(g=Mod(G[i],P)); '
       'if(subst(lift(rm15),t,g)==rm15 && subst(lift(r5),t,g)==-r5, sig=G[i]))')
    gp('ap(a) = Mod(subst(lift(a*Mod(1,P)), t, Mod(sig,P)),P)')
    gp('Em = ellinit([-phi*w, -2+phi-2*w+phi*w, 0, w*(54*phi-87), 301-186*phi], nf)')
    gp('sE = ellinit([ap(Em.a1),ap(Em.a2),ap(Em.a3),ap(Em.a4),ap(Em.a6)], nf)')
    gp('a15 = (1+rm15)/2; dec2 = idealprimedec(nf,2); Pp = 0; Pq = 0; '
       'for(k=1,#dec2, if(nfeltval(nf, a15, dec2[k])>0, Pp=dec2[k], Pq=dec2[k]))')


def Q1():
    ok1 = bool(gp('Em.j == (-191025 + 85995*r5)/2'))
    jn = gp('ellj((1+sqrt(-15))/2)')
    jc = gp('(-191025 - 85995*sqrt(5))/2')
    ok2 = abs(complex(jn) - complex(jc)) < 1e-20 * abs(complex(jc))
    print('Q1 j(E) = (-191025 + 85995 sqrt5)/2: %s; j((1+sqrt-15)/2) = conjugate numerically: %s' % (ok1, ok2))
    return ok1 and ok2


def Q2():
    fa = gp('factor(idealnorm(nf, Em.disc))')
    g = gp('ellglobalred(Em)')
    cond = gp('my(g=ellglobalred(Em)); [[pr.p, pr.e, pr.f] | pr <- g[4][,1]]')
    ex = gp('ellglobalred(Em)[4][,2]~')
    ok = str(fa) == 'Mat([3, 12])' and str(cond) == '[[3, 2, 2]]' and str(ex) == '[2]'
    print('Q2 norm of discriminant %s; conductor primes [p,e,f] %s with exponents %s: %s' % (fa, cond, ex, ok))
    return ok


def Q3():
    gp('isoH(E1,E2) = my(u2=(E2.c6/E1.c6)/(E2.c4/E1.c4)); (u2^2 == E2.c4/E1.c4) && #nfroots(nf, x^2-lift(u2))>0')
    gp('xs = nfroots(nf, elldivpol(Em,2)); '
       'tors = vector(#xs, i, my(x0=Mod(xs[i],P)); [x0, -(Em.a1*x0+Em.a3)/2])')
    res = gp('vector(#tors, i, my(E2=ellinit(ellisogeny(Em, tors[i], 1), nf)); [E2.j == sE.j, isoH(E2, sE)])')
    jm = [int(v[0]) for v in res]
    iso = [int(v[1]) for v in res]
    ok = sum(jm) == 2 and all(iso[i] == 1 for i in range(3) if jm[i])
    print('Q3 [j(E/<T>) == sigma(j), E/<T> = sigma^*E over H] for the three 2-torsion points: %s: %s' % (res, ok))
    return ok


def Q4():
    vals = gp('vector(#tors, i, [nfeltval(nf, tors[i][1], Pp), nfeltval(nf, tors[i][1], Pq)])')
    gp('iT = 0; for(i=1,#tors, if(nfeltval(nf, tors[i][1], Pp) < 0, iT = i))')
    gp('isoparams(E2, Et, sgn) = my(u2=(Et.c6/E2.c6)/(Et.c4/E2.c4), us=nfroots(nf, x^2-lift(1/u2)), u, s, r, tt); '
       'u=sgn*Mod(us[1],P); s=(u*Et.a1-E2.a1)/2; '
       'r=(u^2*Et.a2-E2.a2+s*E2.a1+s^2)/3; tt=(u^3*Et.a3-E2.a3-r*E2.a1)/2; [u,r,s,tt]')
    gp('iso2 = ellisogeny(Em, tors[iT]); E2 = ellinit(iso2[1], nf)')
    ok_iso = bool(gp('ellinit(ellchangecurve(E2, isoparams(E2, sE, 1)), nf)[1..5] == sE[1..5] && '
                     'ellinit(ellchangecurve(E2, isoparams(E2, sE, -1)), nf)[1..5] == sE[1..5]'))
    gp('f = iso2[2][1]; g = iso2[2][2]; h = iso2[2][3]')
    gp('maps(sgn) = my(pr=isoparams(E2, sE, sgn), u=pr[1], r=pr[2], s=pr[3], tt=pr[4]); '
       '[f - r*h^2, u^2*h^2, g - s*(f - r*h^2)*h - tt*h^3, u^3*h^3]')
    gp('mp = maps(1); num = mp[1]; den = mp[2]; Gy = mp[3]; Dy = mp[4]')
    gp('vPall(pol, pr) = my(m=oo, L=[pol], q); while(#L, q=L[#L]; L=L[1..#L-1]; if(type(q)=="t_POLMOD", q=lift(q)); '
       'if(type(q)=="t_POL" && variable(q)!=t, L=concat(L, Vec(q)), if(q!=0, m=min(m, nfeltval(nf, Mod(q,P), pr))))); m')
    vx = gp('[vPall(num - x^2*den, Pp), min(vPall(num, Pp), vPall(den, Pp))]')
    vxq = gp('[vPall(num - x^2*den, Pq), min(vPall(num, Pq), vPall(den, Pq))]')
    ok_x = int(vx[0]) > int(vx[1])
    ok_ctrl = int(vxq[0]) <= int(vxq[1])
    gp('modP = nfmodprinit(nf, Pp); redc(c) = nfmodpr(nf, c, modP)')
    gp('unif = 0; for(k=1,200, my(z=Mod(random(10) + t*random(5) + t^2*random(3),P)); '
       'if(nfeltval(nf,z,Pp)==1, unif=z; break))')
    gp('redP(q, sc) = if(type(q)=="t_POL" && variable(q)!=t, my(v=variable(q), c=Vec(q)); '
       'sum(i=1,#c, redP(c[i],sc)*v^(#c-i)), redc(Mod(q,P)*sc))')
    gp('scx = unif^(-min(vPall(num,Pp), vPall(den,Pp))); scy = unif^(-min(vPall(Gy,Pp), vPall(Dy,Pp)))')
    gp('Nx = redP(num, scx); Dx = redP(den, scx); Ny = redP(Gy, scy); Dyy = redP(Dy, scy)')
    gp('Et = ellinit(apply(z->redc(z), Em[1..5])); Ft = ellinit(apply(z->redc(z), sE[1..5]))')
    gp('g4 = ffgen(redc(Mod(t,P))); F4 = [0, 1, g4, g4+1]*g4^0')
    gp('pts = List(); for(i=1,4, my(xx=F4[i], ys=ellordinate(Et, xx)); for(k=1,#ys, listput(pts, [xx, ys[k]])))')
    gp('chk() = my(res=[], Q, dx, dy, X, Y); for(i=1,#pts, Q=pts[i]; dx=subst(Dx,x,Q[1]); '
       'dy=subst(subst(Dyy,x,Q[1]),y,Q[2]); if(dx!=0 && dy!=0, X=subst(Nx,x,Q[1])/dx; '
       'Y=subst(subst(Ny,x,Q[1]),y,Q[2])/dy; res=concat(res, [[X==Q[1]^2, Y==Q[2]^2, ellisoncurve(Ft,[X,Y])]]))); res')
    npts = int(gp('#pts'))
    allfrob = []
    for sgn in (1, -1):
        gp('mp = maps(%d); num = mp[1]; den = mp[2]; Gy = mp[3]; Dy = mp[4]' % sgn)
        gp('scx = unif^(-min(vPall(num,Pp), vPall(den,Pp))); scy = unif^(-min(vPall(Gy,Pp), vPall(Dy,Pp)))')
        gp('Nx = redP(num, scx); Dx = redP(den, scx); Ny = redP(Gy, scy); Dyy = redP(Dy, scy)')
        pts = gp('chk()')
        allfrob.append(len(pts) == npts and all(int(a) == 1 for v in pts for a in v))
        print('Q4 sign %+d of the isomorphism: [X == x^2, Y == y^2, on reduced sigma^*E] at the points: %s' % (sgn, pts))
    ok_pts = sum(allfrob) == 1
    print('Q4 valuations [v_P, v_Pbar] of x(T) for the 2-torsion points: %s; E[p] = point %s' % (vals, gp('iT')))
    print('Q4 E/E[p] = sigma^*E: %s; x-map mod P is x^2 ([v(num - x^2 den), v-min] = %s): %s; '
          'control mod Pbar %s not x^2: %s' % (ok_iso, vx, ok_x, vxq, ok_ctrl))
    print('Q4 exactly one of the two isomorphisms E/E[p] = sigma^*E makes the composite equal to (x^2, y^2) on all '
          '%d finite points of the reduced curve over F_4 (the other gives -Frobenius): %s' % (npts, ok_pts))
    return ok_iso and ok_x and ok_ctrl and ok_pts


def Q5():
    gp('mp = maps(1); num = mp[1]; den = mp[2]')
    gp('lam2 = pollead(den)/pollead(num); xT = tors[iT][1]')
    v1 = int(gp('nfeltval(nf, lam2, Pp)'))
    c0 = gp('-lam2*xT - 1')
    v0 = gp('nfeltval(nf, -lam2*xT - 1, Pp)')
    w1 = gp('nfeltval(nf, lam2, Pq)'); w0 = gp('nfeltval(nf, -lam2*xT - 1, Pq)')
    ok = v1 >= 1 and (c0 == 0 or int(v0) >= 1)
    ctrl = not (int(w1) >= 1 and int(w0) >= 1)
    print('Q5 g_p = lambda^2 (x - x(T)): v_P(lambda^2) = %d, v_P(-lambda^2 x(T) - 1) = %s  => g_p == 1 mod P: %s; '
          'at Pbar: v(lambda^2) = %s, v(-lambda^2 x(T) - 1) = %s => not == 1: %s' % (v1, v0, ok, w1, w0, ctrl))
    return ok and ctrl


if __name__ == '__main__':
    setup()
    ok = [Q1(), Q2(), Q3(), Q4(), Q5()]
    print('ALL OK' if all(ok) else 'FAILED')
