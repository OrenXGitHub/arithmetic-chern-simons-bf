# Group-level tests of the potential theorem (Claude, 2026-11-22).
# Nilpotent coefficient rings nn with nn^{m+1}=0, m+1 <= p-1:
#   (a) nn = p M_N(Z/p^{m+1});  (b) nn = eps M_N(F_p[eps]/eps^{m+1}).
# All group computations are done in 1+nn with exact arithmetic; the potential f and the series Q,P,T come from potential.py (free Lie algebra over Z_(p)).
# Pair (1): T^2 x I with a one-handle, G = <x1,x2,k | [x1,x2]>, boundary of genus two.
# Pair (2): the same with a longer relator: the boundary word is r * k r^-1 k^-1 with r = [x1,x2] * (a word in the normal closure is not needed here).
# Pair (3): closed, Heisenberg nilmanifold minus a ball: potential of degree four.
import random, sys, itertools
import potential as po
from fractions import Fraction as Fr

random.seed(20261122)


class RingP:  # Z/p^{M}, uniformizer p
    def __init__(s, p, M):
        s.p, s.M, s.q = p, M, p ** M
        s.zero, s.one = 0, 1
    def add(s, a, b): return (a + b) % s.q
    def mul(s, a, b): return (a * b) % s.q
    def frac(s, c): return c.numerator * pow(c.denominator, -1, s.q) % s.q
    def rnd(s, k=1): return s.p ** k * random.randrange(s.q) % s.q
    def name(s): return "Z/%d^%d" % (s.p, s.M)


class RingE:  # F_p[eps]/eps^M
    def __init__(s, p, M):
        s.p, s.M = p, M
        s.zero, s.one = (0,) * M, (1,) + (0,) * (M - 1)
    def add(s, a, b): return tuple((x + y) % s.p for x, y in zip(a, b))
    def mul(s, a, b):
        r = [0] * s.M
        for i, x in enumerate(a):
            if x:
                for j in range(s.M - i):
                    r[i + j] += x * b[j]
        return tuple(x % s.p for x in r)
    def frac(s, c): return (c.numerator * pow(c.denominator, -1, s.p) % s.p,) + (0,) * (s.M - 1)
    def rnd(s, k=1): return (0,) * k + tuple(random.randrange(s.p) for _ in range(s.M - k))
    def name(s): return "F_%d[eps]/eps^%d" % (s.p, s.M)


class Mat:
    def __init__(s, R, N):
        s.R, s.N = R, N
        s.I = [[R.one if i == j else R.zero for j in range(N)] for i in range(N)]
        s.O = [[R.zero] * N for _ in range(N)]
    def add(s, a, b): return [[s.R.add(x, y) for x, y in zip(u, v)] for u, v in zip(a, b)]
    def scal(s, c, a): return [[s.R.mul(c, x) for x in u] for u in a]
    def neg(s, a): return s.scal(s.R.frac(Fr(-1)), a)
    def mul(s, a, b):
        R = s.R
        out = []
        for i in range(s.N):
            row = []
            for j in range(s.N):
                t = R.zero
                for k in range(s.N):
                    t = R.add(t, R.mul(a[i][k], b[k][j]))
                row.append(t)
            out.append(row)
        return out
    def rnd(s, k=1): return [[s.R.rnd(k) for _ in range(s.N)] for _ in range(s.N)]
    def tr(s, a):
        t = s.R.zero
        for i in range(s.N):
            t = s.R.add(t, a[i][i])
        return t
    def exp(s, a, top):
        r, t = s.I, s.I
        for k in range(1, top + 1):
            t = s.scal(s.R.frac(Fr(1, k)), s.mul(t, a))
            r = s.add(r, t)
        return r
    def log(s, g, top):
        n = s.add(g, s.neg(s.I))
        r, t = s.O, s.I
        for k in range(1, top + 1):
            t = s.mul(t, n)
            r = s.add(r, s.scal(s.R.frac(Fr((-1) ** (k + 1), k)), t))
        return r
    def ev(s, series, X, top):  # evaluate a noncommutative series
        cache = {(): s.I}
        def w(u):
            if u not in cache:
                cache[u] = s.mul(w(u[:-1]), X[u[-1]])
            return cache[u]
        out = s.O
        for u, c in series.items():
            if len(u) <= top:
                out = s.add(out, s.scal(s.R.frac(c), w(u)))
        return out


def comm(M, a, b, ai, bi):
    return M.mul(M.mul(a, b), M.mul(ai, bi))


# ---- series for pair (1), from potential.py (degree <= DMAX)
def series_pair1():
    Q, P, lw, err = po.symplectic_expansion(2)
    X1, X2, K = po.gen('x1'), po.gen('x2'), po.gen('k')
    eK, emK = po.exp(K), po.exp(po.scal(K, -1))
    Ad = lambda x: po.mul(po.mul(eK, x), emK)
    sub = {('Y', 0): X1, ('Z', 0): X2, ('Y', 1): Ad(X2), ('Z', 1): Ad(X1)}
    Qx = [po.subst(q, sub) for q in Q]
    Px = [po.subst(q, sub) for q in P]
    R = po.log(po.gcomm(X1, X2))
    Rp = po.scal(Ad(R), -1)
    inv = {'x1': po.gen('q1'), 'x2': po.gen('q2'), 'k': po.gen('k')}
    for it in range(po.DMAX):
        n1 = po.add(po.gen('q1'), po.subst(po.add(Qx[0], X1, -1), inv), -1)
        n2 = po.add(po.gen('q2'), po.subst(po.add(Qx[1], X2, -1), inv), -1)
        inv = {'x1': n1, 'x2': n2, 'k': po.gen('k')}
    Rq, Rpq = po.subst(R, inv), po.subst(Rp, inv)
    letters = ['q1', 'q2', 'k']
    T = {l: {} for l in letters}
    ph, t = {}, dict(Rq)
    for j in range(po.DMAX):
        ph = po.add(ph, t)
        t = po.scal(po.br(po.gen('k'), t), Fr(1, j + 2))
    T['k'] = po.scal(ph, -1)
    bch = po.log(po.mul(po.exp(po.gen('A')), po.exp(po.gen('B'))))
    for d in range(2, po.DMAX + 1):
        E = po.deg(bch, d)
        C = po.decompose(E, d)
        sb = {'A': Rq, 'B': Rpq}
        for l, r in (('A', Rq), ('B', Rpq)):
            if l in C:
                e1 = po.subst(C[l], sb)
                for a, ra in po.left(r).items():
                    T[a] = po.add(T[a], po.adpoly(ra, e1))
    Pq = [po.subst(q, inv) for q in Px]
    Zz = {'q1': po.add(Pq[0], T['q1'], -1), 'q2': po.add(Pq[1], T['q2'], -1), 'k': po.scal(T['k'], -1)}
    f0 = po.potential_from(Zz, letters)
    df = {l: po.cyc_der(f0, l) for l in letters}
    return Q, P, inv, T, Pq, f0, df


Q, P, inv, T, Pq, f0, df = series_pair1()


def test_pair1(R, N, m, trials):
    M = Mat(R, N)
    ok_w = ok_P = ok_flat = ok_crit = 0
    ctl_P = ctl_flat = 0
    nflat = 0
    for t in range(trials):
        # random field in the coordinates x1,x2,k ; half of the trials are flat (commuting x1,x2)
        flat = (t % 2 == 0)
        X1 = M.rnd()
        if flat:
            X2 = M.add(M.scal(R.frac(Fr(random.randrange(1, 5))), X1), M.scal(R.frac(Fr(random.randrange(5))), M.mul(X1, X1)))
        else:
            X2 = M.rnd()
        KK = M.rnd()
        top = m  # nn^{m+1} = 0
        ex = lambda a: M.exp(a, top)
        x1, x2, k = ex(X1), ex(X2), ex(KK)
        x1i, x2i, ki = ex(M.neg(X1)), ex(M.neg(X2)), ex(M.neg(KK))
        cj = lambda g: M.mul(M.mul(k, g), ki)
        # boundary elements y0,z0,y1,z1 of the group
        Y0, Z0 = X1, X2
        Y1, Z1 = M.log(cj(x2), top), M.log(cj(x1), top)
        bd = {('Y', 0): Y0, ('Z', 0): Z0, ('Y', 1): Y1, ('Z', 1): Z1}
        # (i) the surface word in the group against sum [Q_i,P_i]
        y = [ex(Y0), ex(Y1)]; z = [ex(Z0), ex(Z1)]
        yi = [ex(M.neg(Y0)), ex(M.neg(Y1))]; zi = [ex(M.neg(Z0)), ex(M.neg(Z1))]
        w = M.mul(comm(M, y[0], z[0], yi[0], zi[0]), comm(M, y[1], z[1], yi[1], zi[1]))
        Qv = [M.ev(q, bd, top) for q in Q]
        Pv = [M.ev(q, bd, top) for q in P]
        s = M.O
        for i in range(2):
            s = M.add(s, M.add(M.mul(Qv[i], Pv[i]), M.neg(M.mul(Pv[i], Qv[i]))))
        ok_w += (M.log(w, top) == s)
        # (ii) P = T_Q + d_Q f on all fields
        X = {'q1': Qv[0], 'q2': Qv[1], 'k': KK}
        Tv = {l: M.ev(T[l], X, top) for l in T}
        dv = {l: M.ev(df[l], X, top) for l in df}
        ok_P += all(Pv[i] == M.add(Tv['q%d' % (i + 1)], dv['q%d' % (i + 1)]) for i in range(2))
        # (iii) flat fields <-> critical points in K ; on them P = d_Q f
        isflat = comm(M, x1, x2, x1i, x2i) == M.I
        crit = dv['k'] == M.O
        ok_crit += (isflat == crit)
        if isflat:
            nflat += 1
            ok_flat += all(Pv[i] == dv['q%d' % (i + 1)] for i in range(2))
            # control: only the cubic part of f
            d3 = {l: {u: c for u, c in df[l].items() if len(u) <= 2} for l in df}
            ctl_flat += all(Pv[i] == M.ev(d3['q%d' % (i + 1)], X, top) for i in range(2))
    print("  %-18s N=%d: word = sum[Q,P] %d/%d ; P = T_Q + d_Q f %d/%d ; flat <=> d_K f = 0 %d/%d (flat: %d) ; P = d_Q f on flat %d/%d ; control (f up to degree 3) %d/%d"
          % (R.name(), N, ok_w, trials, ok_P, trials, ok_crit, trials, nflat, ok_flat, nflat, ctl_flat, nflat))


def test_qpower():
    # w = y^q [y,z]: with nn = p M(Z/p^{m+1}) the q-th power is invisible iff p^m | q
    for p, m, e in [(5, 2, 2), (5, 2, 1), (5, 3, 3), (5, 3, 2), (7, 2, 2), (7, 2, 1)]:
        R = RingP(p, m + 1)
        M = Mat(R, 2)
        agree = 0
        for t in range(40):
            Y, Z = M.rnd(), M.rnd()
            g = M.exp(Y, m)
            h = M.I
            for _ in range(p ** e):
                h = M.mul(h, g)
            agree += (h == M.I)
        print("  q = %d^%d, fields 1 + %d M_2(Z/%d^%d): y^q = 1 in %d of 40 random cases" % (p, e, p, p, m + 1, agree))


def heisenberg():
    # closed case (minus a ball): G = <x,y | r1 = [x,[x,y]], r2 = [y,[x,y]]>, sum [X_a,T_a] = 0.
    # log of z = [x,y] : Z ; R1 = log [x,z], R2 = log [y,z].  Identity among relations from z = [x,y] commuting with itself.
    # Lie form: T_x = [Y,[X,Y]] , T_y = -[X,[X,Y]] satisfy [X,T_x]+[Y,T_y] = [X,[Y,Z]]-[Y,[X,Z]] = [[X,Y],Z] = 0 ; f = -1/2 tr [X,Y]^2 .
    X, Y = po.gen('x'), po.gen('y')
    Z = po.br(X, Y)
    Tx, Ty = po.br(Y, Z), po.scal(po.br(X, Z), -1)
    s = po.add(po.br(X, Tx), po.br(Y, Ty))
    f = po.potential_from({'x': Tx, 'y': Ty}, ['x', 'y'])
    print("  identity [X,T_x]+[Y,T_y]=0:", not s, "; f =", {"".join(w): str(c) for w, c in f.items()},
          "; derivatives:", po.cyc_der(f, 'x') == Tx and po.cyc_der(f, 'y') == Ty)
    # flat small fields of the group against critical points of f (both: [x,y] central)
    res = []
    for R, N, m in [(RingP(7, 5), 2, 4), (RingE(7, 5), 2, 4), (RingE(5, 4), 2, 3)]:
        M = Mat(R, N)
        good = tot = fl = 0
        for t in range(300):
            mode = t % 3
            A = M.rnd(1); B = M.rnd(1)
            if mode == 1:
                B = M.rnd(2); A = M.rnd(2 if R.M > 4 else 1)
            if mode == 2:
                B = M.scal(R.frac(Fr(random.randrange(1, 5))), A)
            a, b = M.exp(A, m), M.exp(B, m)
            ai, bi = M.exp(M.neg(A), m), M.exp(M.neg(B), m)
            c = comm(M, a, b, ai, bi); ci = comm(M, b, a, bi, ai)
            flat = comm(M, a, c, ai, ci) == M.I and comm(M, b, c, bi, ci) == M.I
            V = {'x': A, 'y': B}
            crit = M.ev(Tx, V, m) == M.O and M.ev(Ty, V, m) == M.O
            good += flat == crit; tot += 1; fl += flat
        res.append("%s: %d/%d (flat %d)" % (R.name(), good, tot, fl))
    print("  flat <=> critical:", "; ".join(res))


if __name__ == "__main__":
    print("(A) genus two pair, T^2 x I with a one-handle:")
    for R, N, m in [(RingP(5, 4), 2, 3), (RingP(7, 6), 2, 5), (RingP(7, 5), 3, 4), (RingE(5, 4), 2, 3), (RingE(7, 6), 2, 5), (RingE(7, 5), 3, 4)]:
        test_pair1(R, N, m, 30 if N == 2 else 12)
    print("(B) the q-th power in the Demushkin word:")
    test_qpower()
    print("(C) closed case, Heisenberg manifold minus a ball:")
    heisenberg()
    print("(D) beyond class p-2 the coefficient condition is needed:")
    # p=3? take p=5, m=5 in equal characteristic: exp has 1/5!; the formulas are not defined
    bad = sorted(set(d for c in f0.values() for d in po.primes(c.denominator)))
    print("  primes in the denominators of f in degrees <= %d: %s" % (max(len(w) for w in f0), bad))
