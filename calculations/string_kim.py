# Kim's class from the polynomial string crossed module (Claude, 2026-11-22).
# A = O/w^m, m = 2 nu <= p-2.  PP = { sum_k s^k w^{k-1} Y_k , 1 <= k <= m } with bracket w[ , ].  V = w^nu M_N(A).
# nn = { eta in PP : eta(1) in V },  nn^ = nn + A,  X.(eta,a) = ( w[X,eta], -int_0^1 tr(X' eta) ds ).
# E = exp(nn^) -> exp(PP) -> Gamma = 1 + w M_N(O/w^{nu+1}) has kernel A: a class c in H^3(Gamma, A).
# Tests: (1) Lie crossed module identities; (2) T^2 x I with a one-handle: kappa = S_C on all fields that are flat mod w^nu;
# (3) T^3: the cocycle c on the fundamental cycle against w tr X[Y,Z]; (4) lens spaces, N = 1; (5) conjugation.
import random, itertools, sys
from fractions import Fraction as Fr
import potential as po
import potential_group as pg

random.seed(20261122)


class Str:
    def __init__(s, p, m, kind, N=2):
        s.p, s.m, s.N, s.nu = p, m, N, m // 2
        s.R = pg.RingP(p, m) if kind == 'Z' else pg.RingE(p, m)
        s.M = pg.Mat(s.R, N)
        R = s.R
        unif = R.frac(Fr(p)) if kind == 'Z' else tuple(1 if i == 1 else 0 for i in range(m))
        s.w = [R.one]
        for k in range(2 * m + 4):
            s.w.append(R.mul(s.w[-1], unif))
        s.zeroP = tuple(s.M.O for _ in range(m))
        s.bchterms = None

    # ---- PP
    def line(s, Y):
        return (Y,) + tuple(s.M.O for _ in range(s.m - 1))
    def addP(s, X, Z):
        return tuple(s.M.add(a, b) for a, b in zip(X, Z))
    def scalP(s, c, X):
        return tuple(s.M.scal(c, a) for a in X)
    def br(s, X, Z):  # coordinates: (bracket)_k = sum_{i+j=k} [X_i,Z_j]
        M = s.M
        out = [M.O] * s.m
        for i in range(s.m):
            for j in range(s.m - 1 - i):
                k = i + j + 1  # degrees i+1, j+1 -> i+j+2, index i+j+1
                c = M.add(M.mul(X[i], Z[j]), M.neg(M.mul(Z[j], X[i])))
                out[k] = M.add(out[k], c)
        return tuple(out)
    def at1(s, X):
        t = s.M.O
        for k in range(s.m):
            t = s.M.add(t, s.M.scal(s.w[k], X[k]))
        return t
    def om(s, X, E):  # - int tr(X' eta) ds
        R = s.R
        t = R.zero
        for i in range(1, s.m + 1):
            for j in range(1, s.m + 1):
                if i + j <= s.m + 1:
                    c = R.mul(R.frac(Fr(-i, i + j)), s.w[i + j - 2])
                    t = R.add(t, R.mul(c, s.M.tr(s.M.mul(X[i - 1], E[j - 1]))))
        return t
    # ---- semidirect Lie algebra (X, eta, a)
    def el(s, X=None, E=None, a=None):
        return (X or s.zeroP, E or s.zeroP, s.R.zero if a is None else a)
    def add(s, u, v):
        return (s.addP(u[0], v[0]), s.addP(u[1], v[1]), s.R.add(u[2], v[2]))
    def scal(s, c, u):
        return (s.scalP(c, u[0]), s.scalP(c, u[1]), s.R.mul(c, u[2]))
    def neg(s, u):
        return s.scal(s.R.frac(Fr(-1)), u)
    def brk(s, u, v):
        R = s.R
        X, E, a = u
        Z, F, b = v
        eta = s.addP(s.addP(s.br(X, F), s.scalP(R.frac(Fr(-1)), s.br(Z, E))), s.br(E, F))
        al = R.add(R.add(s.om(X, F), R.mul(R.frac(Fr(-1)), s.om(Z, E))), s.om(E, F))
        return (s.br(X, Z), eta, al)
    def lie(s, series, val, brk, add, scal, zero, top):
        # evaluate a Lie series (dict word -> Fr) with right-normed brackets (Dynkin)
        cache = {}
        def f(w):
            if len(w) == 1:
                return val[w[0]]
            if w not in cache:
                cache[w] = brk(val[w[0]], f(w[1:]))
            return cache[w]
        out = zero
        for w, c in series.items():
            if 1 <= len(w) <= top:
                out = add(out, scal(s.R.frac(c / len(w)), f(w)))
        return out
    def mul(s, u, v):
        return s.lie(BCH, {'A': u, 'B': v}, s.brk, s.add, s.scal, s.el(), s.m + 1)
    def prod(s, *l):
        t = l[0]
        for x in l[1:]:
            t = s.mul(t, x)
        return t
    def lieP(s, series, val):
        return s.lie(series, val, s.br, s.addP, s.scalP, s.zeroP, s.m)
    def mulP(s, X, Z):
        return s.lieP(BCH, {'A': X, 'B': Z})
    def normP(s, X):  # normal form: coefficients times w^{k-1}
        return tuple(s.M.scal(s.w[k], X[k]) for k in range(s.m))
    def inV(s, Y):
        return all(s.R.mul(x, s.w[s.m - s.nu]) == s.R.zero for row in Y for x in row)
    def brA(s, a, b):  # bracket w[ , ] on M_N(A)
        M = s.M
        return M.scal(s.w[1], M.add(M.mul(a, b), M.neg(M.mul(b, a))))
    def mulA(s, a, b):  # group law on M_N(A) in log coordinates
        return s.lie(BCH, {'A': a, 'B': b}, s.brA, s.M.add, s.M.scal, s.M.O, s.m)
    def trim(s, Y):  # canonical lift of Y mod V
        def t(x):
            if isinstance(x, tuple):
                return x[:s.nu] + (0,) * (s.m - s.nu)
            return x % s.p ** s.nu
        return [[t(x) for x in row] for row in Y]
    def rnd(s):
        return s.M.rnd(0)


BCH = po.log(po.mul(po.exp(po.gen('A')), po.exp(po.gen('B'))))
f0 = pg.f0


def test_lie(S, trials=20):
    ok1 = ok2 = ok3 = 0
    def rP():
        return tuple(S.rnd() for _ in range(S.m))
    def rN():  # eta(1) in V
        E = [S.rnd() for _ in range(S.m)]
        t = S.at1(E)
        v = S.M.scal(S.w[S.nu], S.rnd())
        E[0] = S.M.add(E[0], S.M.add(v, S.M.neg(t)))
        return tuple(E)
    for _ in range(trials):
        X, Z, E, F = rP(), rP(), rN(), rN()
        ok1 += S.inV(S.at1(E)) and S.om(E, F) == S.R.mul(S.R.frac(Fr(-1)), S.om(F, E))
        l = S.om(S.br(X, Z), E)
        r = S.R.add(S.om(X, S.br(Z, E)), S.R.mul(S.R.frac(Fr(-1)), S.om(Z, S.br(X, E))))
        ok2 += l == r
        ok3 += S.om(X, Z) == S.R.mul(S.R.frac(Fr(-1)), S.om(Z, X))  # control: not skew on PP
    print("   skew on nn %d/%d, cocycle identity %d/%d, control: skew on PP %d/%d" % (ok1, trials, ok2, trials, ok3, trials))


def fpot(S, val):  # tr f^w
    R, M = S.R, S.M
    t = R.zero
    for w, c in f0.items():
        if len(w) <= S.m + 1:
            q = M.I
            for l in w:
                q = M.mul(q, val[l])
            t = R.add(t, R.mul(R.mul(R.frac(c), S.w[len(w) - 2]), M.tr(q)))
    return t


def test_pair(S, trials=10):
    R, M = S.R, S.M
    ok = okN = c1 = c2 = c3 = nf = nfok = 0
    for t in range(trials):
        flat = t < trials * 2 // 3
        A1 = S.rnd()
        poly = M.add(M.scal(R.frac(Fr(random.randrange(1, 5))), A1), M.scal(R.frac(Fr(random.randrange(5))), M.mul(A1, A1)))
        if flat:  # w[X1,X2] = 0 mod w^nu, not more
            A2 = M.add(poly, M.scal(S.w[S.nu - 1], S.rnd()))
        else:
            A2 = S.rnd()
        K = S.rnd()
        x1, x2, k = S.el(S.line(A1)), S.el(S.line(A2)), S.el(S.line(K))
        r = S.prod(x1, x2, S.neg(x1), S.neg(x2))
        assert r[1] == S.zeroP
        rh = S.el(None, r[0])
        ew = S.prod(rh, S.prod(k, S.neg(rh), S.neg(k)))
        assert S.normP(ew[0]) == S.normP(S.zeroP)
        N, alpha = ew[1], ew[2]
        inV = S.inV(S.at1(r[0]))
        # boundary paths
        val = {('Y', 0): S.line(A1), ('Z', 0): S.line(A2), ('Y', 1): S.prod(k, x2, S.neg(k))[0], ('Z', 1): S.prod(k, x1, S.neg(k))[0]}
        Qs = [S.lieP(q, val) for q in pg.Q]
        Ps = [S.lieP(q, val) for q in pg.P]
        s0 = S.addP(S.br(Qs[0], Ps[0]), S.br(Qs[1], Ps[1]))
        okN += S.normP(s0) == S.normP(N)
        asym = R.zero
        for i in range(2):
            asym = R.add(asym, R.mul(R.frac(Fr(1, 2)), R.add(S.om(Qs[i], Ps[i]), R.mul(R.frac(Fr(-1)), S.om(Ps[i], Qs[i])))))
        kap = R.add(alpha, R.mul(R.frac(Fr(-1)), asym))
        Q1 = [S.at1(q) for q in Qs]
        P1 = [S.at1(q) for q in Ps]
        PQ = R.zero
        for i in range(2):
            PQ = R.add(PQ, M.tr(M.mul(P1[i], Q1[i])))
        f = fpot(S, {'q1': Q1[0], 'q2': Q1[1], 'k': K})
        SC = R.add(f, R.mul(R.frac(Fr(-1, 2)), PQ))
        if inV:
            nf += 1
            ok += kap == SC
            c1 += kap == f                    # control: without - PQ/2
            c2 += alpha == SC                 # control: without the boundary section
            c3 += kap == R.mul(R.frac(Fr(-1)), SC)
        else:
            nfok += kap == SC
    print("   T^2xI + handle: N(s) = sum[Q,P](s) %d/%d ; flat mod w^nu: %d, kappa = S_C at %d ; controls: without -PQ/2 %d, without section %d, sign %d ; on %d non-flat fields kappa = S_C at %d"
          % (okN, trials, nf, ok, c1, c2, c3, trials - nf, nfok))


def cocycle(S, X, Y, Z, logs=None):
    """c(x,y,z) for x = exp(X mod V) ... ; section sigma(x) = exp(s X~), X~ the canonical lift"""
    sig = lambda Y_: S.el(S.line(S.trim(Y_)))
    def eps(a, b):
        ab = S.mulA(S.trim(a), S.trim(b))
        u = S.prod(sig(a), sig(b), S.neg(sig(ab)))
        assert S.inV(S.at1(u[0]))
        return S.el(None, u[0]), ab
    exy, xy = eps(X, Y)
    eyz, yz = eps(Y, Z)
    ex_yz, _ = eps(X, yz)
    exy_z, _ = eps(xy, Z)
    sx = sig(X)
    lhs = S.prod(sx, eyz, S.neg(sx), ex_yz)
    rhs = S.prod(exy, exy_z)
    d = S.mul(lhs, S.neg(rhs))
    assert S.normP(d[0]) == S.normP(S.zeroP) and S.normP(d[1]) == S.normP(S.zeroP), "not in A"
    return d[2]


def test_T3(S, trials=6):
    R, M = S.R, S.M
    ok = okm = nz = 0
    for t in range(trials):
        A1 = S.rnd()
        pol = lambda: M.add(M.scal(R.frac(Fr(random.randrange(1, 5))), A1), M.scal(R.frac(Fr(random.randrange(5))), M.I))
        X = M.add(pol(), M.scal(S.w[S.nu - 1], S.rnd()))
        Y = M.add(pol(), M.scal(S.w[S.nu - 1], S.rnd()))
        Z = M.add(pol(), M.scal(S.w[S.nu - 1], S.rnd()))
        tot = R.zero
        L = [X, Y, Z]
        for pi in itertools.permutations(range(3)):
            sg = 1
            for i in range(3):
                for j in range(i):
                    if pi[j] > pi[i]:
                        sg = -sg
            tot = R.add(tot, R.mul(R.frac(Fr(sg)), cocycle(S, L[pi[0]], L[pi[1]], L[pi[2]])))
        Xt, Yt, Zt = S.trim(X), S.trim(Y), S.trim(Z)
        v = R.mul(S.w[1], M.tr(M.mul(Xt, M.add(M.mul(Yt, Zt), M.neg(M.mul(Zt, Yt))))))
        nz += v != R.zero
        ok += tot == v
        okm += tot == R.mul(R.frac(Fr(-1)), v)
    print("   T^3: c[fundamental cycle] = w tr X[Y,Z]: %d/%d, with sign -: %d/%d (nonzero values: %d)" % (ok, trials, okm, trials, nz))


def test_cocycle(S, trials=6):
    R = S.R
    good = 0
    for t in range(trials):
        L = [S.rnd() for _ in range(4)]
        m = lambda a, b: S.mulA(S.trim(a), S.trim(b))
        x, y, z, u = L
        d = R.zero
        for sg, tr_ in [(1, (y, z, u)), (-1, (m(x, y), z, u)), (1, (x, m(y, z), u)), (-1, (x, y, m(z, u))), (1, (x, y, z))]:
            d = R.add(d, R.mul(R.frac(Fr(sg)), cocycle(S, *tr_)))
        good += d == R.zero
    print("   dc = 0 at %d/%d random quadruples of Gamma" % (good, trials))


def test_lens(p, m, trials=20):
    S = Str(p, m, 'Z', N=1)
    R = S.R
    n = p ** S.nu
    ok = okm = 0
    for t in range(trials):
        x = [[random.randrange(p ** S.nu)]]
        tot = R.zero
        for i in range(n):
            xi = [[(i * x[0][0]) % n]]
            tot = R.add(tot, cocycle(S, x, xi, x))
        # L(n,1): f = n/2 K^2 ; S = n/2 x^2
        v = R.mul(R.frac(Fr(n, 2)), R.mul(x[0][0], x[0][0]))
        ok += tot == v
        okm += tot == R.mul(R.frac(Fr(-1)), v)
    print("   lens space L(%d,1), N=1, A = Z/%d^%d: sum c(x,x^i,x) = n x^2/2 at %d/%d, with sign -: %d/%d" % (n, p, m, ok, trials, okm, trials))


def test_conj(S, trials=8):
    """conjugation by g = exp Z carries sigma(b) to sigma(g b g^-1)"""
    R, M = S.R, S.M
    ok = 0
    for t in range(trials):
        Qs = [S.rnd(), S.rnd()]; Ps = [S.rnd(), S.rnd()]
        Z = S.rnd()
        z = S.el(S.line(Z))
        Nb = S.addP(S.br(S.line(Qs[0]), S.line(Ps[0])), S.br(S.line(Qs[1]), S.line(Ps[1])))
        e = S.prod(z, S.el(None, Nb), S.neg(z))  # transported point
        Qp = [S.prod(z, S.el(S.line(q)), S.neg(z))[0] for q in Qs]
        Pp = [S.prod(z, S.el(S.line(q)), S.neg(z))[0] for q in Ps]
        asym = R.zero
        for i in range(2):
            asym = R.add(asym, R.mul(R.frac(Fr(1, 2)), R.add(S.om(Qp[i], Pp[i]), R.mul(R.frac(Fr(-1)), S.om(Pp[i], Qp[i])))))
        ok += e[2] == asym
    print("   conjugation: kappa of the transported point is zero at %d/%d" % (ok, trials))


if __name__ == "__main__":
    for p, m, kind, N in [(5, 2, 'Z', 2), (7, 4, 'Z', 2), (5, 2, 'E', 2), (7, 4, 'E', 2), (7, 4, 'Z', 3)]:
        S = Str(p, m, kind, N)
        print("A = %s, N = %d, nu = %d:" % (S.R.name(), N, S.nu))
        test_lie(S)
        test_pair(S, 12 if N == 2 else 6)
        if N == 2:
            test_cocycle(S)
            test_T3(S)
            test_conj(S)
        sys.stdout.flush()
    test_lens(5, 2)
    test_lens(7, 2)
    test_lens(7, 4, 4)
