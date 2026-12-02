# The potential theorem and Kim's invariant for fields with values in the pro-p Iwahori group (Claude, 2026-11-22).
# Fields X in ii (not small: X_12 a unit), V = p^n M_2(Z_p), A' = p^2 Z/p^{2n}, torsor coordinate kappa in p Z/p^{2n}.
# (1) pair T^2 x I with a one-handle: off-shell identity P = d_Q f + T_Q in ii, flat <=> d_K f in V, kappa = S_C.
# (2) the genus three pair of string_kim4 (potential beginning with <[X,Y],[Z,U]>): kappa independent of the path and of the lift of K; value mod p^{..}.
import random, sys
from fractions import Fraction as Fr
import potential as po
import potential_group as pg
from string_iwahori import Iw, bch

random.seed(17)


class F(Iw):
    def lieP(s, series, val):
        # Lie series evaluated in the path algebra (right-normed brackets)
        ser = {w: c for w, c in series.items() if 1 <= len(w) <= s.K}
        return s.lie(ser, val, s.br, s.addP, s.scalP, s.zeroP)
    def lieM(s, series, val, top):
        ser = {w: c for w, c in series.items() if 1 <= len(w) <= top}
        return s.lie(ser, val, s.com, s.add, s.scal, s.zero)
    def ev(s, series, val, top):
        cache = {(): [[1, 0], [0, 1]]}
        def w(u):
            if u not in cache:
                cache[u] = s.mul(w(u[:-1]), val[u[-1]])
            return cache[u]
        out = s.zero
        for u, c in series.items():
            if len(u) <= top:
                out = s.add(out, s.scal(s.q(c), w(u)))
        return out
    def randpath(s, X):
        """path in PP with end point X (mod deg)"""
        P = [s.zero] + [s.rnd_ii(k) for k in range(2, s.K + 1)]
        t = s.zero
        for a in P:
            t = s.add(t, a)
        P[0] = s.add(X, s.scal(-1, t))
        return tuple(P)


def unit12(S):
    X = S.rnd_ii(1)
    while X[0][1] % S.p == 0:
        X = S.rnd_ii(1)
    return X


def pair1(S, trials=6):
    p, n = S.p, S.n
    ok = fl = nonsmall = 0
    ctl = 0
    for t in range(trials):
        A1 = unit12(S)
        A2 = S.add(S.scal(random.randrange(1, p), A1), S.scal(random.randrange(p), S.mul(A1, S.mul(A1, A1))))
        A2 = S.add(A2, S.scal(p ** n, [[random.randrange(S.mod) for _ in range(2)] for _ in range(2)]))
        K = unit12(S)
        for rep in range(2):
            mk = (lambda X: S.el(S.line(X))) if rep == 0 else (lambda X: S.el(S.randpath(X)))
            x1, x2, k = mk(A1), mk(A2), mk(K)
            r = S.prod(x1, x2, S.neg(x1), S.neg(x2))
            if not S.inV(S.at1(r[0])):
                continue
            fl += 1
            rh = S.el(None, r[0])
            ew = S.prod(rh, S.prod(k, S.neg(rh), S.neg(k)))
            val = {('Y', 0): x1[0], ('Z', 0): x2[0], ('Y', 1): S.prod(k, x2, S.neg(k))[0], ('Z', 1): S.prod(k, x1, S.neg(k))[0]}
            Qs = [S.lieP(q, val) for q in pg.Q]
            Ps = [S.lieP(q, val) for q in pg.P]
            asym = 0
            for i in range(2):
                asym += S.q(Fr(1, 2)) * (S.om(Qs[i], Ps[i]) - S.om(Ps[i], Qs[i]))
            kap = (ew[2] - asym) % S.Am
            Q1 = [S.at1(q) for q in Qs]; P1 = [S.at1(q) for q in Ps]
            PQ = sum(S.tr(S.mul(P1[i], Q1[i])) for i in range(2))
            f = S.tr(S.ev(pg.f0, {'q1': Q1[0], 'q2': Q1[1], 'k': K}, 6))
            SC = (f - S.q(Fr(1, 2)) * PQ) % S.Am
            ok += kap == SC
            ctl += ew[2] % S.Am == SC
    print("  T^2 x I + handle, Iwahori fields: kappa = S_C at %d/%d (control, alpha alone: %d)" % (ok, fl, ctl)); sys.stdout.flush()


if __name__ == "__main__":
    for p, n in [(7, 2), (11, 2)]:
        S = F(p, n)
        S.BCH = bch(min(S.K, 6))
        print("p = %d, n = %d, K = %d" % (p, n, S.K))
        pair1(S, 4)
