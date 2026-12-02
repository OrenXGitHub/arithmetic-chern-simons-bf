# Noncommutative potentials for pairs (G,D): exact symbolic tests over Q (Claude, 2026-11-22).
# Noncommutative polynomials truncated above degree DMAX: dict word (tuple of letters) -> Fraction.
from fractions import Fraction as Fr
import sys

DMAX = 6


def add(a, b, s=1):
    r = dict(a)
    for w, c in b.items():
        r[w] = r.get(w, 0) + s * c
        if r[w] == 0:
            del r[w]
    return r


def scal(a, s):
    return {w: c * s for w, c in a.items()} if s else {}


def mul(a, b, dm=None):
    dm = dm or DMAX
    r = {}
    bl = {}
    for v, y in b.items():
        bl.setdefault(len(v), []).append((v, y))
    for u, x in a.items():
        lu = len(u)
        for lv, lst in bl.items():
            if lu + lv <= dm:
                for v, y in lst:
                    w = u + v
                    r[w] = r.get(w, 0) + x * y
    return {w: c for w, c in r.items() if c}


def br(a, b):
    return add(mul(a, b), mul(b, a), -1)


ONE = {(): Fr(1)}


def exp(a):
    r = dict(ONE)
    t = dict(ONE)
    for k in range(1, DMAX + 1):
        t = scal(mul(t, a), Fr(1, k))
        r = add(r, t)
    return r


def log(a):
    n = add(a, ONE, -1)
    r = {}
    t = dict(ONE)
    for k in range(1, DMAX + 1):
        t = mul(t, n)
        r = add(r, t, Fr((-1) ** (k + 1), k))
    return r


def gen(l):
    return {(l,): Fr(1)}


def deg(a, d):
    return {w: c for w, c in a.items() if len(w) == d}


def gcomm(x, y):  # x y x^-1 y^-1 for x = exp X etc.
    return mul(mul(exp(x), exp(y)), mul(exp(scal(x, -1)), exp(scal(y, -1))))


def left(a):  # a = sum X_l * a_l : returns dict l -> a_l
    r = {}
    for w, c in a.items():
        if w:
            r.setdefault(w[0], {})[w[1:]] = c
    return r


def dyn(a):  # Dynkin: word -> right-normed bracket
    cache = {}

    def f(w):
        if len(w) == 1:
            return gen(w[0])
        if w in cache:
            return cache[w]
        r = br(gen(w[0]), f(w[1:]))
        cache[w] = r
        return r
    out = {}
    for w, c in a.items():
        out = add(out, scal(f(w), c))
    return out


def decompose(E, k):  # Lie element of degree k: E = sum_l [X_l, C_l], C_l Lie
    return {l: scal(dyn(a), Fr(1, k)) for l, a in left(E).items()}


def subst(a, sub):
    out = {}
    cache = {(): dict(ONE)}

    def f(w):
        if w in cache:
            return cache[w]
        r = mul(f(w[:-1]), sub[w[-1]])
        cache[w] = r
        return r
    for w, c in a.items():
        out = add(out, scal(f(w), c))
    return out


def adword(w, x):  # associative word acting by iterated ad
    for l in reversed(w):
        x = br(gen(l), x)
    return x


def adpoly(a, x):
    out = {}
    for w, c in a.items():
        out = add(out, scal(adword(w, x), c))
    return out


def primes(n):
    s = set()
    d = 2
    while n > 1:
        if n % d == 0:
            s.add(d)
            n //= d
        else:
            d += 1
    return s


def denoms(a, d):
    s = set()
    for w, c in a.items():
        if len(w) == d:
            s |= primes(c.denominator)
    return sorted(s)


# ---------------- (1) symplectic expansion: letters Y0,Z0,Y1,Z1,.. ; Q_i,P_i with sum [Q_i,P_i] = log prod [y_i,z_i]
def symplectic_expansion(g):
    Y = [gen(('Y', i)) for i in range(g)]
    Z = [gen(('Z', i)) for i in range(g)]
    w = dict(ONE)
    for i in range(g):
        w = mul(w, gcomm(Y[i], Z[i]))
    lw = log(w)
    Q = [dict(y) for y in Y]
    P = [dict(z) for z in Z]
    for k in range(3, DMAX + 1):
        s = {}
        for i in range(g):
            s = add(s, br(Q[i], P[i]))
        E = deg(add(s, lw, -1), k)
        if not E:
            continue
        C = decompose(E, k)
        for i in range(g):
            if ('Y', i) in C:
                P[i] = add(P[i], C[('Y', i)], -1)
            if ('Z', i) in C:
                Q[i] = add(Q[i], C[('Z', i)])
    s = {}
    for i in range(g):
        s = add(s, br(Q[i], P[i]))
    return Q, P, lw, add(s, lw, -1)


def cyc_norm(f):
    # normal form of cyclic words
    r = {}
    for w, c in f.items():
        m = min(w[i:] + w[:i] for i in range(len(w)))
        r[m] = r.get(m, 0) + c
    return {w: c for w, c in r.items() if c}


def cyc_der(f, l):
    r = {}
    for w, c in f.items():
        for i in range(len(w)):
            if w[i] == l:
                v = w[i + 1:] + w[:i]
                r[v] = r.get(v, 0) + c
    return {w: c for w, c in r.items() if c}


def potential_from(Z, letters):
    # Z: dict letter -> series with sum [X_l, Z_l] = 0.  f = sum_d (1/d) cyc(sum X_l Z_l)
    f = {}
    for l in letters:
        f = add(f, mul(gen(l), Z[l]))
    f = {w: c / len(w) for w, c in f.items()}
    return cyc_norm(f)


if __name__ == "__main__":
    for g in (1, 2):
        Q, P, lw, err = symplectic_expansion(g)
        print("(1) genus %d: sum [Q_i,P_i] = log of the surface word up to degree %d: %s" % (g, DMAX, not err))
        print("    denominators of log w by degree:", {d: denoms(lw, d) for d in range(2, DMAX + 1)})
        print("    denominators of Q,P by degree:", {d: sorted(set(sum([denoms(x, d) for x in Q + P], []))) for d in range(1, DMAX)})

    # ---------------- (2) the pair: T^2 x I with a 1-handle joining its two ends.
    # G = <x1,x2,k | [x1,x2]>, boundary of genus 2: a0 = x1, b0 = x2, a1 = k x1 k^-1, b1 = k x2 k^-1,
    # surface word [a0,b0][b1,a1] = r * k r^-1 k^-1
    Q, P, lw, err = symplectic_expansion(2)
    X1, X2, K = gen('x1'), gen('x2'), gen('k')
    eK, emK = exp(K), exp(scal(K, -1))
    Ad = lambda x: mul(mul(eK, x), emK)
    sub = {('Y', 0): X1, ('Z', 0): X2, ('Y', 1): Ad(X2), ('Z', 1): Ad(X1)}
    Qx = [subst(q, sub) for q in Q]
    Px = [subst(q, sub) for q in P]
    R = log(gcomm(X1, X2))
    Rp = scal(Ad(R), -1)
    N = {}
    for i in range(2):
        N = add(N, br(Qx[i], Px[i]))
    print("(2) boundary word is r * (k r^-1 k^-1):", not add(N, log(mul(exp(R), exp(Rp))), -1))
    # new free generators Q1,Q2,K : invert x1,x2 as series in Q
    inv = {'x1': gen('q1'), 'x2': gen('q2'), 'k': gen('k')}
    for it in range(DMAX):
        n1 = add(gen('q1'), subst(add(Qx[0], X1, -1), inv), -1)
        n2 = add(gen('q2'), subst(add(Qx[1], X2, -1), inv), -1)
        inv = {'x1': n1, 'x2': n2, 'k': gen('k')}
    assert not add(subst(Qx[0], inv), gen('q1'), -1) and not add(subst(Qx[1], inv), gen('q2'), -1)
    Pq = [subst(q, inv) for q in Px]
    Rq = subst(R, inv)
    Rpq = subst(Rp, inv)
    Nq = subst(N, inv)
    letters = ['q1', 'q2', 'k']
    # T_a in the ideal of R with N = sum [X_a, T_a]:  N = BCH(R,R'), R' = -e^{ad K} R
    T = {l: {} for l in letters}
    # R + R' = -[K, phi(ad K) R]
    ph = {}
    t = dict(Rq)
    for j in range(0, DMAX):
        ph = add(ph, scal(t, Fr(1, 1)) if j == 0 else scal(t, 1))
        t = scal(br(gen('k'), t), Fr(1, j + 2))
    T['k'] = scal(ph, -1)
    # higher BCH terms: Lie series in two letters A,B
    bch = log(mul(exp(gen('A')), exp(gen('B'))))
    for d in range(2, DMAX + 1):
        E = deg(bch, d)
        C = decompose(E, d)
        sb = {'A': Rq, 'B': Rpq}
        for l, r in (('A', Rq), ('B', Rpq)):
            if l in C:
                e1 = subst(C[l], sb)
                for a, ra in left(r).items():
                    T[a] = add(T[a], adpoly(ra, e1))
    s = {}
    for l in letters:
        s = add(s, br(gen(l), T[l]))
    print("    N = sum [X_a, T_a] with T_a in the ideal of R, up to degree %d: %s" % (DMAX, not add(Nq, s, -1)))
    Zz = {'q1': add(Pq[0], T['q1'], -1), 'q2': add(Pq[1], T['q2'], -1), 'k': scal(T['k'], -1)}
    s = {}
    for l in letters:
        s = add(s, br(gen(l), Zz[l]))
    print("    sum [X_a, Z_a] = 0:", not s)
    f0 = potential_from(Zz, letters)
    ok = all(not {w: c for w, c in add(cyc_der(f0, l), Zz[l], -1).items() if len(w) <= DMAX - 1} for l in letters)
    print("    Z_a = d f_0 / d X_a in degrees <= %d: %s" % (DMAX - 1, ok))
    f = scal(f0, -1)
    print("    f in degrees 2,3:", {"".join(w): str(c) for w, c in f.items() if len(w) <= 3})
    print("    number of cyclic words of f by degree:", {d: len(deg(f, d)) for d in range(2, DMAX + 1)}, " denominators:", {d: denoms(f, d) for d in range(2, DMAX + 1)})
    print("    relation: T_K = -R + higher:", {"".join(w): str(c) for w, c in deg(T['k'], 2).items()}, {"".join(w): str(c) for w, c in deg(Rq, 2).items()})
    # control: perturb P by a non-potential term: then no potential
    Zb = dict(Zz)
    Zb['q1'] = add(Zz['q1'], br(gen('q2'), gen('k')))
    s = {}
    for l in letters:
        s = add(s, br(gen(l), Zb[l]))
    print("    control (P_1 changed by [q2,k]): sum [X_a,Z_a] = 0?", not s, "; derivatives of the Euler potential agree?",
          all(not {w: c for w, c in add(cyc_der(potential_from(Zb, letters), l), Zb[l], -1).items() if len(w) <= DMAX - 1} for l in letters))
