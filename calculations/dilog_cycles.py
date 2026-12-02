# The dilogarithm cocycle against the string class on explicit bar 3-cycles (Claude, 2026-11-22).
# A bar cycle is mapped to decorated simplices by barycentric subdivision: each orbit of faces gets a random vector over O/w^n, in general position.
# Cycles: lens spaces [x|x^i|x], three-tori, Heisenberg nilmanifolds  s_t([a|b]-[b|a]) + [a|b|a].
import random, itertools, sys
from fractions import Fraction as Fr
from dilog import MixedRing, EqualRing, EE, Dhat, Dplain, zero
import string_kim as sk
from string_kim import Str
import string_iwahori as si
from string_iwahori import Iw, bch

random.seed(8)


# ------------ matrices over the rings of dilog.py
def mm(R, a, b):
    return tuple(tuple(R.lev(R.red(a[i][0] * b[0][j] + a[i][1] * b[1][j])) for j in range(2)) for i in range(2))


def mi(R, a):
    d = R.inv(R.red(a[0][0] * a[1][1] - a[0][1] * a[1][0]))
    return tuple(tuple(R.lev(R.red(x)) for x in row) for row in ((a[1][1] * d, -a[0][1] * d), (-a[1][0] * d, a[0][0] * d)))


def key(g):
    return tuple(x if isinstance(x, int) else x.v for row in g for x in row)


def ident(R):
    one = 1 if isinstance(R, MixedRing) else EE([1] + [0] * (R.prec - 1), R.p)
    z = 0 if isinstance(R, MixedRing) else EE([0] * R.prec, R.p)
    return ((one, z), (z, one))


def eq(R, a, b): return key(a) == key(b)


def low(x):
    """residue of a ring element"""
    return x if isinstance(x, int) else x.v[0]


def unip(R, g):
    """t with g = (1 t; 0 1) modulo w (g in the pro-p Iwahori group)"""
    return low(g[0][1]) * pow(low(g[1][1]) % R.p, -1, R.p) % R.p


def dil(R, cycle, plain=False):
    """evaluate Dhat on a bar 3-cycle: list of (coef, g1, g2, g3), elements of the pro-p Iwahori group.
    vertices get (1,0) + w(..), the other faces (r,1) + w(..) times a unit, r chosen greedily so that all flags are in general position"""
    I = ident(R)
    p = R.p
    F = {}
    tot = 0
    w = p if isinstance(R, MixedRing) else EE([0, 1] + [0] * (R.prec - 2), p)
    for coef, g1, g2, g3 in cycle:
        h = [I, g1, mm(R, g1, g2), mm(R, mm(R, g1, g2), g3)]
        hi = [mi(R, x) for x in h]
        t = [unip(R, x) for x in h]
        def res(face):
            return (F[fkey(face)][1] + t[face[0]]) % p
        def fkey(face):
            return tuple(key(mm(R, hi[face[0]], h[j])) for j in face[1:])
        def assign(face):
            k = fkey(face)
            if k in F:
                return
            if len(face) == 1:
                F[k] = ((R.lev(R.red(1 + w * R.rnd())), R.lev(R.red(w * R.rnd()))), None)
                return
            avoid = set()
            for m in range(2, len(face)):
                for sub in itertools.combinations(face, m):
                    avoid.add((res(sub) - t[face[0]]) % p)
            free = [r for r in range(p) if r not in avoid]
            if not free:
                raise RuntimeError("no residue left")
            r = min(free)
            un = random.randrange(1, p)
            F[k] = ((R.lev(R.red(r * un + w * R.rnd())), R.lev(R.red(un + w * R.rnd()))), r)
        def vec(face):
            f = F[fkey(face)][0]
            g = h[face[0]]
            return (R.lev(R.red(g[0][0] * f[0] + g[0][1] * f[1])), R.lev(R.red(g[1][0] * f[0] + g[1][1] * f[1])))
        for m in range(1, 5):
            for face in itertools.combinations(range(4), m):
                assign(face)
        for s in itertools.permutations(range(4)):
            sg = 1
            for i in range(4):
                for j in range(i):
                    if s[j] > s[i]:
                        sg = -sg
            vs = [vec(tuple(sorted(s[:k + 1]))) for k in range(4)]
            d = (Dplain if plain else Dhat)(R, vs)
            assert d is not None
            tot = tot + (coef * sg) * d
    return R.final(R.red(tot))


def T3(a, b, c):
    out = []
    L = [a, b, c]
    for s in itertools.permutations(range(3)):
        sg = 1
        for i in range(3):
            for j in range(i):
                if s[j] > s[i]:
                    sg = -sg
        out.append((sg, L[s[0]], L[s[1]], L[s[2]]))
    return out


def heis(R, t, b):
    ti, bi = mi(R, t), mi(R, b)
    a = mm(R, mm(R, t, b), mm(R, ti, bi))
    ph = lambda g: mm(R, mm(R, t, g), ti)
    if not (eq(R, mm(R, a, t), mm(R, t, a)) and eq(R, mm(R, a, b), mm(R, b, a))):
        return None
    out = []
    for sg, g, h in ((1, a, b), (-1, b, a)):
        out += [(sg, t, g, h), (-sg, ph(g), t, h), (sg, ph(g), ph(h), t)]
    out.append((1, a, b, a))
    return out


def lens(R, x, N):
    out = []
    g = ident(R)
    for i in range(N):
        out.append((1, x, g, x))
        g = mm(R, g, x)
    assert eq(R, g, ident(R))
    return out


def check_cycle(R, cyc):
    """boundary zero in the bar complex"""
    acc = {}
    def add(c, g, h):
        k = (key(g), key(h))
        acc[k] = acc.get(k, 0) + c
    for c, g1, g2, g3 in cyc:
        add(c, g2, g3); add(-c, mm(R, g1, g2), g3); add(c, g1, mm(R, g2, g3)); add(-c, g1, g2)
    return all(v == 0 for v in acc.values())


# ------------ small fields: string class of string_kim
class Small:
    def __init__(s, p, nu, kind):
        s.S = Str(p, 2 * nu, kind, 2)
        s.kind, s.p, s.nu, s.n = kind, p, nu, nu + 1
        s.R = MixedRing(p, nu + 1) if kind == 'Z' else EqualRing(p, nu + 1)
    def group(s, Y):
        """exp(w Y) modulo w^n as a matrix over the dilog ring; Y over A"""
        R, p = s.R, s.p
        if s.kind == 'Z':
            X = [[p * x for x in r] for r in Y]
            acc = [[1, 0], [0, 1]]
            t = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
            mod = p ** s.n
            T = [[1, 0], [0, 1]]
            for k in range(1, s.n + 1):
                T = [[sum(T[i][l] * X[l][j] for l in range(2)) for j in range(2)] for i in range(2)]
                f = pow(Fr(1).numerator, 1)
                inv = 1
                for q in range(2, k + 1):
                    inv = inv * pow(q, -1, p ** (s.n + 3)) % p ** (s.n + 3)
                acc = [[(acc[i][j] + T[i][j] * inv) % mod for j in range(2)] for i in range(2)]
            return tuple(tuple(x % mod for x in r) for r in acc)
        else:
            prec = R.prec
            X = [[EE([0] + list(x) + [0] * (prec - 1 - len(x)), p) for x in r] for r in Y]
            one, z = EE([1] + [0] * (prec - 1), p), EE([0] * prec, p)
            acc = [[one, z], [z, one]]
            T = [[one, z], [z, one]]
            inv = 1
            for k in range(1, s.n + 1):
                T = [[T[i][0] * X[0][j] + T[i][1] * X[1][j] for j in range(2)] for i in range(2)]
                inv = inv * pow(k, -1, p) % p
                acc = [[acc[i][j] + T[i][j] * inv for j in range(2)] for i in range(2)]
            return tuple(tuple(R.lev(x) for x in r) for r in acc)
    def log(s, g):
        """Y with exp(w Y) = g modulo w^n, Y modulo w^nu, over A"""
        R, p = s.R, s.p
        N = [[g[i][j] - (1 if i == j else 0) for j in range(2)] for i in range(2)]
        if s.kind == 'Z':
            mod = p ** (s.n + 3)
            acc = [[0, 0], [0, 0]]
            T = [[1, 0], [0, 1]]
            for k in range(1, s.n + 1):
                T = [[sum(T[i][l] * N[l][j] for l in range(2)) % mod for j in range(2)] for i in range(2)]
                c = pow(k, -1, mod) * (1 if k % 2 else -1)
                acc = [[(acc[i][j] + c * T[i][j]) % mod for j in range(2)] for i in range(2)]
            return [[(x % p ** s.n) // p for x in r] for r in acc]
        else:
            prec = R.prec
            one, z = EE([1] + [0] * (prec - 1), p), EE([0] * prec, p)
            acc = [[z, z], [z, z]]
            T = [[one, z], [z, one]]
            for k in range(1, s.n + 1):
                T = [[T[i][0] * N[0][j] + T[i][1] * N[1][j] for j in range(2)] for i in range(2)]
                c = pow(k, -1, p) * (1 if k % 2 else -1)
                acc = [[acc[i][j] + T[i][j] * c for j in range(2)] for i in range(2)]
            m = s.S.m
            return [[tuple(list(x.v[1:s.n]) + [0] * (m - s.nu)) for x in r] for r in acc]
    def string(s, cyc):
        S = s.S
        acc = S.R.zero
        for c, g1, g2, g3 in cyc:
            v = sk.cocycle(S, s.log(g1), s.log(g2), s.log(g3))
            acc = S.R.add(acc, S.R.mul(S.R.frac(Fr(c)), v))
        return acc
    def up(s, v):
        """w^2 v in w^2 O / w^{2n}"""
        if s.kind == 'Z':
            return s.p ** 2 * v % s.p ** (2 * s.n)
        return EE([0, 0] + list(v), s.p)
    def rnd0(s):
        """random trace zero matrix over A"""
        Y = s.S.rnd()
        R = s.S.R
        Y[1][1] = R.mul(R.frac(Fr(-1)), Y[0][0])
        return Y


def compare(name, sm, cyc, stat):
    if cyc is None:
        return
    assert check_cycle(sm.R, cyc), "not a cycle"
    d = dil(sm.R, cyc)
    c = sm.up(sm.string(cyc))
    if d is None:
        stat[name + ' no decoration'] = stat.get(name + ' no decoration', 0) + 1
        return
    st = stat.setdefault(name, [0, 0, 0, 0, 0, 0])
    st[0] += 1
    d2 = dil(sm.R, cyc)
    st[4] += zero(sm.R, d - d2)
    st[5] += zero(sm.R, dil(sm.R, cyc, True) - c) or zero(sm.R, dil(sm.R, cyc, True) + c)
    st[1] += zero(sm.R, d - c)
    st[2] += zero(sm.R, d + c)
    st[3] += not zero(sm.R, c)


def run_small(p, nu, kind, trials=4):
    sm = Small(p, nu, kind)
    S, R = sm.S, sm.R
    M = S.M
    stat = {}
    for t in range(trials):
        Y = sm.rnd0()
        N = p ** nu if kind == 'Z' else p
        if t < 2:
            compare('lens', sm, lens(R, sm.group(Y), N), stat)
        # torus
        A = sm.rnd0()
        pert = lambda: M.scal(S.w[S.nu - 1], sm.rnd0())
        sc = lambda: S.R.frac(Fr(random.randrange(1, 5)))
        Xs = [M.add(M.scal(sc(), A), pert()) for _ in range(3)]
        gs = [sm.group(X) for X in Xs]
        if all(eq(R, mm(R, gs[i], gs[j]), mm(R, gs[j], gs[i])) for i in range(3) for j in range(i)):
            compare('torus', sm, T3(*gs), stat)
        # nilmanifold
        X, Yy = sm.rnd0(), sm.rnd0()
        if nu > 2:
            X = M.scal(S.w[nu - 2], X)
        compare('nil', sm, heis(R, sm.group(X), sm.group(Yy)), stat)
    print("  small fields, %s: " % R.name + "; ".join("%s: %d cycles, Dhat = w^2 c at %d, Dhat = - w^2 c at %d, nonzero %d, independent of the decoration %d, control without correction %d" % (k, *v) if isinstance(v, list) else "%s %s" % (k, v) for k, v in stat.items()))
    sys.stdout.flush()


# ------------ Iwahori fields
class Iwa:
    def __init__(s, p, n):
        s.I = Iw(p, n)
        s.I.BCH = bch(s.I.K)
        s.p, s.n = p, n
        s.R = MixedRing(p, n)
    def group(s, X):
        p, mod = s.p, s.I.mod
        acc = [[1, 0], [0, 1]]
        T = [[1, 0], [0, 1]]
        inv = 1
        for k in range(1, 4 * s.n + 2):
            T = s.I.mul(T, X)
            inv = inv * pow(k, -1, mod) % mod if k < p else None
            if inv is None:
                break
            acc = s.I.add(acc, s.I.scal(inv, T))
        return tuple(tuple(x % p ** s.n for x in r) for r in acc)
    def log(s, g):
        N = [[g[i][j] - (1 if i == j else 0) for j in range(2)] for i in range(2)]
        acc = [[0, 0], [0, 0]]
        T = [[1, 0], [0, 1]]
        for k in range(1, s.p):
            T = s.I.mul(T, N)
            acc = s.I.add(acc, s.I.scal(s.I.q(Fr((-1) ** (k + 1), k)), T))
        return s.I.trim(acc)
    def string(s, cyc):
        return sum(c * si.cocycle(s.I, s.log(g1), s.log(g2), s.log(g3))[0] for c, g1, g2, g3 in cyc) % s.I.Am
    def up(s, v): return v


def run_iwahori(p, n, trials=4):
    iw = Iwa(p, n)
    R = iw.R
    stat = {}
    for t in range(trials):
        # nilmanifold with X not small
        X = iw.I.rnd_ii(1)
        while X[0][1] % p == 0:
            X = iw.I.rnd_ii(1)
        X[1][1] = -X[0][0] % iw.I.mod
        Y = [[p * random.randrange(iw.I.mod) % iw.I.mod, p * random.randrange(iw.I.mod) % iw.I.mod], [p * p * random.randrange(iw.I.mod) % iw.I.mod, 0]]
        Y[1][1] = -Y[0][0] % iw.I.mod
        compare('nil (not small)', iw, heis(R, iw.group(X), iw.group(Y)), stat)
        if t == 0:
            compare('lens (not small)', iw, lens(R, iw.group(X), p ** n), stat)
    print("  Iwahori fields, %s: " % R.name + "; ".join("%s: %d cycles, Dhat = c at %d, Dhat = - c at %d, nonzero %d, independent of the decoration %d, control without correction %d" % (k, *v) if isinstance(v, list) else "%s %s" % (k, v) for k, v in stat.items()))
    sys.stdout.flush()


if __name__ == "__main__":
    run_small(7, 1, 'Z', 4)
    run_small(7, 2, 'Z', 4)
    run_small(7, 2, 'E', 4)
    run_small(11, 1, 'Z', 3)
    run_small(11, 2, 'E', 3)
    run_iwahori(11, 2, 4)
    run_iwahori(13, 2, 3)
