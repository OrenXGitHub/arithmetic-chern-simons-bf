# The dilogarithm cocycle on SL_2(Z/p^n) and SL_2(F_p[eps]/eps^n) (Claude, 2026-11-22).
# D on { z in O : z, 1-z units }, dD = 1/2 ( log z dlog(1-z) - log(1-z) dlog z ), log kills the roots of unity (constants).
#   mixed:  D(zeta) = p^2/(p^2-1) Li_2^{(p)}(zeta) at roots of unity ;  equal: D(constant) = 0.
# Decorations v_i in (O/w^n)^2, c_ij = det(v_i,v_j) units, lifts c~_ij in O ; u = log c03 + log c12 - log c02 - log c13, v = log c01 + log c23 - log c02 - log c13,
#   z~ = c03 c12/(c02 c13) (lifts),  Dhat = D(z~) + 1/2 u ( v - log(1-z~) )  in w^2 O / w^{2n}.
import random, itertools, sys
from fractions import Fraction as Fr

random.seed(4)


class Mixed:
    """O = Z_p modulo p^prec"""
    def __init__(s, p, n, guard=4):
        s.p, s.n, s.prec = p, n, 2 * n + guard
        s.mod = p ** s.prec
        s.out = p ** (2 * n)
        s.cacheD = {}
        s.name = "Z_%d, n = %d" % (p, n)
    def red(s, x): return x % s.mod
    def lev(s, x): return x % s.p ** s.n             # reduction modulo w^n, canonical lift
    def unit(s, x): return x % s.p != 0
    def inv(s, x): return pow(x, -1, s.mod)
    def teich(s, x):
        t = x % s.p
        for _ in range(s.prec + 1):
            t = pow(t, s.p, s.mod)
        return t
    def log(s, x):  # kills roots of unity
        y = x * s.inv(s.teich(x)) % s.mod
        h = y - 1                                     # divisible by p
        big = s.p ** (s.prec + 6)
        # use higher precision integers : recompute with lift
        t, r = 1, Fr(0)
        h = (y - 1)
        acc = 0
        pk = 1
        for k in range(1, 2 * s.prec + 4):
            pk = pk * h
            # h^k/k modulo p^prec
            kk, v = k, 0
            while kk % s.p == 0:
                kk //= s.p; v += 1
            num = pk // s.p ** v if pk % s.p ** v == 0 else None
            term = (num % s.mod) * pow(kk, -1, s.mod)
            acc += term if k % 2 else -term
        return acc % s.mod
    def exp(s, x):
        acc, t = 1, Fr(1)
        num, den = 1, 1
        r = 1
        for k in range(1, 2 * s.prec + 4):
            num *= x
            den *= k
            # num/den
            v = 0; d = den
            while d % s.p == 0:
                d //= s.p; v += 1
            r += (num // s.p ** v) * pow(d, -1, s.mod)
        return r % s.mod
    def half(s, x): return x * pow(2, -1, s.mod) % s.mod
    def q(s, f): return f.numerator * pow(f.denominator, -1, s.mod) % s.mod
    def Dzeta(s, z0):
        """D at the root of unity congruent to z0"""
        a = z0 % s.p
        if a in s.cacheD:
            return s.cacheD[a]
        ze = s.teich(a)
        N = s.p ** (2 * s.n - 2)                      # Li_2^{(p)} modulo p^{2n-2}
        acc, t = 0, 1
        for k in range(1, N):
            t = t * ze % s.mod
            if k % s.p:
                acc += t * pow(k * k, -1, s.mod)
        li = acc * s.inv((1 - pow(ze, N, s.mod)) % s.mod) % s.mod
        r = s.p ** 2 * s.inv(s.p ** 2 - 1) * li % s.mod
        s.cacheD[a] = r
        return r
    def D(s, z):
        """modulo p^{2n}"""
        ze = s.teich(z)
        L = s.log(z)
        M0 = s.log((1 - ze) % s.mod)
        # log(1 - zeta e^w) = M0 + sum m_k w^k ; derivative  - zeta e^w/(1 - zeta e^w) = 1 - 1/(1 - zeta e^w)
        K = s.prec + 2
        e = [pow(1, 1)]
        # power series of zeta e^w with rational coefficients: use Fractions for factorials
        fact = [Fr(1)]
        for k in range(1, K + 1):
            fact.append(fact[-1] / k)
        # g(w) = 1 - zeta e^w = (1-zeta) - zeta sum_{k>=1} w^k/k! ; coefficients zeta-linear; invert as series over Z_p[1/k!] -> scale w = p x to stay integral
        P = s.p
        gs = [(1 - ze) % s.mod] + [(-ze * s._pf(P ** k, fact[k])) % s.mod for k in range(1, K + 1)]
        inv0 = s.inv(gs[0])
        h = [inv0]
        for k in range(1, K + 1):
            h.append((-inv0 * sum(gs[j] * h[k - j] for j in range(1, k + 1))) % s.mod)
        # d/dx log g = g'/g , with x = w/p
        gp = [(k + 1) * gs[k + 1] % s.mod for k in range(K)]
        dl = [sum(gp[j] * h[k - j] for j in range(k + 1)) % s.mod for k in range(K)]
        # log g = M0 + sum_{k>=1} dl[k-1]/k x^k ;  x = t l , l = L/p
        l = L // s.p if L % s.p == 0 else None
        # D = D(zeta) + 1/2 L ( -M0 + sum_k m_k L^k (k-1)/(k+1) ), m_k L^k = dl[k-1]/k l^k
        acc = (-M0) % s.mod
        for k in range(1, K):
            c = Fr(k - 1, k * (k + 1))
            acc += s._mulfr(dl[k - 1] * pow(l, k, s.mod), c)
        return (s.Dzeta(z) + s.half(L) * acc) % s.out
    def _pf(s, a, f):
        # a * f for integer a divisible enough
        num = a * f.numerator
        den = f.denominator
        v = 0
        while den % s.p == 0:
            den //= s.p; v += 1
        assert num % s.p ** v == 0
        return (num // s.p ** v) * pow(den, -1, s.mod) % s.mod
    def _mulfr(s, a, f):
        num = a * f.numerator
        den = f.denominator
        v = 0
        while den % s.p == 0:
            den //= s.p; v += 1
        if v:
            # loses v digits; guard digits cover this
            num = num // s.p ** v
        return num * pow(den, -1, s.mod) % s.mod
    def rnd(s): return random.randrange(s.mod)
    def final(s, x): return x % s.out


class Equal:
    """O = F_p[[eps]] modulo eps^prec, prec = 2n ; elements are tuples"""
    def __init__(s, p, n):
        s.p, s.n, s.prec = p, n, 2 * n
        assert 2 * n < p
        s.name = "F_%d[[eps]], n = %d" % (p, n)
    def red(s, x): return x
    def lev(s, x): return x[:s.n] + (0,) * (s.prec - s.n)
    def unit(s, x): return x[0] % s.p != 0
    def add(s, a, b): return tuple((x + y) % s.p for x, y in zip(a, b))
    def mulr(s, a, b):
        r = [0] * s.prec
        for i, x in enumerate(a):
            if x:
                for j in range(s.prec - i):
                    r[i + j] += x * b[j]
        return tuple(t % s.p for t in r)
    def rnd(s): return tuple(random.randrange(s.p) for _ in range(s.prec))


# wrapper for Equal: element class with operators
class EE:
    __slots__ = ('v', 'p')
    def __init__(s, v, p): s.v, s.p = tuple(x % p for x in v), p
    def __add__(s, o): return EE([x + y for x, y in zip(s.v, s._c(o).v)], s.p)
    __radd__ = __add__
    def _c(s, o): return o if isinstance(o, EE) else EE([o] + [0] * (len(s.v) - 1), s.p)
    def __sub__(s, o): return EE([x - y for x, y in zip(s.v, s._c(o).v)], s.p)
    def __rsub__(s, o): return s._c(o) - s
    def __neg__(s): return EE([-x for x in s.v], s.p)
    def __mul__(s, o):
        o = s._c(o)
        n = len(s.v)
        r = [0] * n
        for i, x in enumerate(s.v):
            if x:
                for j in range(n - i):
                    r[i + j] += x * o.v[j]
        return EE(r, s.p)
    __rmul__ = __mul__
    def __eq__(s, o): return s.v == s._c(o).v
    def inv(s):
        n = len(s.v); a0 = pow(s.v[0], -1, s.p)
        h = [a0]
        for k in range(1, n):
            h.append(-a0 * sum(s.v[j] * h[k - j] for j in range(1, k + 1)) % s.p)
        return EE(h, s.p)
    def der(s): return EE([(k * x) for k, x in enumerate(s.v)], s.p)      # eps d/deps
    def integ(s): return EE([0] + [x * pow(k, -1, s.p) for k, x in enumerate(s.v) if k], s.p)
    def log(s): return (s.der() * s.inv()).integ()                          # kills constants


class EqualRing:
    def __init__(s, p, n):
        s.p, s.n, s.prec = p, n, 2 * n
        assert 2 * n < p
        s.name = "F_%d[[eps]], n = %d" % (p, n)
    def rnd(s): return EE([random.randrange(s.p) for _ in range(s.prec)], s.p)
    def lev(s, x): return EE(list(x.v[:s.n]) + [0] * (s.prec - s.n), s.p)
    def unit(s, x): return x.v[0] % s.p != 0
    def inv(s, x): return x.inv()
    def log(s, x): return x.log()
    def red(s, x): return x
    def half(s, x): return x * pow(2, -1, s.p)
    def D(s, z):
        lz, l1 = z.log(), (1 - z).log()
        return s.half((lz * l1.der() - l1 * lz.der()).integ())
    def final(s, x): return x


class MixedRing(Mixed):
    pass


def det(R, a, b): return R.red(a[0] * b[1] - a[1] * b[0])


def Dhat(R, vs):
    """vs: four vectors over O/w^n (entries canonical lifts)"""
    c = {}
    for i in range(4):
        for j in range(i + 1, 4):
            c[i, j] = R.lev(det(R, vs[i], vs[j]))
            if not R.unit(c[i, j]):
                return None
    lg = {k: R.log(x) for k, x in c.items()}
    u = R.red(lg[0, 3] + lg[1, 2] - lg[0, 2] - lg[1, 3])
    v = R.red(lg[0, 1] + lg[2, 3] - lg[0, 2] - lg[1, 3])
    z = R.red(c[0, 3] * c[1, 2] * R.inv(R.red(c[0, 2] * c[1, 3])))
    if not R.unit(R.red(1 - z)):
        return None
    e = R.red(v - R.log(R.red(1 - z)))
    return R.final(R.D(z) + R.half(R.red(u * e)))


def Dplain(R, vs):
    c = {}
    for i in range(4):
        for j in range(i + 1, 4):
            c[i, j] = R.lev(det(R, vs[i], vs[j]))
            if not R.unit(c[i, j]):
                return None
    z = R.red(c[0, 3] * c[1, 2] * R.inv(R.red(c[0, 2] * c[1, 3])))
    return R.final(R.D(z))


def zero(R, x):
    x = R.final(x)
    return x == 0 if isinstance(x, int) else all(t == 0 for t in x.v)


def test_D(R, trials=10):
    ok1 = ok2 = ok5 = div = T = 0
    while T < trials:
        z = R.rnd()
        if not R.unit(z) or not R.unit(R.red(1 - z)):
            continue
        T += 1
        a, b, c = R.D(z), R.D(R.red(1 - z)), R.D(R.inv(z))
        ok1 += zero(R, a + b)
        ok2 += zero(R, a + c)
        if isinstance(a, int):
            div += a % R.p ** 2 == 0
        else:
            div += a.v[0] == 0 and a.v[1] == 0
    T5 = 0
    while T5 < trials:
        xs = [R.rnd() for _ in range(5)]
        if not all(R.unit(R.red(xs[i] - xs[j])) for i in range(5) for j in range(i)):
            continue
        T5 += 1
        s = 0
        for i in range(5):
            y = xs[:i] + xs[i + 1:]
            z = R.red(R.red((y[0] - y[3]) * (y[1] - y[2])) * R.inv(R.red((y[0] - y[2]) * (y[1] - y[3]))))
            s = s + (R.D(z) if i % 2 == 0 else -R.D(z))
        ok5 += zero(R, s)
    print("  D: D(z)+D(1-z)=0 %d/%d, D(z)+D(1/z)=0 %d/%d, five-term relation %d/%d, divisible by w^2 %d/%d" % (ok1, T, ok2, T, ok5, T5, div, T))


def test_cocycle(R, trials=10):
    ok = plain = T = 0
    while T < trials:
        vs = [(R.lev(R.rnd()), R.lev(R.rnd())) for _ in range(5)]
        vals = [Dhat(R, vs[:i] + vs[i + 1:]) for i in range(5)]
        if any(x is None for x in vals):
            continue
        T += 1
        s = p = 0
        for i in range(5):
            s = s + (vals[i] if i % 2 == 0 else -vals[i])
            d = Dplain(R, vs[:i] + vs[i + 1:])
            p = p + (d if i % 2 == 0 else -d)
        ok += zero(R, s)
        plain += zero(R, p)
    print("  Dhat: cocycle on five decorations modulo w^n, values modulo w^{2n}: %d/%d (control, D of the lifts without correction: %d)" % (ok, T, plain)); sys.stdout.flush()


if __name__ == "__main__":
    for R in [MixedRing(7, 2), MixedRing(11, 2), MixedRing(7, 3), EqualRing(7, 3), EqualRing(11, 5)]:
        print(R.name)
        test_D(R, 8)
        test_cocycle(R, 8)
