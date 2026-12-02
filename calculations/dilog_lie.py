# The Lie class of the dilogarithm cocycle (Claude, 2026-11-22).
# (1) exact: d0 d1 d2 D = - 1/2 / ((x0-x1)(x1-x2)(x0-x2)) for z = (x1-x2)/(x0-x2), and the alternating sum with vector fields is 1/2 tr X[Y,Z].
# (2) numerical (real, high precision): trilinear part of F(1,x,xy,xyz), F the barycentric cocycle, antisymmetrized = - 1/2 tr X[Y,Z].
# (3) the trilinear part of the flat string cocycle: 1/12 tr X[Y,Z], antisymmetrized + 1/2 tr X[Y,Z].
import itertools, random
from fractions import Fraction as Fr
import sympy as sp

x0, x1, x2 = sp.symbols('x0 x1 x2', positive=True)
a, b, c = x0 - x1, x1 - x2, x0 - x2
d0D = sp.Rational(1, 2) * ((sp.log(b) - sp.log(c)) * (1 / a - 1 / c) + (sp.log(a) - sp.log(c)) / c)
t = sp.simplify(sp.diff(sp.diff(d0D, x1), x2) + sp.Rational(1, 2) / (a * b * c))
print("(1) d0 d1 d2 D + 1/2/((x0-x1)(x1-x2)(x0-x2)) =", t)
# check d0D against dD = 1/2(log z dlog(1-z) - log(1-z) dlog z)
z = b / c
lz, l1 = sp.log(b) - sp.log(c), sp.log(a) - sp.log(c)
print("    d0 D:", sp.simplify(sp.Rational(1, 2) * (lz * sp.diff(l1, x0) - l1 * sp.diff(lz, x0)) - d0D))


def tr3(X, Y, Z):
    m = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    YZ, ZY = m(Y, Z), m(Z, Y)
    C = [[YZ[i][j] - ZY[i][j] for j in range(2)] for i in range(2)]
    P = m(X, C)
    return P[0][0] + P[1][1]


def xi(X, x):
    return X[0][1] + 2 * X[0][0] * x - X[1][0] * x * x


random.seed(1)
for _ in range(3):
    Ms = []
    for i in range(3):
        p, q, r = [Fr(random.randrange(-5, 6)) for _ in range(3)]
        Ms.append([[p, q], [r, -p]])
    xs = [Fr(1), Fr(4), Fr(9)]
    pref = Fr(-1, 2) / ((xs[0] - xs[1]) * (xs[1] - xs[2]) * (xs[0] - xs[2]))
    alt = 0
    for s in itertools.permutations(range(3)):
        sg = 1
        for i in range(3):
            for j in range(i):
                if s[j] > s[i]:
                    sg = -sg
        alt += sg * xi(Ms[s[0]], xs[0]) * xi(Ms[s[1]], xs[1]) * xi(Ms[s[2]], xs[2])
    print("    alternating sum =", pref * alt, ", 1/2 tr X[Y,Z] =", Fr(1, 2) * tr3(*Ms))

# (2)
import mpmath as mp
mp.mp.dps = 60


def mexp(X):
    return mp.expm(mp.matrix(X))


vs = [(mp.mpf(9), mp.mpf(1)), (mp.mpf(4), mp.mpf(1)), (mp.mpf(1), mp.mpf(1)), (mp.mpf(1), mp.mpf(0))]


def D(zz):
    return mp.polylog(2, zz).real + mp.log(zz) * mp.log(1 - zz) / 2


def Phi(hs):
    w = [h * mp.matrix(v) for h, v in zip(hs, vs)]
    det = lambda p, q: p[0] * q[1] - p[1] * q[0]
    z = det(w[0], w[3]) * det(w[1], w[2]) / (det(w[0], w[2]) * det(w[1], w[3]))
    return D(z)


def F(g):
    tot = mp.mpf(0)
    for s in itertools.permutations(range(4)):
        sg = 1
        for i in range(4):
            for j in range(i):
                if s[j] > s[i]:
                    sg = -sg
        tot += sg * Phi([g[min(s[:k + 1])] for k in range(4)])
    return tot


def f(X, Y, Z, t1, t2, t3):
    I = mp.eye(2)
    x, y, z = mexp(mp.matrix(X) * t1), mexp(mp.matrix(Y) * t2), mexp(mp.matrix(Z) * t3)
    return F([I, x, x * y, x * y * z])


def tri(X, Y, Z):
    e = mp.mpf(10) ** (-12)
    acc = mp.mpf(0)
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                acc += s1 * s2 * s3 * f(X, Y, Z, s1 * e, s2 * e, s3 * e)
    return acc / (8 * e ** 3)


X, Y, Z = [[1, 2], [3, -1]], [[0, 1], [-2, 0]], [[2, -1], [1, -2]]
alt = mp.mpf(0)
for s in itertools.permutations(range(3)):
    sg = 1
    for i in range(3):
        for j in range(i):
            if s[j] > s[i]:
                sg = -sg
    L = [X, Y, Z]
    alt += sg * tri(L[s[0]], L[s[1]], L[s[2]])
print("(2) antisymmetrized trilinear part of the barycentric cocycle:", mp.nstr(alt, 15), ", - 1/2 tr X[Y,Z] =", -Fr(1, 2) * tr3(X, Y, Z))
# signed counts of the flags
cnt = {}
for s in itertools.permutations(range(4)):
    sg = 1
    for i in range(4):
        for j in range(i):
            if s[j] > s[i]:
                sg = -sg
    k = (s[0], min(s[:2]), min(s[:3]))
    cnt[k] = cnt.get(k, 0) + sg
print("    flags that survive:", {k: v for k, v in sorted(cnt.items()) if v})
# (3)
s_ = sp.symbols('s')
print("(3) - int_0^1 (s^2-s)/2 ds =", -sp.integrate((s_ ** 2 - s_) / 2, (s_, 0, 1)), "; times 6:", -6 * sp.integrate((s_ ** 2 - s_) / 2, (s_, 0, 1)))
