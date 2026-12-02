# Values (Claude, 2026-11-22).
# (1) The p-adic volume 2 D(zeta_6) of the figure-eight knot complement, p = 1 mod 3: valuation and leading digit.
# (2) The pro-p Iwahori group of SL_2(Z_p): f = 1/2 [X,Y]^2 - 2p XY at X = E_12, Y = p E_21: relations and value -p^2.
# (3) D(z)/p^2 mod p depends on z mod p^2; D mod p^{n+1} depends on z mod p^n (random test), D mod p^{n+2} does not.
import random
from fractions import Fraction as Fr
from dilog import MixedRing

random.seed(2)
print("(1) p-adic volume of the figure-eight knot complement, 2 D(zeta_6):")
for p in (7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97):
    R = MixedRing(p, 2)
    z = next(x for x in range(2, p) if pow(x, 6, p) == 1 and pow(x, 3, p) != 1 and pow(x, 2, p) != 1)
    d = 2 * R.Dzeta(z) % p ** 4
    v = 0
    while d and d % p == 0:
        d //= p; v += 1
    print("    p = %d: valuation %d, leading digit %d" % (p, v, d % p))


def mul(a, b): return [[sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def sub(a, b): return [[x - y for x, y in zip(u, v)] for u, v in zip(a, b)]
def scal(c, a): return [[c * x for x in u] for u in a]
def com(a, b): return sub(mul(a, b), mul(b, a))
def tr(a): return a[0][0] + a[1][1]


print("(2) pro-p Iwahori group of SL_2(Z_p):")
for p in (7, 37):
    X, Y = [[0, 1], [0, 0]], [[0, 0], [p, 0]]
    r1 = sub(com(Y, com(X, Y)), scal(2 * p, Y))
    r2 = sub(scal(-1, com(X, com(X, Y))), scal(2 * p, X))
    val = Fr(1, 2) * tr(mul(com(X, Y), com(X, Y))) - 2 * p * tr(mul(X, Y))
    print("    p = %d: relations zero: %s %s ; f = %s = -p^2: %s" % (p, all(x == 0 for u in r1 for x in u), all(x == 0 for u in r2 for x in u), val, val == -p * p))
print("(3) dependence on the residue:")
for p, n in ((7, 2), (11, 2), (7, 3)):
    R = MixedRing(p, n)
    ok = bad = T = 0
    while T < 30:
        z = R.rnd()
        if not R.unit(z) or not R.unit(1 - z):
            continue
        T += 1
        z2 = z + p ** n * R.rnd()
        d = (R.D(z) - R.D(R.red(z2))) % p ** (2 * n)
        ok += d % p ** (n + 1) == 0
        bad += d % p ** (n + 2) == 0
    print("    p = %d, n = %d: D(z) = D(z + p^n y) mod p^{n+1}: %d/30 ; mod p^{n+2}: %d/30" % (p, n, ok, bad))
