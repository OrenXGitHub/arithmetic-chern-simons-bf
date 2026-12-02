# Values of the Iwahori string class on fields that are not small (Claude, 2026-11-22).
# (a) lens spaces: exp(X), X in ii with X_12 a unit, has order p^n in P; sum_i c(x,x^i,x) = - p^n tr(X^2)/2 mod p^{2n}.
# (b) Heisenberg: X in ii (X_12 unit), Y = p Y', Y' upper triangular mod p, n = 2: flat mod V, value = - tr([X,Y]^2)/2 mod p^4.
# (c) control: the same with X, Y conjugated by diag(p,1), which does not preserve V.
import random, sys
from fractions import Fraction as Fr
from string_iwahori import Iw, bch, cocycle

random.seed(5)


def lens(S, trials=3):
    p, n = S.p, S.n
    ok = nz = 0
    for _ in range(trials):
        X = S.rnd_ii(1)
        while X[0][1] % p == 0 or X[1][0] % p ** 2 == 0:
            X = S.rnd_ii(1)
        X = S.trim(X)
        tot = 0
        Xi = S.zero
        for i in range(p ** n):
            tot += cocycle(S, X, S.scal(i, X), X)[0]
        v = S.q(Fr(-p ** n, 2)) * S.tr(S.mul(X, X)) % S.Am
        nz += v != 0
        ok += (tot - v) % S.Am == 0
    print("  lens spaces, X not small: sum c(x,x^i,x) = - p^n tr X^2/2 at %d/%d (nonzero %d)" % (ok, trials, nz)); sys.stdout.flush()


def heis(S, trials=6):
    p, n = S.p, S.n
    ok = nz = fl = ctl = 0
    for _ in range(trials):
        X = S.rnd_ii(1)
        while X[0][1] % p == 0:
            X = S.rnd_ii(1)
        Y = [[p * random.randrange(S.mod) % S.mod, p * random.randrange(S.mod) % S.mod], [p * p * random.randrange(S.mod) % S.mod, p * random.randrange(S.mod) % S.mod]]
        x, y = S.el(S.line(X)), S.el(S.line(Y))
        nn = S.neg
        z = S.prod(x, y, nn(x), nn(y))
        r1 = S.prod(x, z, nn(x), nn(z))
        r2 = S.prod(y, z, nn(y), nn(z))
        if not (S.inV(S.at1(r1[0])) and S.inV(S.at1(r2[0]))):
            continue
        fl += 1
        h1, h2 = S.el(None, r1[0]), S.el(None, r2[0])
        a = S.prod(x, y, nn(x), nn(y)); b = S.prod(x, y, nn(x))
        tot = S.prod(a, nn(h2), nn(a), b, nn(h1), nn(b), x, h2, nn(x), h1)
        C = S.com(X, Y)
        v = S.q(Fr(-1, 2)) * S.tr(S.mul(C, C)) % S.Am
        nz += v != 0
        ok += tot[2] == v
        ctl += tot[2] == (-v) % S.Am
    print("  Heisenberg, X not small: value = - tr [X,Y]^2/2 at %d/%d (nonzero %d; control, sign +: %d)" % (ok, fl, nz, ctl)); sys.stdout.flush()


for p, n in [(7, 2), (11, 2)]:
    S = Iw(p, n)
    S.BCH = bch(S.K)
    print("p = %d, n = %d" % (p, n)); sys.stdout.flush()
    heis(S)
    if p == 7:
        lens(S, 2)
