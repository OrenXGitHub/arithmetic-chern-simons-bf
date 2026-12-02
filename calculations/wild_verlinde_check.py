#!/usr/bin/env python3
"""
Check of the Verlinde formula at a wild prime (Theorem thm:wild-verlinde) and of
the reduction on a circle (Proposition prop:circle-reduction).

D = <x_1,...,x_2g | x_1^w (x_1,x_2)...(x_{2g-1},x_{2g})>, (x,y) = x^-1 y^-1 x y,
w a power of p.  For a finite p-group H and a normalized 2-cocycle theta with
values in Z/N, N | w, let e(rho) in Z/N be the value of the relator on the lifts
(0,rho(x_i)) in the central extension of H by Z/N defined by theta.

Test A (two dimensions):
    (1/|H|) sum_rho zeta_N^{e(rho)}
        = sum over irreducible zeta^theta-projective characters chi of H
          with sigma_{1+w} chi = chi of (|H|/chi(1))^(2g-2).
  Left side: enumeration of all tuples.  Right side: the character table of the
  central extension, computed from its class algebra, with the Galois condition
  tested as chi(y^(1+w)) = chi(y).

Test B (three dimensions): for a group G with a normalized 3-cocycle c,
    dim H_D(G,c) = (number of orbits of fields with trivial stabilizer character)
                 = sum over classes [x] of the right side of Test A for
                   (C(x), theta_x),
  theta_x(a,b) = c(x,a,b) - c(a,x,b) + c(a,b,x), the slant product of c with the
  fundamental cycle [1] of the circle along (a,n) -> a x^n.
  For G cyclic the value is compared with N^(2g-1) gcd(N, m w/N).

Test C (orientation of the circle): the slant product of c with the cycle [a]
  is theta_{x^a}, and on C(x)
  theta_{x^a} - a theta_x = d psi_a,   psi_a(b) = sum_{j=1}^{a-1} c(sh([b] (x) [j|1])),
  (d psi)(b,d) = psi(d) - psi(bd) + psi(b).  So the class of theta_{x^a} is a
  times the class of theta_x: it depends on the volume class of the circle.

At the end the formula is evaluated at the invariants (w, g) of Q_3(mu_3),
Q_3(mu_9) and Q_5(mu_5).
"""
import itertools, cmath, math, sys, random
import mpmath as mp

# ---------------------------------------------------------------- groups
class Grp:
    def __init__(self, elems, mul, name):
        self.name = name
        self.el = list(elems)
        self.ix = {e: i for i, e in enumerate(self.el)}
        n = len(self.el)
        self.n = n
        self.T = [[self.ix[mul(a, b)] for b in self.el] for a in self.el]
        self.e = [i for i in range(n) if all(self.T[i][j] == j for j in range(n))][0]
        self.inv = [self.T[i].index(self.e) for i in range(n)]
        self.abelian = all(self.T[i][j] == self.T[j][i] for i in range(n) for j in range(i))
    def m(self, i, j):
        return self.T[i][j]
    def pw(self, i, k):
        r = self.e
        for _ in range(k):
            r = self.m(r, i)
        return r
    def comm(self, i, j):       # (x,y) = x^-1 y^-1 x y
        return self.m(self.m(self.inv[i], self.inv[j]), self.m(i, j))
    def classes(self):
        seen, out = set(), []
        for i in range(self.n):
            if i in seen:
                continue
            cl = sorted({self.m(self.m(k, i), self.inv[k]) for k in range(self.n)})
            seen.update(cl)
            out.append(cl)
        return out
    def centralizer(self, i):
        return [k for k in range(self.n) if self.m(k, i) == self.m(i, k)]

def cyclic(n):
    return Grp(range(n), lambda a, b: (a + b) % n, "Z/%d" % n)

def product(a, b):
    return Grp(itertools.product(range(a), range(b)),
               lambda x, y: ((x[0] + y[0]) % a, (x[1] + y[1]) % b), "Z/%d x Z/%d" % (a, b))

def heisenberg(p):
    return Grp(itertools.product(range(p), repeat=3),
               lambda x, y: ((x[0] + y[0]) % p, (x[1] + y[1]) % p,
                             (x[2] + y[2] + x[0] * y[1]) % p), "Heis(%d)" % p)

def metacyclic(p):
    q = 1 + p
    return Grp(itertools.product(range(p * p), range(p)),
               lambda x, y: ((x[0] + pow(q, x[1], p * p) * y[0]) % (p * p), (x[1] + y[1]) % p),
               "Z/%d:Z/%d" % (p * p, p))

def extension(H, theta, N):
    """Central extension of H by Z/N with cocycle theta (function of indices)."""
    els = [(z, h) for z in range(N) for h in range(H.n)]
    return Grp(els, lambda a, b: ((a[0] + b[0] + theta(a[1], b[1])) % N, H.m(a[1], b[1])),
               "ext(" + H.name + ")")

def subgroup(G, idx):
    """Subgroup of G on the index list idx, as a Grp with elements = indices of G."""
    return Grp(idx, lambda a, b: G.m(a, b), "sub(" + G.name + ")")

# ------------------------------------------------- left side: enumeration
def relator_distribution(E, lifts, w, g):
    """Distribution on E of x_1^w (x_1,x_2) ... (x_{2g-1},x_{2g}) over all
    tuples of the given lifts.  Returns an integer vector of length |E|."""
    first = [0] * E.n
    com = [0] * E.n
    for a in lifts:
        aw = E.pw(a, w)
        for b in lifts:
            c = E.comm(a, b)
            com[c] += 1
            first[E.m(aw, c)] += 1
    cur = first
    for _ in range(g - 1):
        nxt = [0] * E.n
        for i in range(E.n):
            if cur[i]:
                for j in range(E.n):
                    if com[j]:
                        nxt[E.m(i, j)] += cur[i] * com[j]
        cur = nxt
    return cur

def twisted_count(H, theta, N, w, g):
    """(1/|H|) sum_rho zeta_N^{e(rho)}, as a complex number."""
    E = extension(H, theta, N)
    lifts = [E.ix[(0, h)] for h in range(H.n)]
    dist = relator_distribution(E, lifts, w, g)
    zeta = cmath.exp(2j * cmath.pi / N)
    tot = 0
    for z in range(N):
        tot += int(dist[E.ix[(z, H.e)]]) * zeta ** z
    return tot / H.n

# --------------------------------- right side: characters of the extension
def character_table(E):
    """Irreducible characters of E.  Returns (classes, class-of-element, list of
    dicts class-index -> value).  Abelian groups: the homomorphisms to roots of
    unity, found from a generating set.  Otherwise: the class algebra is
    diagonalized numerically."""
    cls = E.classes()
    r = len(cls)
    cof = [0] * E.n
    for k, cl in enumerate(cls):
        for i in cl:
            cof[i] = k
    chars = []
    if E.abelian:
        # words in a generating set
        gens, word = [], {E.e: ()}
        for x in range(E.n):
            if x in word:
                continue
            gens.append(x)
            frontier = list(word.items())
            k, y = 1, x
            while y not in word:
                for (h, wd) in frontier:
                    word.setdefault(E.m(h, y), wd + ((len(gens) - 1, k),))
                k += 1
                y = E.m(y, x)
        order = lambda x: next(k for k in range(1, E.n + 1) if E.pw(x, k) == E.e)
        ex = max(order(x) for x in range(E.n))
        ords = [order(x) for x in gens]
        for ks in itertools.product(*[range(0, ex, ex // o) for o in ords]):
            f = {h: sum(ks[i] * k for (i, k) in wd) % ex for h, wd in word.items()}
            if all(f[E.m(a, b)] == (f[a] + f[b]) % ex for a in gens for b in range(E.n)):
                chars.append({cof[h]: cmath.exp(2j * cmath.pi * f[h] / ex) for h in range(E.n)})
        assert len(chars) == E.n
        return cls, cof, chars
    M = [[[0.0] * r for _ in range(r)] for _ in range(r)]   # K_i K_j = sum_k M[i][j][k] K_k
    for i, ci in enumerate(cls):
        for j, cj in enumerate(cls):
            for x in ci:
                for y in cj:
                    M[i][j][cof[E.m(x, y)]] += 1.0
            for k in range(r):
                M[i][j][k] /= len(cls[k])
    random.seed(1)
    coef = [random.gauss(0, 1) for _ in range(r)]
    A = mp.matrix(r, r)                 # A[k,j] = sum_i coef_i M[i][j][k]
    for j in range(r):
        for k in range(r):
            A[k, j] = sum(coef[i] * M[i][j][k] for i in range(r))
    vals, vecs = mp.eig(A)
    for t in range(r):
        v = [complex(vecs[k, t]) for k in range(r)]
        s = max(range(r), key=lambda k: abs(v[k]))
        om = [sum(M[i][j][s] * v[j] for j in range(r)) / v[s] for i in range(r)]
        d2 = E.n / sum(abs(om[i]) ** 2 / len(cls[i]) for i in range(r))
        d = int(round(math.sqrt(d2)))
        assert abs(d * d - d2) < 1e-6, d2
        chars.append({i: om[i] * d / len(cls[i]) for i in range(r)})
    assert sum(round(abs(ch[cof[E.e]])) ** 2 for ch in chars) == E.n
    return cls, cof, chars

def verlinde_sum(H, theta, N, w, g):
    """Sum over irreducible zeta^theta-characters of H fixed by sigma_{1+w}
    of (|H|/chi(1))^(2g-2); also returns the number of such characters and the
    number of all zeta^theta-characters."""
    E = extension(H, theta, N)
    cls, cof, chars = character_table(E)
    zeta = cmath.exp(2j * cmath.pi / N)
    gen = E.ix[(1 % N, H.e)]
    tot, nfix, nall = 0, 0, 0
    for ch in chars:
        d = ch[cof[E.e]].real
        if abs(ch[cof[gen]] - d * zeta) > 1e-6:
            continue                       # other central character
        nall += 1
        fixed = all(abs(ch[cof[E.pw(y, 1 + w)]] - ch[cof[y]]) < 1e-6 for y in range(E.n))
        if fixed:
            nfix += 1
            tot += (H.n / round(d)) ** (2 * g - 2)
    return tot, nfix, nall

# ---------------------------------------------------------------- cocycles
def carry(N):
    return lambda a, b: (a + b) // N

def check_2cocycle(H, theta, N):
    for a in range(H.n):
        for b in range(H.n):
            for c in range(H.n):
                if (theta(b, c) - theta(H.m(a, b), c) + theta(a, H.m(b, c)) - theta(a, b)) % N:
                    return False
    return all(theta(H.e, a) % N == 0 and theta(a, H.e) % N == 0 for a in range(H.n))

def check_3cocycle(G, c, N):
    R = range(G.n)
    for a in R:
        for b in R:
            for d in R:
                for f in R:
                    if (c(b, d, f) - c(G.m(a, b), d, f) + c(a, G.m(b, d), f)
                            - c(a, b, G.m(d, f)) + c(a, b, d)) % N:
                        return False
    return True

def slant(c, G, x):
    """theta_x(a,b) = c(x,a,b) - c(a,x,b) + c(a,b,x): the value of c on the image
    of sh([a|b] (x) [1]) under (a,n) -> a x^n."""
    return lambda a, b: c(x, a, b) - c(a, x, b) + c(a, b, x)

# ------------------------------------------------------------------ tests
fails = 0
def report(ok, msg):
    global fails
    if not ok:
        fails += 1
    print(("ok   " if ok else "FAIL ") + msg)
    sys.stdout.flush()

def test_A(H, theta, N, w, g, label):
    assert check_2cocycle(H, theta, N), label
    lhs = twisted_count(H, theta, N, w, g)
    rhs, nfix, nall = verlinde_sum(H, theta, N, w, g)
    report(abs(lhs - rhs) < 1e-6,
           "A  %-14s %-22s N=%d w=%d g=%d  count=%s  formula=%d  (fixed %d of %d characters)"
           % (H.name, label, N, w, g, round(lhs.real, 6), rhs, nfix, nall))

def formula_dim(G, c, N, w, g):
    """Right side of the theorem: sum over classes [x] and over the irreducible
    zeta^{theta_x}-characters of C(x) fixed by sigma_{1+w} of (|C(x)|/chi(1))^(2g-2)."""
    rhs = 0
    for cl in G.classes():
        x = cl[0]
        Cx = subgroup(G, G.centralizer(x))
        th = slant(c, G, x)
        theta = lambda a, b, Cx=Cx, th=th: th(Cx.el[a], Cx.el[b]) % N
        assert check_2cocycle(Cx, theta, N)
        rhs += verlinde_sum(Cx, theta, N, w, g)[0]
    return rhs

def test_B(G, c, N, w, g, label, cyclic_m=None):
    assert check_3cocycle(G, c, N), label
    zeta = cmath.exp(2j * cmath.pi / N)
    rhs = formula_dim(G, c, N, w, g)
    ext = {}
    def ext_of(k):
        if k not in ext:
            Ck = subgroup(G, G.centralizer(k))
            th = slant(c, G, k)
            theta = lambda a, b, Ck=Ck, th=th: th(Ck.el[a], Ck.el[b]) % N
            ext[k] = (Ck, extension(Ck, theta, N))
        return ext[k]
    # left side: orbits of fields with trivial stabilizer character
    fields = []
    for tup in itertools.product(range(G.n), repeat=2 * g):
        r = G.pw(tup[0], w)
        for i in range(g):
            r = G.m(r, G.comm(tup[2 * i], tup[2 * i + 1]))
        if r == G.e:
            fields.append(tup)
    fset = set(fields)
    seen, dim = set(), 0
    for rho in fields:
        if rho in seen:
            continue
        orbit = {tuple(G.m(G.m(k, t), G.inv[k]) for t in rho) for k in range(G.n)}
        assert orbit <= fset
        seen |= orbit
        stab = [k for k in range(G.n) if all(G.m(k, t) == G.m(t, k) for t in rho)]
        trivial = True
        for k in stab:
            Ck, E = ext_of(k)
            lifts = [E.ix[(0, Ck.ix[t])] for t in rho]
            v = E.pw(lifts[0], w)
            for i in range(g):
                v = E.m(v, E.comm(lifts[2 * i], lifts[2 * i + 1]))
            assert E.el[v][1] == Ck.e
            if E.el[v][0] % N:
                trivial = False
                break
        dim += trivial
    msg = "B  %-14s %-22s N=%d w=%d g=%d  dim=%d  formula=%d" % (G.name, label, N, w, g, dim, rhs)
    ok = dim == rhs
    if cyclic_m is not None:
        closed = N ** (2 * g - 1) * math.gcd(N, cyclic_m * w // N)
        msg += "  cyclic formula=%d" % closed
        ok = ok and dim == closed
    report(ok, msg)

def test_C(G, c, N, x, a, label):
    """theta_{x^a} - a theta_x = d psi on C(x), psi(b) = sum_{j<a} c-slant of [j|1]."""
    Cx = G.centralizer(x)
    xa = G.pw(x, a)
    def K(b, j):   # value of c on the image of sh([b] (x) [j|1])
        xj = G.pw(x, j)
        return c(b, xj, x) - c(xj, b, x) + c(xj, x, b)
    psi = {b: sum(K(b, j) for j in range(1, a)) for b in Cx}
    ok = True
    for b in Cx:
        for d in Cx:
            lhs = slant(c, G, xa)(b, d) - a * slant(c, G, x)(b, d)
            rhs = psi[d] - psi[G.m(b, d)] + psi[b]
            if (lhs - rhs) % N:
                ok = False
    report(ok, "C  %-14s %-22s N=%d  theta_{x^%d} - %d theta_x = d psi" % (G.name, label, N, a, a))

if __name__ == "__main__":
    # ---- Test A
    for p in (3, 5, 7):
        H = cyclic(p)
        for g in (1, 2):
            test_A(H, lambda a, b: 0, p, p, g, "theta=0")
            test_A(H, lambda a, b, p=p: carry(p)(a, b), p, p, g, "carry")
    H = cyclic(9)
    for w in (3, 9, 27):
        for g in (1, 2):
            test_A(H, lambda a, b: 0, 3, w, g, "theta=0")
            test_A(H, lambda a, b: carry(9)(a, b) % 3, 3, w, g, "carry mod 3")
    for w in (9, 27):
        test_A(H, lambda a, b: carry(9)(a, b), 9, w, 1, "carry, N=9")
        test_A(H, lambda a, b: 2 * carry(9)(a, b), 9, w, 2, "2 carry, N=9")
    for p in (3, 5):
        H = product(p, p)
        for g in (1, 2):
            test_A(H, lambda a, b: 0, p, p, g, "theta=0")
            test_A(H, lambda a, b, H=H, p=p: (H.el[a][0] * H.el[b][1]) % p, p, p, g, "a1 b2")
            test_A(H, lambda a, b, H=H, p=p: carry(p)(H.el[a][0], H.el[b][0]), p, p, g, "carry in 1st")
    H = product(9, 3)
    for w in (3, 9):
        test_A(H, lambda a, b: 0, 3, w, 1, "theta=0")
        test_A(H, lambda a, b, H=H: (H.el[a][0] * H.el[b][1]) % 3, 3, w, 1, "a1 b2")
        test_A(H, lambda a, b, H=H: (H.el[a][0] * H.el[b][1]) % 3, 3, w, 2, "a1 b2")
    for H in (heisenberg(3), metacyclic(3)):
        for w in (3, 9):
            for g in (1, 2):
                test_A(H, lambda a, b: 0, 3, w, g, "theta=0")
        test_A(H, lambda a, b, H=H: carry(3)(H.el[a][1], H.el[b][1]), 3, 3, 1, "carry in quotient")
        test_A(H, lambda a, b, H=H: carry(3)(H.el[a][1], H.el[b][1]), 3, 3, 2, "carry in quotient")

    # ---- Test B
    for (N, w, m, g) in ((3, 3, 1, 1), (3, 3, 1, 2), (3, 9, 1, 1), (9, 9, 1, 1), (9, 9, 3, 1),
                         (9, 27, 1, 1), (9, 27, 3, 1), (9, 9, 2, 2), (5, 5, 1, 1), (5, 5, 2, 2), (5, 25, 1, 1)):
        G = cyclic(N)
        test_B(G, lambda a, b, d, N=N, m=m: m * a * carry(N)(b, d), N, w, g, "m=%d" % m, cyclic_m=m)
    for p in (3, 5):
        G = product(p, p)
        el = G.el
        test_B(G, lambda a, b, d, el=el, p=p: el[a][0] * carry(p)(el[b][1], el[d][1]), p, p, 1, "x1 u beta x2")
        test_B(G, lambda a, b, d, el=el, p=p: el[a][0] * el[b][1] * el[d][1], p, p, 1, "x1 x2 x2")
        test_B(G, lambda a, b, d, el=el, p=p: el[a][0] * carry(p)(el[b][0], el[d][0])
               + el[a][0] * el[b][0] * el[d][1], p, p, 1, "x1 u beta x1 + x1 x1 x2")
    G = product(3, 3); el = G.el
    test_B(G, lambda a, b, d, el=el: el[a][0] * carry(3)(el[b][1], el[d][1]), 3, 3, 2, "x1 u beta x2")
    test_B(G, lambda a, b, d, el=el: el[a][0] * carry(3)(el[b][1], el[d][1]), 3, 9, 1, "x1 u beta x2")
    for G in (heisenberg(3), metacyclic(3)):
        el = G.el
        test_B(G, lambda a, b, d: 0, 3, 3, 1, "c=0")
        test_B(G, lambda a, b, d: 0, 3, 9, 1, "c=0")
        test_B(G, lambda a, b, d, el=el: el[a][1] * carry(3)(el[b][1], el[d][1]), 3, 3, 1, "y u beta y")
        test_B(G, lambda a, b, d, el=el: el[a][1] * carry(3)(el[b][1], el[d][1]), 3, 9, 1, "y u beta y")

    # ---- Test C
    G = cyclic(9)
    for a in (2, 4, 8):
        test_C(G, lambda u, b, d: u * carry(9)(b, d), 9, 1, a, "m=1")
    G = product(3, 3); el = G.el
    c = lambda a, b, d, el=el: el[a][0] * carry(3)(el[b][1], el[d][1]) + el[a][0] * el[b][0] * el[d][1]
    for x in (1, 3, 4):
        test_C(G, c, 3, x, 2, "x=%s" % (el[x],))
    G = heisenberg(3); el = G.el
    c = lambda a, b, d, el=el: el[a][1] * carry(3)(el[b][1], el[d][1])
    for x in (1, 3, 9, 13):
        test_C(G, c, 3, x, 2, "x=%s" % (el[x],))

    print("\nfailures: %d" % fails)

    # ---- values of the formula at local fields
    print("\nValues of the formula (not enumerated):")
    for G in (heisenberg(3), metacyclic(3)):
        el = G.el
        lev = lambda a, b, d, el=el: el[a][1] * carry(3)(el[b][1], el[d][1])
        for (field, w, g) in (("Q_3(mu_3)", 3, 2), ("Q_3(mu_9)", 9, 4)):
            print("   %-10s %-10s c=0: %d    c = y u beta y: %d"
                  % (G.name, field, formula_dim(G, lambda a, b, d: 0, 3, w, g), formula_dim(G, lev, 3, w, g)))
    G = product(5, 5); el = G.el
    lev = lambda a, b, d, el=el: el[a][0] * carry(5)(el[b][1], el[d][1])
    print("   %-10s %-10s c=0: %d    c = x1 u beta x2: %d"
          % (G.name, "Q_5(mu_5)", formula_dim(G, lambda a, b, d: 0, 5, 5, 3), formula_dim(G, lev, 5, 5, 3)))
