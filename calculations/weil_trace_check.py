# Check: Z_m (phase sum of Prop. 5.1.1) = Tr(W_T) on the Heisenberg space of the fibre torus.
# V = (Z/N^2)^2, lam(v,w) = v0*w1 - v1*w0, P = N*V, T = diag(c/a, c/b), ab = c^2, a,b,c in 1+pZ.
# Space: f(v+l) = e(m*lam(v,l)/N^2) f(v), l in P.  (W_T f)(v) = f(T^{-1} v).
import cmath, itertools, random
from math import gcd
def e(x, M): return cmath.exp(2j*cmath.pi*(x % M)/M)
def run(p, r, a, c, m):
    N = p**r; M = N*N
    b = c*c*pow(a, -1, M) % M
    mu, mui = c*pow(a,-1,M) % M, c*pow(b,-1,M) % M          # T = diag(mu, mui), mu*mui = 1
    assert mu*mui % M == 1
    lam = lambda v, w: (v[0]*w[1] - v[1]*w[0]) % M
    T  = lambda v: (mu*v[0] % M, mui*v[1] % M)
    Ti = lambda v: (mui*v[0] % M, mu*v[1] % M)
    cosets = list(itertools.product(range(N), repeat=2))       # representatives v_x = (u, v) with 0 <= u,v < N
    def delta(x, v):                                           # basis function of coset x at the point v
        if (v[0]-x[0]) % N or (v[1]-x[1]) % N: return 0
        l = ((v[0]-x[0]) % M, (v[1]-x[1]) % M)
        return e(m*lam(x, l), M)
    WT = lambda f: (lambda v: f(Ti(v)))
    # trace: coefficient of delta_x in W_T delta_x is (W_T delta_x)(v_x)
    diag = {x: WT(lambda v, x=x: delta(x, v))(x) for x in cosets}
    tr = sum(diag.values())
    # the paper's side: x_A = (u,v) in H^1(A,M)^t, tr(x cup beta x) = (b-a) u~ v~/(cN) in Z/N
    ci = pow(c, -1, M); Z = 0; ok_terms = True
    for (u, v) in cosets:
        fixed = ((mu-1)*u % N == 0) and ((mui-1)*v % N == 0)
        if not fixed:
            ok_terms &= abs(diag[(u, v)]) < 1e-12; continue
        val = (b-a)*u*v*ci % M
        assert val % N == 0
        ph = e(m*(val//N), N)
        ok_terms &= abs(ph - diag[(u, v)]) < 1e-9
        Z += ph
    # intertwining with Heisenberg operators rho(y) f(v) = e(m lam(y,v)/N^2) f(v-y)
    rho = lambda y, f: (lambda v: e(m*lam(y, v), M)*f(((v[0]-y[0]) % M, (v[1]-y[1]) % M)))
    ok_int = True
    for _ in range(6):
        y = (random.randrange(M), random.randrange(M)); x = random.choice(cosets)
        f = lambda v, x=x: delta(x, v)
        g1 = WT(rho(y, f)); g2 = rho(T(y), WT(f))
        for _ in range(8):
            v = (random.randrange(M), random.randrange(M))
            ok_int &= abs(g1(v) - g2(v)) < 1e-9
    return round(tr.real, 6), round(tr.imag, 6), round(Z.real, 6), round(Z.imag, 6), ok_terms, ok_int
random.seed(1)
print("p r a c m | Tr(W_T) | Z_m | entries agree | intertwines")
for (p, r) in [(3,1),(3,2),(5,1),(5,2),(7,1)]:
    N = p**r; M = N*N
    for _ in range(5):
        a = (1 + p*random.randrange(M//p)) % M; c = (1 + p*random.randrange(M//p)) % M
        m = random.randrange(1, N)
        t = run(p, r, a, c, m)
        print(p, r, a, c, m, '|', t[0], t[1], '|', t[2], t[3], '|', t[4], t[5])
# the paper's hypothesis: a=(1+p)^alpha, c=(1+p)^(1/2), 2 alpha != 1 mod p  ->  Z_m = p (p∤m), p^2 (p|m)
print("paper's case:")
for (p, r, alpha) in [(5,1,2),(5,2,2),(7,1,3),(37,1,13)]:
    N = p**r; M = N*N
    a = pow(1+p, alpha, M)
    # c = (1+p)^(1/2) mod M by Hensel
    c = 1
    for _ in range(40): c = (c + (1+p - c*c)*pow(2*c, -1, M)) % M
    assert c*c % M == (1+p) % M
    for m in ([1, 2, p] if N > p else [1, 2]):
        if p == 37 and m > 1: continue
        t = run(p, r, a, c, m % N if m % N else N)   # m = N means p | m
        print(p, r, 'alpha', alpha, 'm', m, '|', t[0], t[1], '|', t[2], t[3], '|', t[4], t[5])
