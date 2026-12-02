# H^1(SL_2(F_p), sl_2(F_p)) and H^1(SL_2(Z/p^2), sl_2(F_p)) by linear algebra on generators and relations (Claude, 2026-11-22).
# SL_2(Z/N) = <S,T | S^4, (ST)^3 = S^2, T^N, and for p >= 5 odd N one further relation> ; presentation (Behr-Mennicke, recalled):
#   SL_2(Z/N), N odd: <x,y | x^2 = (xy)^3, y^N = 1, x^4 = 1, (x y^4 x y^{(N+1)/2})^2 = 1>  with x = [[0,-1],[1,0]]-type, y = [[1,1],[0,1]].
# The order of the group is not needed: the presentation is checked by verifying the relations; Z^1 is computed from the relations,
# so a missing relation could only make the computed H^1 larger.  dim H^1 = dim Z^1 - dim sl_2 + dim H^0 (H^0 = 0).
import itertools, sys


def mm(a, b, N):
    return ((a[0] * b[0] + a[1] * b[2]) % N, (a[0] * b[1] + a[1] * b[3]) % N, (a[2] * b[0] + a[3] * b[2]) % N, (a[2] * b[1] + a[3] * b[3]) % N)


def inv(a, N):
    return (a[3] % N, -a[1] % N, -a[2] % N, a[0] % N)


def ad(g, p):
    # matrix of Ad(g) on basis e,h,f of sl_2(F_p)
    g = tuple(x % p for x in g)
    gi = inv(g, p)
    cols = []
    for m in [(0, 1, 0, 0), (1, 0, 0, -1), (0, 0, 1, 0)]:
        r = mm(mm(g, m, p), gi, p)
        cols.append((r[1] % p, r[0] % p, r[2] % p))
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def matmul(A, B, p):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) % p for j in range(len(B[0]))] for i in range(len(A))]


def matadd(A, B, p):
    return [[(x + y) % p for x, y in zip(u, v)] for u, v in zip(A, B)]


def rank(M, p):
    M = [r[:] for r in M]
    rk = 0
    for c in range(len(M[0])):
        piv = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = pow(M[rk][c], -1, p)
        M[rk] = [x * iv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def h1(p, n):
    N = p ** n
    x = (0, 1, N - 1, 0)
    y = (1, 1, 0, 1)
    gens = {'x': x, 'y': y}
    I = [[int(i == j) for j in range(3)] for i in range(3)]
    def word(w):
        g = (1, 0, 0, 1)
        for c, e in w:
            h = gens[c] if e > 0 else inv(gens[c], N)
            for _ in range(abs(e)):
                g = mm(g, h, N)
        return g
    def fox(w):
        # derivative of the word as a 3 x 6 matrix acting on (c(x), c(y))
        D = {'x': [[0] * 3 for _ in range(3)], 'y': [[0] * 3 for _ in range(3)]}
        P = I
        for c, e in w:
            A = ad(gens[c], p)
            Ai = ad(inv(gens[c], N), p)
            for _ in range(abs(e)):
                if e > 0:
                    D[c] = matadd(D[c], P, p)
                    P = matmul(P, A, p)
                else:
                    P = matmul(P, Ai, p)
                    D[c] = matadd(D[c], [[-t % p for t in r] for r in P], p)
        return [D['x'][i] + D['y'][i] for i in range(3)]
    rels = [[('x', 4)], [('x', 2)] + [('y', -1), ('x', -1)] * 3, [('y', N)]]
    m = (N + 1) // 2
    cand = [('x', 1), ('y', 4), ('x', 1), ('y', m)] * 2
    ident = (1, 0, 0, 1)
    minus = (N - 1, 0, 0, N - 1)
    out = []
    for r in rels:
        g = word(r)
        out.append(g)
    ok = [g == ident for g in out]
    use = [r for r, o in zip(rels, ok) if o]
    g = word(cand)
    if g == ident:
        use.append(cand)
        extra = "ok"
    elif g == minus:
        use.append(cand + [('x', 2)])
        extra = "ok with x^2"
    else:
        extra = "not a relation %s" % (g,)
    # x^2 = (xy)^3 or (xy)^3 = 1 variants
    for w in ([('x', 1), ('y', 1)] * 3, [('x', 1), ('y', 1)] * 3 + [('x', 2)]):
        if word(w) == ident:
            use.append(w)
    # central x^2
    use.append([('x', 2), ('y', 1), ('x', -2), ('y', -1)])
    assert all(word(r) == ident for r in use)
    M = [row for r in use for row in fox(r)]
    z1 = 6 - rank(M, p)
    h0 = 3 - rank([a for g in ('x', 'y') for a in matadd(ad(gens[g], p), [[-t for t in r] for r in I], p)], p)
    b1 = 3 - h0
    return z1 - b1, len(use), extra


for p in (5, 7, 11, 13, 17):
    print("p = %d: dim H^1(SL_2(F_p), sl_2) <= %s ; dim H^1(SL_2(Z/p^2), sl_2) <= %s" % (p, h1(p, 1), h1(p, 2)))
