# Check: dim HH_0(A_c, T A_c) equals the Verlinde count (1/|G|) sum sum zeta^lambda.
"""Twisted trace theorem: dim HH_0(A_c, T A_c) against the Verlinde count.

For small groups Gamma, levels c and residue sizes q, the script builds the
twisted groupoid algebra of the conjugation groupoid from shuffle products,
checks that omega is a 2-cocycle and that T_{q,c} is multiplicative, computes
the dimension of the twisted coinvariants by exact linear algebra over a
prime field containing the N-th roots of unity, and compares it with the
stabilizer-character count of the Verlinde formula.
"""
import itertools, cmath

from itertools import permutations

PR=1000000009
GEN=None
def findgen(p):
    # primitive root mod p
    f=[];n=p-1;d=2
    while d*d<=n:
        if n%d==0:
            f.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1: f.append(n)
    for g in range(2,p):
        if all(pow(g,(p-1)//x,p)!=1 for x in f): return g
def rank_mod(rows,D,p):
    piv={}
    r=0
    for v in rows:
        v=v[:]
        for col in range(D):
            if v[col]:
                if col in piv:
                    w=piv[col]; f=v[col]
                    v=[(a-f*b)%p for a,b in zip(v,w)]
                else:
                    inv=pow(v[col],p-2,p); v=[(a*inv)%p for a in v]
                    piv[col]=v; r+=1; break
    return r
def perm_group(n):
    els=list(permutations(range(n)))
    mul=lambda a,b: tuple(a[b[i]] for i in range(n))  # a*b = a after b
    return els,mul,tuple(range(n))
def cyclic(m):
    return list(range(m)), (lambda a,b:(a+b)%m), 0

def setup(els,mul,e):
    idx={x:i for i,x in enumerate(els)}
    M=[[idx[mul(a,b)] for b in els] for a in els]
    inv=[None]*len(els)
    for i in range(len(els)):
        for j in range(len(els)):
            if M[i][j]==idx[e]: inv[i]=j
    return idx,M,inv

def run(name, els, mul, e, cfun, N, q):
    idx,M,inv=setup(els,mul,e); n=len(els); E=idx[e]
    def m(*xs):
        r=E
        for x in xs: r=M[r][x]
        return r
    def pw(x,k):
        r=E
        for _ in range(k): r=M[r][x]
        return r
    c=lambda a,b,d: cfun(els[a],els[b],els[d])%N
    # sanity: c cocycle
    for a,b,d,f in itertools.product(range(n),repeat=4):
        v=(c(b,d,f)-c(m(a,b),d,f)+c(a,m(b,d),f)-c(a,b,m(d,f))+c(a,b,d))%N
        assert v==0
    # Verlinde count
    def hg(g,a,b): return (c(g,a,b)-c(a,g,b)+c(a,b,g))%N
    z=cmath.exp(2j*cmath.pi/N); tot=0
    ell=PR; zz=pow(GEN,(ell-1)//N,ell)
    for t in range(n):
        for s in range(n):
            if m(s,t,inv[s])!=pw(t,q): continue
            for g in range(n):
                if m(g,t)==m(t,g) and m(g,s)==m(s,g):
                    lam=(hg(g,s,t)-hg(g,pw(t,q),s)-sum(hg(g,pw(t,j),t) for j in range(1,q)))%N
                    tot+=z**lam
    verl=tot/n
    # Groupoid X=[G/G], arrow (g,t): t -> g t g^-1 ; composable (b after a)
    def tgt(g,t): return m(g,t,inv[g])
    # E(arrow (g,t), k) = g t^k
    def Earr(g,t,k): return m(g,pw(t,k)) if k>=0 else None
    # nerve chain of product: list of (Xarrow g or None(id), Zstep k) in application order, starting object t
    # evaluate c on E_* of a 3-simplex given in application order: arrows e1,e2,e3 (applied first..last)
    # bar notation [h1|h2|h3] has h3 applied first: so c(h3_last ... ) -> c(E(e3),E(e2),E(e1))
    def eval3(t, steps):
        hs=[]; obj=t
        for (g,k) in steps:
            hs.append(m(g,pw(obj,k))); obj=tgt(g,obj)
        return c(hs[2],hs[1],hs[0])
    def eval_shuffle(t, xarrows, zsteps):
        # xarrows: list of g (application order), zsteps: list of k; sum over shuffles with sign
        p,qq=len(xarrows),len(zsteps); res=0
        for pos in itertools.combinations(range(p+qq),qq):
            seq=[];xi=0;zi=0
            for i in range(p+qq):
                if i in pos: seq.append((E,zsteps[zi])); zi+=1
                else: seq.append((xarrows[xi],0)); xi+=1
            # sign: inversions between x-positions and z-positions (x after z counts)
            inv_count=sum(1 for i in range(p+qq) if i not in pos for jj in pos if i>jj)
            res+=(-1)**inv_count*eval3(t,seq)
        return res%N
    def omega(b,a,t):  # pair: a:(a,t) then b
        return eval_shuffle(t,[a,b],[1])
    def eta(g,t):  # beta_q = sum_{j=1}^{q-1}[j|1] : application order: 1 first then j
        return sum(eval_shuffle(t,[g],[1,j]) for j in range(1,q))%N
    arrows=[(g,t) for g in range(n) for t in range(n)]
    aid={a:i for i,a in enumerate(arrows)}
    # check omega is 2-cocycle on X: (d omega)(c3,c2,c1)= om(c2,c1)-om(c3c2,c1)+om(c3,c2c1)-om(c3,c2) ... use groupoid version
    for (g1,t) in arrows:
        t1=tgt(g1,t)
        for g2 in range(n):
            t2=tgt(g2,t1)
            for g3 in range(n):
                v=(omega(g2,g1,t)-omega(m(g3,g2),g1,t)+omega(g3,m(g2,g1),t)-omega(g3,g2,t1))%N
                assert v==0, "omega not cocycle"
    # twisted algebra: e_b e_a = z^{omega(b,a)} e_{ba}
    D=len(arrows)
    def prod(bi,ai):
        (b,tb),(a,ta)=arrows[bi],arrows[ai]
        if tb!=tgt(a,ta): return None
        return aid[(m(b,a),ta)], pow(zz,omega(b,a,ta),ell)
    def Tmap(ai):
        g,t=arrows[ai]
        return aid[(g,pw(t,q))], pow(zz,(-eta(g,t))%N,ell)
    # check T multiplicative on basis
    for bi in range(D):
        for ai in range(D):
            pr=prod(bi,ai)
            if pr is None: continue
            k,ph=pr; Tk,phk=Tmap(k)
            Tb,pb=Tmap(bi); Ta,pa=Tmap(ai)
            pr2=prod(Tb,Ta); assert pr2 is not None
            assert pr2[0]==Tk and (ph*phk-pb*pa*pr2[1])%ell==0, "T not multiplicative"
    rows=[]
    for xi in range(D):
        Tx,ptx=Tmap(xi)
        for mi in range(D):
            v=[0]*D
            r1=prod(Tx,mi)
            if r1: v[r1[0]]=(v[r1[0]]+ptx*r1[1])%ell
            r2=prod(mi,xi)
            if r2: v[r2[0]]=(v[r2[0]]-r2[1])%ell
            if any(v): rows.append(v)
    rk=rank_mod(rows,D,ell)
    print(name,"N=",N,"q=",q,"dim HH0 =",D-rk,"Verlinde =",round(verl.real,6),round(verl.imag,6))

GEN=findgen(PR)
# C3 level m=1
cyc=lambda N,mm: (lambda a,b,d: mm*a*((b+d)//N))
for q in (4,7,10,13,19):
    els,mul,e=cyclic(3); run("Z/3",els,mul,e,cyc(3,1),3,q)
# Z/9 with cocycle pulled back from carry on Z/3 (N=3)
pull=lambda a,b,d: (a%3)*(((b%3)+(d%3))//3)
for q in (4,7,10,13,19,28):
    els,mul,e=cyclic(9); run("Z/9 pull",els,mul,e,pull,3,q)
# Z/9 own carry level N=9
for q in (10,19,28,37):
    els,mul,e=cyclic(9); run("Z/9",els,mul,e,cyc(9,1),9,q)
# S3 with sign cocycle N=2
els,mul,e=perm_group(3)
def sgn(p):
    s=0
    for i in range(3):
        for j in range(i+1,3):
            if p[i]>p[j]: s+=1
    return s%2
csg=lambda a,b,d: sgn(a)*sgn(b)*sgn(d)
for q in (5,7,11,13,25):
    run("S3 sign",els,mul,e,csg,2,q)
