# Framing change at a tame prime and the ribbon element of the twisted groupoid algebra A_c.
# Conventions of the manuscript (Section 4.2): arrows (g,t): t -> g t g^-1; e_b e_a = zeta^{omega(b,a)} e_{ba};
# T(e_a) = zeta^{-eta_q(a)} e_{P_q(a)}; HH_0 = A_c / span{T(a) m - m a}.  Phases are integers mod N.
import itertools, cmath
from fractions import Fraction
from collections import Counter
def run(name, elems, mul, inv, c, N, q, order):
    one=[x for x in elems if all(mul(x,y)==y for y in elems)][0]
    def pw(t,k):
        r=one
        for _ in range(k % order(t)): r=mul(r,t)
        return r
    conj=lambda g,t: mul(mul(g,t),inv(g))
    def omega(b,a,t):      # b after a, a an arrow out of t
        return (c(b,a,t)-c(b,conj(a,t),a)+c(conj(mul(b,a),t),b,a))%N
    def K(g,a,b): return (c(g,a,b)-c(conj(g,a),g,b)+c(conj(g,a),conj(g,b),g))%N
    def eta(g,t): return sum(K(g,pw(t,j),t) for j in range(1,q))%N
    arrows=[(g,t) for g in elems for t in elems]
    # sanity: T multiplicative on a sample of composable pairs
    okT=True
    for (g1,t) in arrows:
        for g2 in elems:
            lhs=(omega(g2,g1,t)-eta(mul(g2,g1),t))%N                      # T(e_b e_a)
            rhs=(-eta(g2,conj(g1,t))-eta(g1,t)+omega(g2,g1,pw(t,q)))%N    # T(e_b)T(e_a)
            okT&=(lhs==rhs)
    # ribbon element v = sum_t e_(t,t) is central
    okC=all(omega(g,t,t)==omega(conj(g,t),g,t) for (g,t) in arrows)
    # union-find with phases: e_x = zeta^{ph[x]} e_root
    par={x:x for x in arrows}; ph={x:0 for x in arrows}; dead=set()
    def find(x):
        if par[x]==x: return x,0
        r,p=find(par[x]); par[x]=r; ph[x]=(ph[x]+p)%N; return r,ph[x]
    def kill(x):
        r,_=find(x); dead.add(r)
    def unite(x,px,y,py):     # zeta^px e_x = zeta^py e_y
        rx,ax=find(x); ry,ay=find(y)
        if rx==ry:
            if (px+ax-py-ay)%N: dead.add(rx)
            return
        par[rx]=ry; ph[rx]=(py+ay-px-ax)%N
        if rx in dead: dead.add(ry)
    for (g,t) in arrows:
        tq=pw(t,q)
        for (h,u) in arrows:
            A=None; B=None
            if conj(h,u)==tq: A=((mul(g,h),u),(-eta(g,t)+omega(g,h,u))%N)       # T(e_g) e_m
            if conj(g,t)==u:  B=((mul(h,g),t),omega(h,g,t))                      # e_m e_g
            if A and B: unite(A[0],A[1],B[0],B[1])
            elif A: kill(A[0])
            elif B: kill(B[0])
    roots={}
    for x in arrows:
        r,p=find(x)
        if r not in dead: roots.setdefault(r,[]).append((x,p))
    dim=len(roots)
    # right multiplication by v: e_(g,t) -> zeta^{omega(g,t,t)} e_(gt,t); induced monomial map on HH_0
    img={}; okW=True
    for r,members in roots.items():
        vals=set()
        for (x,p) in members:           # e_x = zeta^p e_r
            g,t=x; y=(mul(g,t),t); ry,py=find(y)
            if ry in dead: vals.add(None)
            else: vals.add((ry,(omega(g,t,t)+py-p)%N))
        okW&=(len(vals)==1); img[r]=vals.pop()
    eig=Counter(); seen=set()
    for r in roots:
        if r in seen: continue
        cyc=[]; x=r; tot=0
        while x not in seen:
            seen.add(x); cyc.append(x); x,p=img[x]; tot=(tot+p)%N
        L=len(cyc)
        for j in range(L): eig[Fraction(tot,N*L)%1 + Fraction(j,L) - ((Fraction(tot,N*L)%1 + Fraction(j,L))//1)]+=1
    return dim, okT, okC, okW, eig
def cyc(n,m,N):
    el=list(range(n)); mul=lambda a,b:(a+b)%n; inv=lambda a:(-a)%n
    c=lambda a,b,d:(m*a*((b+d)//n))%N
    order=lambda t: n//__import__('math').gcd(n,t) if t else 1
    return el,mul,inv,c,order
from math import gcd
print("cyclic groups with Bockstein level m (N = n): dimension, checks, eigenvalues vs twists exp(2 pi i (k x/n + m x^2/n^2))")
for (n,m,q) in [(3,1,7),(3,1,19),(3,2,13),(9,1,19),(9,1,37),(9,3,19),(9,2,73),(5,1,11),(5,2,31)]:
    el,mul,inv,c,order=cyc(n,m,n)
    dim,okT,okC,okW,eig=run('Z/%d'%n,el,mul,inv,c,n,q,order)
    r=(q-1)//n
    pred=Counter()
    for x in range(n):
        if (r*m*x)%n==0:
            for k in range(n): pred[(Fraction(k*x,n)+Fraction(m*x*x,n*n))%1]+=1
    pred_c=Counter({(-f)%1:v for f,v in pred.items()})
    print(' n=%d m=%d q=%d: dim=%d (formula %d) T-mult=%s central=%s well-defined=%s eig==twists:%s eig==conj:%s'%(n,m,q,dim,n*gcd(n,m*r),okT,okC,okW,eig==pred,eig==pred_c))
# S_3 with c = 0 and with the sign level (N = 2)
perms=list(itertools.permutations(range(3)))
mulp=lambda a,b: tuple(a[b[i]] for i in range(3)); invp=lambda a: tuple(sorted(range(3),key=lambda i:a[i]))
sgn=lambda a: sum(1 for i in range(3) for j in range(i) if a[j]>a[i])%2
def ordp(t):
    k=1; x=t
    while x!=(0,1,2): x=mulp(x,t); k+=1
    return k
print("S_3:")
for q in (5,7,11,13):
    for nm,c in (('c=0',lambda a,b,d:0),('sign',lambda a,b,d:(sgn(a)*sgn(b)*sgn(d))%2)):
        dim,okT,okC,okW,eig=run('S3',perms,mulp,invp,c,2,q,ordp)
        print(' q=%d %s: dim=%d T-mult=%s central=%s well-defined=%s eigenvalues(as fractions of a turn)=%s'%(q,nm,dim,okT,okC,okW,sorted((str(k),v) for k,v in eig.items())))
