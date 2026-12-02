# Tame fields (t, s) of GL_2(Z/p^n) at a prime l != p with unipotent inertia t = 1 + N, N^2 = 0:
#   s t s^{-1} = t^l   <=>   s N s^{-1} = l N.
# Claim (l^2 != 1 mod p): for every s the number of such N is p^min(n, v_p(D(s))),
#   D(s) = (1+l)^2 - l tr(s)^2/det(s)   (the level-raising number of s),
# and for s diagonal regular mod p the torus has min(n, v_p(D(s))) + 1 orbits on them.
import itertools, random
def mm(A,B,M): return ((A[0]*B[0]+A[1]*B[2])%M,(A[0]*B[1]+A[1]*B[3])%M,(A[2]*B[0]+A[3]*B[2])%M,(A[2]*B[1]+A[3]*B[3])%M)
def vp(x,p,n):
    x%=p**n
    if x==0: return n
    v=0
    while x%p==0: x//=p; v+=1
    return v
def mpow(A,k,M):
    R=(1,0,0,1)
    for _ in range(k): R=mm(R,A,M)
    return R
def count(s,p,n,l,full=False):
    M=p**n; res=[]
    rng=range(M)
    for a,b,c in itertools.product(rng,repeat=3):
        ds=[(-a)%M] if not full else rng
        for d in ds:
            N=(a,b,c,d)
            if mm(N,N,M)!=(0,0,0,0): continue
            if mm(s,N,M)!=tuple(l*x%M for x in mm(N,s,M)): continue
            res.append(N)
    return res
def D(s,p,n,l):
    M=p**n; tr=(s[0]+s[3])%M; det=(s[0]*s[3]-s[1]*s[2])%M
    return ((1+l)**2 - l*tr*tr*pow(det,-1,M))%M
random.seed(7); bad=0; tot=0
for (p,n,l,trials) in [(5,1,2,60),(5,1,3,60),(7,1,2,60),(7,1,3,40),(5,2,2,24),(5,2,3,24),(7,2,3,6)]:
    M=p**n; assert (l*l-1)%p!=0
    S=[]
    for _ in range(trials):
        while True:
            s=tuple(random.randrange(M) for _ in range(4))
            if (s[0]*s[3]-s[1]*s[2])%p: break
        S.append(s)
    # special Frobenius classes with eigenvalue ratio l + p^j * unit
    for j in range(1,n+1):
        for u in (1,2,3):
            S.append(((l+ (p**j)*u)*u % M,0,0,u)); S.append((u,1,0,(l+(p**j)*u)*u%M) if True else None)
    hist={}
    for s in S:
        if (s[0]*s[3]-s[1]*s[2])%p==0: continue
        Ns=count(s,p,n,l,full=(n==1))
        d=min(n,vp(D(s,p,n,l),p,n)); tot+=1
        ok=(len(Ns)==p**d)
        # each N gives a tame field: s (1+N) s^-1 = (1+N)^l
        for N in Ns[:5]:
            t=((1+N[0])%M,N[1],N[2],(1+N[3])%M); si=None
            det=(s[0]*s[3]-s[1]*s[2])%M; di=pow(det,-1,M); si=(s[3]*di%M,(-s[1])*di%M,(-s[2])*di%M,s[0]*di%M)
            ok&=(mm(mm(s,t,M),si,M)==mpow(t,l,M))
        if not ok: bad+=1
        hist[d]=hist.get(d,0)+1
        # torus orbits for diagonal s, regular mod p
        if s[1]==0 and s[2]==0 and (s[0]-s[3])%p:
            orb=set()
            for N in Ns:
                orb.add(min(((N[0],N[1]*x%M*pow(y,-1,M)%M,N[2]*y%M*pow(x,-1,M)%M,N[3]) for x in range(1,M) if x%p for y in range(1,M) if y%p)))
            if len(orb)!=d+1: bad+=1
    print('p=%d n=%d l=%d: classes tested %d, depth histogram %s'%(p,n,l,len(S),sorted(hist.items())))
print('total',tot,'failures',bad)
