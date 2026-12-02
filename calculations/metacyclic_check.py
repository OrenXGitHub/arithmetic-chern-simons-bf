"""Brute-force count of homomorphisms from Z_p^2 x| Z_p to Z/p^2 x| Z/p (Chapter 5)."""
import itertools, sys
def run(p, al, be):
    P2=p*p
    els=[(i,j) for i in range(P2) for j in range(p)]
    def mul(a,b):
        i,j=a;k,l=b
        return ((i+k*pow(1+p,j,P2))%P2,(j+l)%p)
    def inv(a):
        i,j=a
        # (i,j)^{-1} = (-i*(1+p)^{-j}, -j)
        return ((-i*pow(pow(1+p,j,P2),-1,P2))%P2,(-j)%p)
    def pw(a,n):
        r=(0,0)
        for _ in range(n%(P2)): r=mul(r,a)
        return r
    a1=(1+p*al)%P2; a2=(1+p*be)%P2
    pow1={x:pw(x,a1) for x in els}; pow2={x:pw(x,a2) for x in els}
    tot=0
    for W in els:
        Wi=inv(W)
        L1=[x for x in els if mul(mul(W,x),Wi)==pow1[x]]
        L2=[x for x in els if mul(mul(W,x),Wi)==pow2[x]]
        S2=set(L2)
        for x in L1:
            for y in L2:
                if mul(x,y)==mul(y,x): tot+=1
    return tot//(p**3)
for p in (3,5,7):
    for (al,be) in ((1,1),(1,2),(2,3),(0,1)):
        z=run(p,al,be)
        exp = p**4+p**3-p if al%p==be%p else 3*p**3-p**2-p
        print(p,al,be,z,exp,z==exp)
