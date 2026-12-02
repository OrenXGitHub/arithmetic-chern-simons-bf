\\ Local step at the prime pr = (1-zeta) of K (15 Nov 2026).  K_pr = Q_37(zeta), elements = Mod(pol in y with 37-adic coefficients, Phi).
\\ The 37 primes of L above pr <-> embeddings iota_r: alpha -> alpha0*zeta^r (r = 0..36), iota_r = iota_0 o sigma^r.
\\ lambda(t) := log(t^36) (kills the Teichmueller part; lambda(zeta) = 0); for units, t is a 37th power mod mu_37 iff lambda(t) in 37 pr^2 = pr^38.
default(parisizemax, 8*10^9); alarm(3000);
read("common.gp"); read("../gp-cft/F_poly.gp"); read("../gp-cft/F_polred.gp");
RP = 40;                                        \\ 37-adic precision 37^RP = pr^(36 RP)
Phi = polcyclo(p, 'y);
O37 = O(37^RP);
toK(f) = Mod(Pol(apply(c -> c + O37, Vec(lift(f))), 'y), Phi);
zet = toK('y);
\\ pi-adic valuation: write t in the basis Y^k, Y = 1 - y (Phi(1-Y) Eisenstein); v = min(36 v37(a_k) + k)
PhiY = substpol(Phi, 'y, 1 - 'Y);
ycoords(t) = my(f = lift(t)); if (f == 0, return(vector(36, k, O37))); my(h = subst(f, 'y, 1 - 'Y) % PhiY); vector(36, k, polcoef(h, k-1, 'Y));
vpi(t) = my(c = ycoords(t), v = 10^9); for (k = 1, 36, my(a = c[k]); if (a != 0, v = min(v, 36*valuation(a, 37) + k - 1))); v;
\\ log on U^1 and exp on pr^2, by truncated series.
\\ Terms after 300 in log have pi-valuation at least 265, since
\\ k-36*v_37(k) >= 265 for k>300. For exp and v_pi(z)>=2,
\\ v_pi(z^k/k!) >= k+1, so the omitted terms have valuation >=302.
klog(u) = { my(t = u-1, s=0, tn=1); if(vpi(t)<1,error("Log requires U^1"));
 for(n=1,300,tn*=t; s+=(-1)^(n+1)*tn/n); s; };
kexp(z) = { my(s=1,tn=1); if(vpi(z)<2,error("Exp requires pi^2"));
 for(n=1,300,tn=tn*z/n;s+=tn);s; };
\\ For the symbol quotient only, 37 terms suffice. Every k > 37 has
\\ k-36*v_37(k) >= 38.
lam(t) = { my(u=t^36-1,s=0,tn=1);
 if(vpi(u)<1,error("Lambda requires a unit"));
 for(n=1,37,tn*=u; s+=(-1)^(n+1)*tn/n); s; };
\\ --- a 37th root alpha0 of et in K_pr
et = etv(zet); vet = vpi(et); print("v_pr(et) = ", vet, "  (divisible by 37: ", vet % 37 == 0, ")");
piK = 1 - zet;
epsK0(j) = sum(i = 0, (j % p) - 1, zet^i);
ups = prod(a = 1, 36, (epsK0(a))^ex[a]);
c0 = lift(Mod(subst(lift(lift(ups)), 'y, 1), 37));     \\ residue of ups (zeta = 1 mod pr) -- uses integrality
tau = teichmuller(c0 + O(37^RP));
u1 = ups / tau; vr = vpi(u1 - 1);
if(vr!=38,error("Incorrect Kummer logarithm precision",vr));
print("v(u1 - 1) = ", vr, "  (a 37th power of a unit is = Teichmueller mod pr^38)");
alpha0 = piK^(vet / 37) * tau * kexp(klog(u1) / 37);
print("check alpha0^37 = et: v(diff) = ", vpi(alpha0^37 - et));
\\ --- points and theta_r
read("field_data.gp"); apol = ap;
print("apol minimum p-valuation = ",valuation(apol,37));
apK = Pol(apply(c -> c + O37, Vec(apol)), 'Y);
apLoss = min(0,vecmin(vector(poldegree(apol),j,36*valuation(polcoef(apol,j),37)+16*(j-1))));
print("apol valuation correction for arguments in pi^16: ",apLoss);
\\ eps(j) = (1-zeta^j)/(1-zeta), exact polynomial; for negative powers use (1-zeta)/(1-zeta^j) = sum_{i<j'} zeta^{j i}, j j' = 1 mod 37
epsK(j) = my(jj = j % p); sum(i = 0, jj - 1, zet^i);
epsinvK(j) = my(jj = j % p, ji = lift(Mod(jj, p)^-1)); sum(i = 0, ji - 1, zet^(jj*i));
EP = vector(36, j, epsK(j)); EPI = vector(36, j, epsinvK(j));
epspow(j, n) = if (n >= 0, EP[j]^n, EPI[j]^(-n));
\\ sigma_c(gamma0) = pi^{-96} prod_{c'} eps(c c')^{n_c'};  delta^k(alpha) at the orbit point has valuation 16 = vet/37
gamu = vector(36, c, prod(cp = 1, 36, epspow((c*cp) % p, nn[cp])));
mv = vet / 37; if (e*mv + vecsum(nn) != mv, error("valuation bookkeeping"));
xloc(u0) = { my(s = 0, cc = 1, uu = u0);
  for (k = 0, 35, s += uu; uu = uu^e * gamu[cc]; cc = (2*cc) % p);
  [piK^mv * s, cc, uu] };
\\ et = pi^vet * prod eps(a)^ex[a]; so alpha0 = pi^mv * (prod eps(a)^ex[a])^{1/37}; ups above is exactly that unit product
alpha0u = tau * kexp(klog(u1) / 37);
print("unit root check: v(alpha0u^37 - ups) = ", vpi(alpha0u^37 - ups));
thetas = vector(37); xs = vector(37);
Ploc = Pol(apply(c->c+O37,Vec(P)),'Y); Qloc = Pol(apply(c->c+O37,Vec(Q)),'Y);
{ for (r = 0, 36,
    my(res = xloc(alpha0u * zet^r));
    if (res[2] != 1 || vpi(res[3] - alpha0u*zet^r) < 150, error("orbit does not close"));
    xs[r+1] = res[1];
    thetas[r+1] = subst(apK, 'Y, res[1]);
    if (r < 2, print("r = ", r, ": v(P(x)) = ", vpi(subst(Ploc, 'Y, res[1])), ", v(Q(theta)) = ", vpi(subst(Qloc, 'Y, thetas[r+1])), ", v(theta) = ", vpi(thetas[r+1])))); }
print("Q(theta_r) valuations min over r: ", vecmin(vector(37, r, vpi(subst(Qloc, 'Y, thetas[r])))));

read("ycand.gp");
fyLoss = min(0,36*vecmin(vector(36,j,valuation(Fy[j],37))));
ypBound= min(265,302+16+apLoss+fyLoss);
print("y_i precision proven at least pi^",ypBound,"; symbol logarithms are computed modulo pi^38");
if(ypBound<38,error("Insufficient certified precision"));
\\ Each y_r is evaluated from the exact recognized algebraic formula.
yvals=vector(37,r,sum(i=1,36,subst(Fy[i],'Y,thetas[r])*zet^(i-1)));
if(vecmax(vector(37,r,vpi(yvals[r]))) != 0 || vecmin(vector(37,r,vpi(yvals[r]))) != 0,error("Nonunit y"));
Nres = prod(r=1,37,yvals[r]);
print("Local v_pi(Ny−u9) = ",vpi(Nres-epsK(9)));
logs=apply(lam,yvals);
l1=sum(i=0,36,i*logs[i+1]);
l2=sum(i=0,36,binomial(i,2)*logs[i+1]);
read("symbols.gp");
\\ Certify generator of the exact ideal-power line used in the second symbol.
bf = idealfactor(nfK,beta);
if (matsize(bf) != [1,2] || idealhnf(nfK,bf[1,1]) != idealhnf(nfK,PAK) || bf[1,2] != 37, error("beta does not generate specified a^37"));
print("Exact check: (beta)=(20129,zeta-9838)^37");
zla=Mod(ZA,LA);
if(!isprime(LA) || zla==1 || zla^37!=1 || etv(zla)^((LA-1)/37)!=zla^6,error("Invalid nonsplitting witness at the marked ideal"));
print("Marked ideal nonsplitting witness: eta_5^544=zeta^6 mod a");

Gl=vector(#G,i,lcoord(lam(Mod(G[i]+O37,Phi))));
Gm=matrix(#G,36,i,j,Gl[i][j]);
rank=matrank(Mod(Gm,37)); print("rank of exact local quotient coordinates = ",rank);
if(rank!=36,error("The symbol tests do not span the needed quotient"));
sel=matindexrank(Mod(Gm,37))[1]; Gs=matrix(#sel,36,i,k,Gm[sel[i],k]);
forms=vector(2); idxsym=[1,4];
{for(j=1,2,
 my(c=cyc_c[idxsym[j]], sv=vector(#G,i,tame(G[i],c[2])));
 my(ph=lift(matsolve(Mod(Gs,37),Mod(vector(#sel,i,sv[sel[i]])~,37))));
 if(Mod(Gm*ph-sv~,37)!=0,error("Inconsistent tame-symbol equations",c[1]));
 forms[j]=ph;print("All ",#G," exact symbol checks agree for ",c[1]);
);}
cl1=lcoord(l1); cl2=lcoord(l2);
print("E1 log coordinates: ",cl1);
print("E2 log coordinates: ",cl2);
print("beta5 local symbol functional: ",forms[1]~);
print("eta27 local symbol functional: ",forms[2]~);
C=lift(Mod(cl1*forms[1],37)); Qsym=lift(Mod(cl2*forms[2],37));
print("C=",C," Q=",Qsym," Q/C modulo 37=",lift(Mod(Qsym,37)/Mod(C,37)));
if(C!=36||Qsym!=23,error("Wrong marked local values"));
C27=lift(Mod(lcoord(l1)*forms[2],37));
print("First-E binomial symbol against eta27=",C27);
if(C27!=0,error("u9 cup eta27 is not certified to vanish"));
quit;
