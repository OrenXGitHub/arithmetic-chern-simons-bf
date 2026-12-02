\\ Exact verification in the tower Q(zeta_37)[a]/(a^37-unit).
default(parisizemax, 8*10^9);
default(parisize, 512*10^6);
read("common.gp");
read("../gp-cft/F_poly.gp"); read("../gp-cft/F_polred.gp");
read("reduced.gp"); read("ycand.gp"); read("field_data.gp");
nu = 18; n = Red[,1];
if (#fu != nu, error("Unexpected unit list"));
{for(j=1,nu,my(cp=charpoly(Mod(fu[j],Q)));
  if(abs(polcoef(cp,0)) != 1 || denominator(cp) != 1,
     error("Not an integral unit ",j));
);}
print("All F-units verified by their integral characteristic polynomials");
clock0 = getwalltime();
v = 'x;
z = Mod('y, polcyclo(37,'y));
cyc(z0,b) = (1-z0^b)/(1-z0);
etaunit = prod(i=1,36,cyc(z,i)^ex[i]);
gamunit(z0) = cyc(z0,2)^(-16)*prod(i=1,36,cyc(z0,i)^nn[i]);
{if (etaunit^e * gamunit(z)^37 != subst(lift(etaunit), 'y,z^2),
 error("Incorrect Kummer action on normalized alpha"));}
\\ One exact finite-field witness verifies that the Kummer constant
\\ is not a 37th power in K.
witness = 0;
{forprime(l=149,20000,if(l % 37 == 1,
  my(zl=Mod(znprimroot(l),l)^((l-1)/37));
  my(el=subst(lift(etaunit),'y,zl), rl=el^((l-1)/37));
  if(rl!=1, if(rl==0,error("Unexpected nonunit reduction"));
    print("Kummer non-power witness: ell=",l," zeta=",lift(zl),
        " eta^(ell-1)/37=",lift(rl)); witness=l;break);
));}
if(witness==0,error("No Kummer witness"));
T = v^37 - etaunit;
a = Mod(v,T);
\\ delta^m(a) stays a Kummer monomial.  On every step apply
\\ delta to its coefficient and replace a by a^e*gamunit.
jexp=1; jc=Mod(1,polcyclo(37,'y)); cc=1; xp=0;
gu=gamunit(z);
{for (step=0,35,
  xp += jc*(1-z^cc)^16*v^jexp;
  jc = subst(lift(jc),'y,z^g) * gu^jexp * etaunit^(e*jexp \ 37);
  jexp = e*jexp % 37; cc = g*cc % 37;
);}
if (jc != 1 || jexp != 1 || cc != 1, error("delta^36 is not identity"));
print("Kummer automorphism and fixed-field trace verified; seconds=", (getwalltime()-clock0)/1000.);
ev(poly0,obj) = {
  my(cv=Vecrev(poly0), answer=0);
  forstep (i=#cv,1,-1, answer = obj*answer+cv[i]);
  answer;
};
{if(subst(xpof, 'Y, Mod(ap,P)) != Mod(variable(P),P) ||
    subst(ap, variable(P), Mod(xpof,Q)) != Mod(variable(Q),Q),
  error("Invalid primitive element isomorphism"));}
if(!polisirreducible(Q),error("Q is reducible"));
th = ev(ap,Mod(xp,T));
print("Reduced primitive element evaluated; seconds=", (getwalltime()-clock0)/1000.);
if (ev(Q,th) != 0,error("Q(theta) != 0"));
if (ev(xpof,th) != Mod(xp,T),error("x(theta) != x"));
print("Q(theta)=0 and x(theta)=x exactly; seconds=", (getwalltime()-clock0)/1000.);
\\ Compute each pair of F unit/inverse evaluations only once.
uv=vector(nu); uvi=vector(nu);
{for (j=1,nu, uv[j]=ev(fu[j],th); uvi[j]=ev(lift(1/Mod(fu[j],Q)),th);
 if(uv[j]*uvi[j]!=1,error("Bad F unit / inverse ",j));
 print("Computed F unit ",j,"; seconds=", (getwalltime()-clock0)/1000.);
);}
\\ Sigma fixes K and sends a -> z*a.
sg(a0,k)=Mod(subst(lift(a0), 'x, z^k*'x),T);
wv=Mod(z^n[nu*37+1]*prod(b=2,18,cyc(z,b)^n[nu*37+b]),T);
{for (j=1,nu,
  for(k=0,36,my(power=n[(j-1)*37+k+1]);
    if(power>0,wv*=sg(uv[j],k)^power,
      if(power<0,wv*=sg(uvi[j],k)^(-power)));
  );
  print("Accumulated w through F unit ",j,"; seconds=", (getwalltime()-clock0)/1000.);
);}
\\ Horner evaluation of y with coefficients in the cyclotomic field.
ys=vector(37,i,sum(j=1,36,polcoef(Fy[j],i-1)*z^(j-1)));
yv = 0;
{forstep (i=37,1,-1, yv=th*yv+ys[i]);}
print("Candidate y evaluated; seconds=", (getwalltime()-clock0)/1000.);
if(yv^37 != wv, error("Identity y^37 = w failed exact arithmetic"));
print("EXACT y^37=w in Kummer field");
Yn = polresultant(T,lift(yv),'x);
if(Yn != cyc(z,9), error("Norm differs from marked representative",Yn));
print("EXACT N(y) = (1-zeta^9)/(1-zeta)");
quit;
