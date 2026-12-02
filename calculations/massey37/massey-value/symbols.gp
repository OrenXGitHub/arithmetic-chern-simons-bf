\\ Hilbert-symbol functionals at pr = (1-zeta) via tame reciprocity (15 Nov 2026).
\\ For a global c in H^1(G_{K,S}, mu_37) and a unit t of K_pr, (t, c)_pr depends only on lambda(t) mod pr^38.
\\ Coordinates of lambda in pr^2/pr^38 (36-dim over F_37): (a_0/37, a_1/37, a_2, ..., a_35) mod 37, a_k the Y-coordinates.
\\ For global g (a unit at pr): (g, c)_pr = prod_{v | g} (c mod v)^{v(g)(Nv-1)/37}, read as zeta^k mod v.  [convention (a,b)_v tame; sign uniform]
lcoord(t) = my(a = ycoords(t)); if (vpi(t) < 2, error("lcoord: not in pr^2")); vector(36, k, if (k <= 2, lift(Mod(a[k] / 37, 37)), lift(Mod(a[k], 37))));
nfK = nfinit(polcyclo(37, 'y));
\\ c given by a function evaluating it in a residue field: cfun(z) with z the image of zeta
tame(gpol, cfun) = { my(F = idealfactor(nfK, gpol), s = 0);
  for (i = 1, #F~, my(pr = F[i,1], v = F[i,2]); if (pr.p == 37, error("g not prime to 37"));
    my(mp = nfmodprinit(nfK, pr), q = pr.p^pr.f, zb = nfmodpr(nfK, Mod('y, nfK.pol), mp), cb = cfun(zb), val = cb^((q-1)/37), k = -1);
    for (j = 0, 36, if (zb^j == val, k = j; break)); if (k < 0, error("dlog"));
    s += v * k);
  s % 37 };
etam(m) = (z -> prod(a = 1, 36, (1 - z^a)^lift(Mod(a, 37)^(m-1))));
read("beta.gp"); PAK = select(pr -> nfeltval(nfK, 'y - ZA, pr) > 0, idealprimedec(nfK, LA))[1];
\\ beta5 = prod_a sigma_a(beta)^{a^{-5} mod 37}: the omega^5 (b_32) eigencomponent of the class of beta
beta5f(z) = prod(a = 1, 36, subst(beta, 'y, z^a)^lift(Mod(a, 37)^-5));
cyc_c = [["beta5(b32)", beta5f], ["zeta", z -> z], ["1-zeta", z -> 1 - z], ["eta27", etam(27)], ["eta5", etam(5)]];
for (m = 3, 35, if (m % 2 && m != 27 && m != 5, cyc_c = concat(cyc_c, [[Str("eta", m), etam(m)]])));
\\ test elements
G = List();
{ for (a = -9, 9, for (b = 1, 9, if (gcd(a,b) == 1 && (a+b) % 37 && abs(a) != b,
    my(gp = a + b*'y, nm = abs(norm(Mod(gp, polcyclo(37,'y))))); if (nm > 1 && nm % LA, listput(G, gp))))); }
print("#test elements g = a + b zeta: ", #G);
