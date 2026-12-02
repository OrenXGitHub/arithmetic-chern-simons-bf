\\ Common data for the Massey computation at (37,32) (15 Nov 2026).
\\ L = K(alpha), alpha^37 = et := prod_a (1-zeta^a)^{a^4 mod 37} (Kummer-equivalent to eta_5), K = Q(zeta_37).
\\ delta = lift of sigma_2 with delta(alpha) = zeta^T alpha^e gamma0, e = 2^{-4} mod 37, gamma0 = prod_c (1-zeta^c)^{n_c}.
\\ x = sum_{m=0}^{35} delta^m(alpha) generates F = L^{<delta>}, min poly P (F_poly.gp); theta = a(x) is a root of Q (polredbest).
\\ sigma in Gal(L/K): sigma(alpha) = zeta*alpha.
p = 37; g = 2;
ex = vector(36, a, lift(Mod(a,p)^4));
e = lift(Mod(g,p)^-4);
ginv = lift(Mod(g,p)^-1);
nn = vector(36, c, (lift(Mod(c*ginv,p)^4) - e*ex[c]));
if (#select(v -> v % p, nn), error("n_c"));
nn = nn / p;
\\ A "point" of L: [c, A] = the embedding zeta -> z^c, alpha -> A (z a fixed primitive 37th root in the target ring),
\\ with A^37 = et(z^c).  Evaluation of a K-element given by a polynomial kpol(y) at the point: subst y -> z^c.
\\ x at a point: iterate P_{k+1} = P_k o delta:  c_{k+1} = 2 c_k, A_{k+1} = z^{c_k T} A_k^e gamma0(z^{c_k}).
etv(z) = prod(a = 1, 36, (1 - z^a)^ex[a]);          \\ et evaluated at z (any ring)
gamv(z) = prod(c = 1, 36, (1 - z^c)^nn[c]);       \\ gamma0 at z (n_c may be negative)
xval(z, c, A, T, gam) = { \\ gam(c) = gamma0 evaluated at z^c
  my(s = 0, cc = c, AA = A);
  for (k = 0, 35, s += AA; AA = z^(cc*T) * AA^e * gam(cc); cc = (2*cc) % p);
  [s, cc, AA]   \\ after 36 steps should return to [c, A]
};
