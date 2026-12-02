\\ Irregular pairs (p,k) with p < 300: first p-adic digit of the zero s0 of
\\ L_p(s, omega^k), the simplicity test, and the coefficient 1 - 2*s0 mod p.
\\ Uses L_p(1-n, omega^k) = -(1 - p^(n-1)) B_n/n for n = k mod (p-1) and the
\\ linear approximation of the Iwasawa series f on p*Z_p modulo p^2.
modp2(x, p) = Mod(numerator(x), p^2) / Mod(denominator(x), p^2);
{
  rows = List();
  forprime(p = 3, 300,
    ks = [k | k <- [2 .. p - 3], k % 2 == 0 && numerator(bernfrac(k) / k) % p == 0];
    for (j = 1, #ks,
      k = ks[j];
      A = lift(modp2(bernfrac(k) / k, p));
      B = lift(modp2(bernfrac(k + p - 1) / (k + p - 1), p));
      fp = ((A - B) / p) % p;                    \\ f'(0) mod p
      f0 = (-(A / p) - fp * (1 - k)) % p;          \\ f(0)/p mod p
      if (fp == 0, print("(", p, ",", k, ") not simple"); next);
      s0 = lift(Mod(-f0, p) / Mod(fp, p));
      listput(rows, [p, k, #ks, f0, fp, s0, lift(Mod(1 - 2 * s0, p)), (2 * s0 - 1) % p == 0])));
  print("p, k, index, f(0)/p, f'(0), s0, 1-2*s0 (mod p), 2*s0=1?");
  for (i = 1, #rows, print(rows[i]));
}
