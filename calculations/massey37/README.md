# Exact certificate for the Massey product at 37 (Proposition 3.3.4)

Run both verifiers from the `massey-value` subdirectory with PARI/GP installed. Both commands use the fixed polynomial data in this directory and `../gp-cft` within this bundle.

```sh
cd massey-value
gp -q -f exact_massey37.gp
gp -q -f exact_local_symbols.gp
```

The global verifier ends with `EXACT y^37=w in Kummer field` and `EXACT N(y) = (1-zeta^9)/(1-zeta)`. The local verifier checks 108 tame reciprocity equations for each of two symbols. It reports rank 36 for the logarithm coordinates and prints `C=36 Q=23 Q/C modulo 37=14` and `First-E binomial symbol against eta27=0`.

## Global computation

Put $\pi=1-\zeta$ and $u_j=(1-\zeta^j)/\pi$. For the exponents $e_j=j^4\bmod37$ in $\{0,\ldots,36\}$, the original Kummer element has valuation $\sum_j e_j=592=16\cdot37$. Write $a=\alpha/\pi^{16}$ so that $a^{37}=\prod_j u_j^{e_j}$. The right hand side has fourth power $5$ at $\zeta=16\bmod149$, proving it is no 37th power in $K=\mathbf Q(\zeta)$. The verifier checks the automorphism $\delta$, its order 36, and the change of primitive element from $x=\sum_i\delta^i(\alpha)$ to the reduced generator $\theta$. It checks the 18 unit polynomials by their integral characteristic polynomials with constant term $\pm1$. The first column of `reduced.gp` gives the exponents of $w$, originally numbered 348. The 36 rational polynomials in `ycand.gp` give the coefficients of $y$ in the cyclotomic basis. Exact polynomial arithmetic checks $y^{37}=w$, which also implies that $y$ is a unit. The resultant in the degree-37 variable gives the relative norm and determines its root-of-unity factor.

## Local precision and reciprocity

The unit Kummer constant divided by its Teichmüller representative belongs to $1+\pi^{38}$. The verifier checks this in coefficient precision $37^{40}$. The exact logarithm divided by 37 then lies in $\pi^2$. Its exponential gives the local root, and multiplication by powers of $\zeta$ gives the 37 labelled embeddings. For the logarithm of this Kummer input, the terms of degree $n>300$ have valuation at least $38n-36v_{37}(n)$. Their valuations after division by 37 exceed 302. For the exponential on $\pi^2$, the degree-$n$ term has valuation at least $n+s_{37}(n)$ with $s_{37}(n)$ the digit sum. The resulting unit root is determined modulo $\pi^{302}$. Taking the cyclotomic trace gains 16 in valuation. The change of primitive element loses at most 160 and the polynomials defining $y$ lose at most 36. Each local value of $y$ is therefore determined modulo $\pi^{122}$.

The verifier computes $\lambda(t)=\log(t^{36})$ for units modulo $\pi^{38}$. The first 37 terms suffice since $n-36v_{37}(n)\ge38$ for $n>37$. The quotient $\pi^2/\pi^{38}$ is 36-dimensional over $\mathbf F_{37}$ and the 108 explicit logarithm vectors span it. For the two second arguments, roots of unity pair trivially by global reciprocity and both second arguments have divisor valuations divisible by 37 away from $\pi$. Exact prime ideal factorizations and residue field exponents therefore give the right hand sides of the reciprocity equations. The verifier also checks $(\beta)=(20129,\zeta-9838)^{37}$ and the nonsplitting witness $\eta_5^{544}=\zeta^6$ at the marked ideal.

The paper (Proposition 3.3.4) uses three outputs: `EXACT N(y) = (1-zeta^9)/(1-zeta)`, `First-E binomial symbol against eta27=0`, and `Q=23`, the symbol of the second binomial product against eta_27. With Morishita's triple Massey convention the Poitou–Tate pairing of the Massey product with the class of eta_5 is −23, which is 14 modulo 37. The verifier also evaluates the first binomial symbol against the class-group generator `beta5`, with value `C=36` for the unnormalized sum of Galois translates; the paper does not use it.

For the class number, the maximal real subfield has class number one (Washington, *Introduction to Cyclotomic Fields*, Tables, §3), and the relative class number is given by Theorem 4.17 there. At conductor 37 it is the following exact resultant, which equals 37.

```gp
polresultant(x^18+1,sum(j=0,35,lift(Mod(2,37)^j)*x^j))/74^17
```
