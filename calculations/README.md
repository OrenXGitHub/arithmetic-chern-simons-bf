# Reproducing the computations

These scripts accompany [Arithmetic Chern–Simons Theory with Boundary](../companion-core.pdf). Run the commands from this directory. The Python scripts use only the standard library (Python 3.8 or later), except [`dilog_lie.py`](dilog_lie.py), which needs sympy and mpmath. The PARI/GP scripts were checked with GP 2.19.0. The finite-field ranks are exact. The tame comparison also reports a complex character sum, and the Lie dilogarithm check uses high-precision arithmetic.

## Finite phases (Chapter 3)

Scripts: [finite_phases.py](finite_phases.py).

```sh
python3 -B finite_phases.py
```

Remark 3.2.4 and Theorem 3.1.1. The script evaluates the elimination of a pair of variables for a unit and a nonunit matrix, the change of the average under the acyclic extension of Remark 3.2.4, and, for the exterior algebra on three generators with `d e_1 = D e_2 e_3` and trace `e_1 e_2 e_3 -> 1`, compares the full phase sum with the localized expression of Theorem 3.1.1 at even and odd precision.

```text
D=1, alpha=0, beta=0: 1
D=5, alpha=0, beta=0: 5
D=5, alpha=1, beta=0: 0
D=5, alpha=5, beta=1: 0
D=5, alpha=5, beta=5: 5 * zeta_25^20
Acyclic example at modulus 5: h0 = 1, h1 = 1/5
Acyclic example at modulus 25: h0 = 1, h1 = 1/25
Acyclic example at modulus 125: h0 = 1, h1 = 1/125
Closed model D=1, n=2: 3125
Closed model D=5, n=2: -3125 * sqrt(5)
Closed model D=1, n=3: -78125 * sqrt(5)
Closed model D=5, n=3: 390625
```

## The Massey Fourier state (Section 3.3)

Scripts: [massey_fourier.py](massey_fourier.py).

```sh
python3 -B massey_fourier.py
```

The script checks the square of the rank-\(37\) Fourier kernel and
compares the exact exponent counts of the four-source sum with the
Kloosterman sum. It also checks the charge conversion for the
decorated arithmetic cap and a Cartan pairing; these two checks are not used in the paper.

```text
Fourier square: reflection on 37 root coordinates
Kl_3(8) first exponent counts: 24, 33, 42
Decorated cap: arithmetic compact charge 9 gives Kl_3(8)/37
Cartan cap with two unit charges: -36/37
```

Proposition 3.3.4 (the triple Massey product over Q(mu_37)) rests on the exact certificate in [massey37](massey37/README.md): two PARI/GP verifiers with their fixed polynomial data and saved outputs.

```sh
cd massey37/massey-value
gp -q -f -s 4G exact_massey37.gp < /dev/null      # about 2 minutes
gp -q -f -s 4G exact_local_symbols.gp < /dev/null
```

The first ends with `EXACT y^37=w in Kummer field` and `EXACT N(y) = (1-zeta^9)/(1-zeta)`. The second ends with `C=36 Q=23 Q/C modulo 37=14` and `First-E binomial symbol against eta27=0`.

## Tame primes (Section 4.2)

Scripts: [tame_states.py](tame_states.py), [tame_trace_check.py](tame_trace_check.py).

```sh
python3 -B tame_states.py
python3 -B tame_trace_check.py
```

[`tame_states.py`](tame_states.py) checks the cyclic level and its stabilizer characters (Proposition 4.2.1(3)) at residue sizes 7 and 19:

```text
C3, q=7: surviving fluxes [0], dimension 3
C3, q=19: surviving fluxes [0, 1, 2], dimension 9
```

[`tame_trace_check.py`](tame_trace_check.py) tests Theorem 4.2.3 against Proposition 4.2.1 and Theorem 4.2.2. It builds the twisted groupoid algebra of the conjugation groupoid from shuffle products, checks that the 2-cochain is a cocycle and that the Frobenius lift is multiplicative, and computes the twisted coinvariants by exact linear algebra modulo the prime 1000000009, which contains the N-th roots of unity. The final two numbers give the real and imaginary parts of the stabilizer-character sum.

```text
Z/3 N= 3 q= 4 dim HH0 = 3 Verlinde = 3.0 0.0
Z/3 N= 3 q= 7 dim HH0 = 3 Verlinde = 3.0 0.0
Z/3 N= 3 q= 10 dim HH0 = 9 Verlinde = 9.0 0.0
Z/3 N= 3 q= 13 dim HH0 = 3 Verlinde = 3.0 0.0
Z/3 N= 3 q= 19 dim HH0 = 9 Verlinde = 9.0 0.0
Z/9 pull N= 3 q= 4 dim HH0 = 27 Verlinde = 27.0 0.0
Z/9 pull N= 3 q= 7 dim HH0 = 27 Verlinde = 27.0 0.0
Z/9 pull N= 3 q= 10 dim HH0 = 81 Verlinde = 81.0 0.0
Z/9 pull N= 3 q= 13 dim HH0 = 27 Verlinde = 27.0 0.0
Z/9 pull N= 3 q= 19 dim HH0 = 81 Verlinde = 81.0 0.0
Z/9 pull N= 3 q= 28 dim HH0 = 81 Verlinde = 81.0 0.0
Z/9 N= 9 q= 10 dim HH0 = 9 Verlinde = 9.0 0.0
Z/9 N= 9 q= 19 dim HH0 = 9 Verlinde = 9.0 0.0
Z/9 N= 9 q= 28 dim HH0 = 27 Verlinde = 27.0 0.0
Z/9 N= 9 q= 37 dim HH0 = 9 Verlinde = 9.0 0.0
S3 sign N= 2 q= 5 dim HH0 = 6 Verlinde = 6.0 0.0
S3 sign N= 2 q= 7 dim HH0 = 6 Verlinde = 6.0 0.0
S3 sign N= 2 q= 11 dim HH0 = 4 Verlinde = 4.0 0.0
S3 sign N= 2 q= 13 dim HH0 = 8 Verlinde = 8.0 0.0
S3 sign N= 2 q= 25 dim HH0 = 8 Verlinde = 8.0 0.0
```

## Oriented circles and the Verlinde formula at a wild prime (Sections 4.1 and 4.3)

[`wild_verlinde_check.py`](wild_verlinde_check.py) (needs `mpmath`; about two minutes; saved output in `wild_verlinde_check.out`) tests Proposition 4.1.5 and Theorem 4.3.3 on the Demushkin relation `x_1^w (x_1,x_2) ... (x_{2g-1},x_{2g})`, with `(x,y) = x^-1 y^-1 x y`.

- Test A (Theorem 4.3.3(1)): for a finite `p`-group `H` and a 2-cocycle `theta` with values in `Z/N`, `N | w`, it enumerates all tuples in `H^{2g}`, evaluates the relation on lifts in the central extension, and compares `(1/|H|) sum zeta^{ev}` with the sum of `(|H|/chi(1))^{2g-2}` over the projective characters fixed by `zeta -> zeta^{1+w}`. The characters are computed independently, from the class algebra of the central extension, and the Galois condition is tested as `chi(y^{1+w}) = chi(y)`. Groups: `Z/3`, `Z/5`, `Z/7`, `Z/9`, `Z/3 x Z/3`, `Z/5 x Z/5`, `Z/9 x Z/3`, the Heisenberg group of order 27 and `Z/9 : Z/3`, with `w = p, p^2, p^3` and `g = 1, 2`. Most runs are at `g = 1`, which is not the genus of a local field; the nonabelian groups are run only at `p = 3`, and their nonzero levels are pulled back from `Z/3`. The test uses evaluation on the relation in place of `inv`, which differ by a unit (Lemma 4.3.2).
- Test B (Theorem 4.3.3(2) and Proposition 4.1.5(2)): for a group `G` with a 3-cocycle `c` it counts the orbits of fields whose stabilizer character is trivial, with the cocycles `theta_x` obtained as slant products with the cycle `[1]`, and compares with the sum over the simple modules. For cyclic groups the result is also compared with `N^{2g-1} gcd(N, m w/N)` (Proposition 4.3.1).
- Test C (Proposition 4.1.5(3)): `theta_{x^a} - a theta_x = d psi_a` with the stated `psi_a`, so the transgressed class is multiplied by `a` when the generator of the circle is.

All 95 cases agree. The last lines evaluate the formula at the invariants `(w, g)` of `Q_3(mu_3)`, `Q_3(mu_9)` and `Q_5(mu_5)`; these are the values quoted after Theorem 4.3.3.

## Framing change at a tame prime (Section 4.6)

[`framing_check.py`](framing_check.py) builds the twisted groupoid algebra `A_c` and the automorphism `T_{q,c}` with the formulas of Section 4.2 and tests the algebra side of Proposition 4.6.1: the sum `v` of the arrows `t: t -> t` is central, right multiplication by `v` descends to the twisted quotient, and its eigenvalues there are the twists. For the cyclic groups `Z/3`, `Z/5`, `Z/9` with Bockstein levels (nine cases of `m` and `q`) the eigenvalues equal `exp(2 pi i (k x/N + m x^2/N^2))`; for `S_3` with the zero level and with the sign level at `q = 5, 7, 11, 13` it prints the dimensions (`6, 6, 4, 8` for the sign level) and the eigenvalues.

## Unipotent inertia in GL_2 (Section 4.7)

[`tame_fibre_count.py`](tame_fibre_count.py) tests Proposition 4.7.1 by brute force over `Z/5`, `Z/7`, `Z/25`, `Z/49` with `l = 2, 3`: for 334 images `s` of Frobenius, including classes built to have `v(D(s)) = 1, 2`, it counts the `N` with `N^2 = 0` and `s N s^{-1} = l N`, checks the relation `s t s^{-1} = t^l` for `t = 1 + N`, and counts the orbits of the diagonal torus.

## The first congruence level of GL_2 (Sections 4.5 and 7.4)

Scripts: [wild_cs_gl2.py](wild_cs_gl2.py).

```sh
python3 -B wild_cs_gl2.py
```

The script enumerates matrix pairs over the field of five elements and convolves the distributions of the commutator and of the commutator plus the first matrix across the generator pairs. This counts the liftable fields for `Q_5(mu_5)` independently of the centralizer argument in Theorem 4.5.1. It then checks the BF dimension of Theorem 7.4.1 for `Q_5(mu_5)` and `Q_5(mu_25)`.

```text
Q_5(mu_5): 95513916015625 liftable fields
Three generator pairs, with power term omitted: 480621337890625 tuples
Q_5(mu_5): BF dimension / 5^31 = 9780749
Q_5(mu_25): BF dimension / 5^129 = 45474735088648777008056640749
```

## The positive torus bundle (Chapter 5)

Scripts: [positive_torus.gp](positive_torus.gp), [eisenstein_37.py](eisenstein_37.py), [metacyclic_check.py](metacyclic_check.py).

```sh
gp -f -q positive_torus.gp < /dev/null
python3 -B eisenstein_37.py
python3 -B metacyclic_check.py
```

[`positive_torus.gp`](positive_torus.gp) lists the irregular pairs with p < 300, computes `f(0)/p` and `f'(0)` modulo p from `B_k/k` and `B_{k+p-1}/(k+p-1)` modulo `p^2`, and gives `s_0` and `1-2 s_0` modulo p (Example 5.2.4 gives the row at 37). Every pair is simple and none has `2 s_0 = 1`.

```text
p, k, index, f(0)/p, f'(0), s0, 1-2*s0 (mod p), 2*s0=1?
[37, 32, 1, 14, 16, 13, 12, 0]
[59, 44, 1, 39, 33, 31, 57, 0]
[67, 58, 1, 33, 46, 59, 17, 0]
[101, 68, 1, 85, 59, 91, 21, 0]
[103, 24, 1, 102, 49, 82, 43, 0]
[131, 22, 1, 97, 106, 72, 119, 0]
[149, 130, 1, 125, 70, 94, 111, 0]
[157, 62, 2, 91, 109, 136, 43, 0]
[157, 110, 2, 48, 106, 121, 73, 0]
[233, 84, 1, 230, 101, 90, 54, 0]
[257, 164, 1, 133, 69, 229, 57, 0]
[263, 100, 1, 197, 176, 99, 66, 0]
[271, 84, 1, 130, 92, 193, 157, 0]
[283, 20, 1, 11, 268, 246, 75, 0]
[293, 156, 1, 236, 200, 75, 144, 0]
```

[`eisenstein_37.py`](eisenstein_37.py) repeats the computation at `(37, 32)` from exact Bernoulli numbers, enumerates the phase exponents of Proposition 5.1.1 for `N = 37, 37^2, 37^3`, and evaluates the metacyclic masses (a supplementary check, not stated in the paper). The line with `2h/p` compares the coefficient with the logarithm `h = (1/2 - s_0) log(1+p)` of the half-twisted monodromy eigenvalue (Example 5.2.4). Its lines on the Hecke operator `T_2` (the cusp forms `Delta*E4^5` and `Delta^2*E4^2`) and on the inserted mass are context for the Eisenstein congruence and are not used in the paper.

```text
Irregular pairs through 37: [(37, 32)]
B_32 = -7709321041217/510
Divided Bernoulli residues at weights 32, 68: [1, 22]
Divided interpolation points: [(6, 36), (7, 15)]
f(0)/p, f'(0), s0 modulo 37: 14, 16, 13
T2 matrix: [[1176, 1], [2280960000, 38784]]
T2 polynomial: X^2 - 39960*X + (-2235350016)
T2 roots modulo 37: [14, 23]; Eisenstein root 23
(a, b, c) modulo 37^2: (482, 926, 704)
Bockstein coefficient and 2h/p modulo 37: 12, 12
N=37^1: multiplicities 73/36, normalized sums 37/1369
N=37^2: multiplicities 73/36, normalized sums 37/1369
N=37^3: multiplicities 73/36, normalized sums 37/1369
Metacyclic masses, arithmetic and scalar: 150553, 1924777
Nonzero inserted mass by residue: {13: 49284}
```

[`metacyclic_check.py`](metacyclic_check.py) counts all homomorphisms from `Z_p^2 x| Z_p` (monodromy `diag(1+p*alpha, 1+p*beta)`) to `Z/p^2 x| Z/p` by brute force for p = 3, 5, 7 and compares with the mass formula `p^4+p^3-p` (alpha = beta) or `3p^3-p^2-p` (otherwise); this supplementary check is not stated in the paper (columns: p, alpha, beta, count, formula, agreement).

```text
3 1 1 105 105 True
3 1 2 69 69 True
3 2 3 69 69 True
3 0 1 69 69 True
5 1 1 745 745 True
5 1 2 345 345 True
5 2 3 345 345 True
5 0 1 345 345 True
7 1 1 2737 2737 True
7 1 2 973 973 True
7 2 3 973 973 True
7 0 1 973 973 True
```

[`weil_trace_check.py`](weil_trace_check.py) tests Proposition 5.1.2. It builds the operator `W_T` on the space of functions on `(Z/N^2)^2` with the transformation law under `N (Z/N^2)^2`, and compares its trace and its diagonal entries with the phase sum `Z_m` and the phases of Proposition 5.1.1, for random `a, c, m` with `p = 3, 5, 7` and `r = 1, 2` and for the case `a = (1+p)^alpha`, `c = (1+p)^(1/2)` up to `p = 37`; it also checks that `W_T` carries the Heisenberg operator of `y` to that of `T y`.

## The dilogarithm and K_3 (Chapter 6)

Scripts: [string_iwahori.py](string_iwahori.py), [string_iwahori2.py](string_iwahori2.py), [sl2_h1.py](sl2_h1.py), [iwahori_fields.py](iwahori_fields.py).

```sh
python3 -B string_iwahori.py     # about 6 minutes
python3 -B string_iwahori2.py
python3 -B sl2_h1.py
python3 -B iwahori_fields.py
```

The checks of the Iwahori class (Section 6.1) at `(p, n) = (7, 2)`, `(11, 2)`, `(11, 3)`. [`string_iwahori.py`](string_iwahori.py): the form `omega` of Proposition 6.1.1 is `p^2`-valued on `PP x nn` and skew on `nn` (20 of 20 random pairs each), a section gives a cocycle for the Iwahori class with `dc = 0` and values divisible by `p^2`, and (line 7, an additional check not used in the paper) the relations of the first congruence kernel, the identity among them and the value `+- p^3/4`. [`string_iwahori2.py`](string_iwahori2.py): the lens-space and Heisenberg values `-p^n tr(X^2)/2` and `-tr([X,Y]^2)/2` on fields that are not small. [`sl2_h1.py`](sl2_h1.py): upper bounds, from generators and relations, for `H^1(SL_2(F_p), sl_2)` and `H^1(SL_2(Z/p^2), sl_2(F_p))`; the bound is 0 for `p = 7, 11, 13, 17` (used in Proposition 6.1.2) and 1 for `p = 5`. [`iwahori_fields.py`](iwahori_fields.py) is a supplementary check (the torsor comparison for fields with values in the Iwahori subgroup) and is not used in the paper.

Scripts: [dilog.py](dilog.py), [dilog_cycles.py](dilog_cycles.py), [dilog_lie.py](dilog_lie.py), [dilog_values.py](dilog_values.py).

```sh
python3 -B dilog.py
python3 -B dilog_cycles.py       # about 7 minutes
python3 -B dilog_lie.py          # needs sympy and mpmath
python3 -B dilog_values.py
```

The checks of Section 6.2. [`dilog.py`](dilog.py): the five-term relation, the symmetries and the `p^2`-integrality of `D` (Lemma 6.2.2), and the cocycle property of `D-hat` (Lemma 6.2.3) at 8 random decorations for each ring; the control count is the number of decorations at which `D` of the lifts without the correction term is a cocycle. For `Z_7` (`n = 2, 3`) and `Z_11` (`n = 2`) this gives 24 of 24 and control 3, the numbers quoted in the paper. [`dilog_cycles.py`](dilog_cycles.py): bar cycles of lens spaces, three-tori and Heisenberg nilmanifolds. On the nine Iwahori cycles at 11 and 13 (Example 6.2.5) `D-hat = -c`; on the 28 small-field cycles the saved output makes the comparison with `-w^2 c`. Over `Z/7^2`, `Z/7^3`, `Z/11^2` and `Z/13^2` there are 37 cycles, 26 with nonzero value, and the control (agreement without the correction term) is 11. [`dilog_lie.py`](dilog_lie.py): the triple-derivative identity and the trilinear part `-tr(X[Y,Z])/2`. [`dilog_values.py`](dilog_values.py): the p-adic volume of the figure-eight knot complement for `p < 100`, `p = 1 mod 3`, and the dependence of `D(z)` on `z` modulo `p^n` (Lemma 6.2.2(3)).

Both [`dilog.py`](dilog.py) and [`dilog_cycles.py`](dilog_cycles.py) also run the equal-characteristic analogue over `F_p[[eps]]`, which the paper does not use; with those lines the totals are 40 decorations (control 6) and 55 cycles (39 nonzero, control 15). The modules [`potential.py`](potential.py), [`potential_group.py`](potential_group.py) and [`string_kim.py`](string_kim.py) are imported by these scripts (free Lie algebra arithmetic, and the crossed module for fields with values in the congruence kernel). Saved outputs accompany the longer checks. Timing lines depend on the machine and invocation.

## BF theory (Chapter 7)

Scripts: [bf_local_gl2.py](bf_local_gl2.py), [bf_global.gp](bf_global.gp).

```sh
python3 -B bf_local_gl2.py
gp -f -q -s 64000000 bf_global.gp < /dev/null
```

[`bf_local_gl2.py`](bf_local_gl2.py) checks the example after Theorem 7.2.1 over `Q_3(mu_3)`: the obstructed field, and for the liftable field the stabilizer, its commutator image and the number of surviving dual fields.

```text
Obstructed field: relation modulo 3^3 = (1, 0, 0, 1)
Obstructed field: relation modulo 3^4 = (28, 0, 0, 1)
Central obstruction digit: (1, 0, 0, 0)
Liftable field: gauge group 6561, stabilizer 729
Commutator image size 9, dual choices at x3 9
Surviving BF fields: 3^14 = 4782969
```

[`bf_global.gp`](bf_global.gp) checks the example after Theorem 7.3.2 for `F = Q(mu_3, sqrt(-31))`. It certifies the class group with `bnfcertify`, computes the ray class group modulo the cube of the prime above 3, constructs the ray character to `Z/9` lifting the class group character, and evaluates both sewn values. The ray basis printed depends on PARI's choice of generators. PARI/GP can return status zero after a script error, so check standard error.

```text
Field, discriminant, class number, class group, certified: [x^4 + 17*x^2 + 49, 8649, 3, [3], 1]
Primes at 3, e, f, prime class: [1, 2, 2, [0]]
Ray cyclic orders and their images in Cl(F): [[18, 3, 3], [1, 0, 0]]
Ray character to Z/9, in this basis: [1, 0, 0]
Principal local unit ray coordinates and character: [[12, 0, 0], 3]
Residues of Z/9 elements of order dividing 3: [0]
Trivial base: boundary size, unscaled contraction, lift mass: [6561, 6561, 1]
Nontrivial base: phase multiplicities, contraction: [[2187, 2187, 2187], 0]
```

## Script not used by this version

[`ribbon_maslov.gp`](ribbon_maslov.gp) reproduces two examples (a ribbon twist at 163 and four restriction images at 433) from an earlier version of the paper; they are not part of the current text.

## Supporting files and saved output

- [dilog.out](dilog.out)
- [dilog_cycles.out](dilog_cycles.out)
- [dilog_lie.out](dilog_lie.out)
- [dilog_values.out](dilog_values.out)
- [iwahori_fields.out](iwahori_fields.out)
- [sl2_h1.out](sl2_h1.out)
- [string_iwahori.out](string_iwahori.out)
- [string_iwahori2.out](string_iwahori2.out)
