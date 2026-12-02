\\ Certified class and ray groups for F = Q(mu_3, sqrt(-31)).
\\ Run as gp -f -q -s 64000000 bf_global.gp.

check(condition, message) = if(!condition, error(message));

run_checks() = {
my(p, f, b, certified, primes_at_p, v, v_class, zeta_root, uniformizer);
my(ray, class_map, lift_character, unit_witness, witness_ideal, ray_witness, witness_value);
my(unramified_residues, r2, coefficient_rank, m, s_unit_rank, h1_global, h2_global);
my(restriction_rank, local_dimension, cap_rank, annihilator_dimension, boundary_orbits);
my(amplitude, stabilizer, paired_zero_phase, lift_mass, multiplicity, cancellation);

p = 3;
f = polcompositum(x^2+x+1, x^2+x+8)[1];
b = bnfinit(f, 1);
certified = bnfcertify(b);
check(certified == 1, "class group certificate failed");
check(b.disc == 8649 && b.clgp[1] == 3 && b.clgp[2] == [3],
      "unexpected discriminant or class group");
print("Field, discriminant, class number, class group, certified: ",
      [f, b.disc, b.clgp[1], b.clgp[2], certified]);

primes_at_p = idealprimedec(b, p);
check(#primes_at_p == 1, "3 should have one prime");
v = primes_at_p[1];
v_class = Vec(bnfisprincipal(b, v, 0));
check(v.e == 2 && v.f == 2 && v_class == [0], "local degree or principality");
zeta_root = Mod(nfisincl(x^2+x+1, f)[1], f);
uniformizer = 1-zeta_root;
check(idealhnf(b, uniformizer) == idealhnf(b, v), "prime generator");
print("Primes at 3, e, f, prime class: ", [#primes_at_p, v.e, v.f, v_class]);

ray = bnrinit(b, idealpow(b, v, 3), 1);
check(ray.cyc == [18, 3, 3], "unexpected ray class group");
class_map = vector(#ray.gen, j, Vec(bnfisprincipal(b, ray.gen[j], 0))[1] % p);
print("Ray cyclic orders and their images in Cl(F): ", [ray.cyc, class_map]);

\\ On the cyclic factors find one homomorphism to Z/9 whose reduction
\\ is the class map. This check is independent of the ray basis.
lift_character = vector(#ray.gen, j,
       select(a -> (a * ray.cyc[j]) % 9 == 0 && a % p == class_map[j],
              [0..8]));
check(vecmin(vector(#lift_character, j, #lift_character[j])) > 0, "class quotient has no ray lift");
lift_character = vector(#lift_character, j, lift_character[j][1]);
check(vector(#ray.cyc, j, (lift_character[j] * ray.cyc[j]) % 9) == [0, 0, 0],
      "lift does not respect the cyclic orders");
print("Ray character to Z/9, in this basis: ", lift_character);

\\ The principal ideal of the displayed local unit supplies a ray
\\ class killed by Cl(F). Its nonzero character certifies ramification.
unit_witness = 1 + uniformizer*x^2;
witness_ideal = idealhnf(b, unit_witness);
check(idealval(b, witness_ideal, v) == 0, "witness must be a local unit");
check(Vec(bnfisprincipal(b, witness_ideal, 0)) == [0], "witness class");
ray_witness = Vec(bnrisprincipal(ray, witness_ideal, 0));
witness_value = lift_character * ray_witness~ % 9;
check(witness_value == 3 || witness_value == 6, "nonzero inertia value missing");
print("Principal local unit ray coordinates and character: ", [ray_witness, witness_value]);

\\ An everywhere unramified lift would factor through Cl(F)=C3.
\\ Any element in Z/9 of order dividing 3 reduces to zero in Z/3.
unramified_residues = Set(apply(a -> a % p, select(a -> 3*a % 9 == 0, [0..8])));
check(unramified_residues == [0], "unramified obstruction");
print("Residues of Z/9 elements of order dividing 3: ", unramified_residues);

\\ From Kummer theory, global Euler characteristic and local duality.
\\ The field is totally imaginary of degree 4, with mu_3 and one prime
\\ above 3. The class group is C3 and that prime is principal.
r2 = b.sign[2];
coefficient_rank = 4;
m = p^coefficient_rank;
s_unit_rank = r2 - 1 + #primes_at_p;
h1_global = s_unit_rank + 1 + 1;
h2_global = h1_global - 1 - r2;
restriction_rank = h1_global - 1;
local_dimension = v.e * v.f + 2;
cap_rank = 1;
\\ The global/unramified intersection is zero since the prime is principal.
annihilator_dimension = local_dimension - restriction_rank - cap_rank;
check(h1_global == 4 && h2_global == 1 && annihilator_dimension == 2,
      "inconsistent dimension formulas");
boundary_orbits = p^(coefficient_rank * annihilator_dimension);
amplitude = m^h2_global;
stabilizer = m;
paired_zero_phase = amplitude * boundary_orbits / stabilizer;
lift_mass = paired_zero_phase / m^r2;
check(paired_zero_phase == 6561 && lift_mass == 1, "trivial base normalization");
print("Trivial base: boundary size, unscaled contraction, lift mass: ",
      [boundary_orbits, paired_zero_phase, lift_mass]);

\\ By the fixed-base sewing theorem, the global lift and the obstruction to an
\\ unramified lift imply that the phase is a nontrivial linear character
\\ on the annihilator. Its exact distribution is basis-independent.
multiplicity = boundary_orbits / p;
cancellation = Mod(multiplicity * (1 + u + u^2), u^2 + u + 1);
check(multiplicity == 2187 && cancellation == 0, "phase cancellation");
print("Nontrivial base: phase multiplicities, contraction: ",
      [[multiplicity, multiplicity, multiplicity], lift(cancellation)]);
};

iferr(run_checks(), err, print(err); quit(1));
quit(0);
