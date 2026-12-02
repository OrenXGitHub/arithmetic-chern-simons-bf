"""Exact Bernoulli, Hecke, half-twist and metacyclic checks at (37, 32)."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt

from finite_phases import cyclotomic_coefficients


def rational_residue(value, modulus):
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def bernoulli_numbers(bound):
    numbers = [Fraction(1)]
    for n in range(1, bound + 1):
        total = sum(comb(n + 1, j) * numbers[j] for j in range(n))
        numbers.append(-total / (n + 1))
    return numbers


def cyclotomic_root_digit(prime, weight):
    numbers = bernoulli_numbers(weight + prime - 1)
    primes = [
        p for p in range(3, prime + 1, 2)
        if all(p % divisor for divisor in range(2, isqrt(p) + 1))
    ]
    irregular = [
        (p, k) for p in primes for k in range(2, p - 2, 2)
        if (numbers[k] / k).numerator % p == 0
    ]
    assert irregular == [(prime, weight)]
    print(f"Irregular pairs through {prime}: {irregular}")
    assert numbers[weight] == Fraction(-7709321041217, 510)
    print(f"B_{weight} = {numbers[weight]}")

    next_weight = weight + prime - 1
    residues = [
        rational_residue(numbers[k] / (k * prime), prime)
        for k in (weight, next_weight)
    ]
    assert residues == [1, 22]
    print(f"Divided Bernoulli residues at weights {weight}, {next_weight}: {residues}")

    # L_p(1-k) = -(1-p^(k-1))*B_k/k.  Modulo p after division by p,
    # this is f(0)/p + (1-k)*f'(0) for f((1+p)^s-1)=L_p(s).
    points = [(1 - k) % prime for k in (weight, next_weight)]
    values = [-entry % prime for entry in residues]
    slope = (values[1] - values[0]) * pow(points[1] - points[0], -1, prime) % prime
    intercept = (values[0] - points[0] * slope) % prime
    root = -intercept * pow(slope, -1, prime) % prime
    assert (intercept, slope, root) == (14, 16, 13)
    print(f"Divided interpolation points: {list(zip(points, values))}")
    print(f"f(0)/p, f'(0), s0 modulo {prime}: {intercept}, {slope}, {root}")
    return root


def multiply(left, right, degree):
    return [
        sum(left[j] * right[n-j] for j in range(n+1))
        for n in range(degree+1)
    ]


def power(series, exponent, degree):
    result = [1] + [0] * degree
    for _ in range(exponent):
        result = multiply(result, series, degree)
    return result


def check_hecke_branch(prime, weight):
    # The usual basis at weight 32 is Delta*E4^5, Delta^2*E4^2.
    # The q and q^2 coefficients recover coordinates in this basis.
    degree = 4
    e4 = [1] + [
        240 * sum(d**3 for d in range(1, n + 1) if n % d == 0)
        for n in range(1, degree + 1)
    ]
    delta = [0, 1, 0, 0, 0]
    for n in range(1, degree):
        factor = [
            (-1)**(i // n) * comb(24, i // n) if i % n == 0 else 0
            for i in range(degree + 1)
        ]
        delta = multiply(delta, factor, degree)
    f = multiply(delta, power(e4, 5, degree), degree)
    g = multiply(power(delta, 2, degree), power(e4, 2, degree), degree)

    def hecke_column(form):
        first = form[2]
        second = form[4] + 2**(weight - 1) * form[1]
        return first, second - first * f[2]

    (a, c), (b, d) = hecke_column(f), hecke_column(g)
    trace, determinant = a + d, a*d - b*c
    roots = [x for x in range(prime) if (x*x - trace*x + determinant) % prime == 0]
    eisenstein_root = (1 + pow(2, weight - 1, prime)) % prime
    assert (a, b, c, d) == (1176, 1, 2280960000, 38784)
    assert (trace, determinant, roots, eisenstein_root) == (
        39960, -2235350016, [14, 23], 23
    )
    print(f"T2 matrix: [[{a}, {b}], [{c}, {d}]]")
    print(f"T2 polynomial: X^2 - {trace}*X + ({determinant})")
    print(f"T2 roots modulo {prime}: {roots}; Eisenstein root {eisenstein_root}")


def half_twist_data(prime, precision, root):
    """Monodromy residues for any integral lift of the first digit s0."""
    modulus = prime ** (2 * precision)
    exponent_modulus = prime ** (2 * precision - 1)
    a = pow(1 + prime, root, modulus)
    b = pow(1 + prime, 1 - root, modulus)
    c = pow(1 + prime, pow(2, -1, exponent_modulus), modulus)
    assert a*b % modulus == c*c % modulus == 1 + prime
    return a, b, c


def half_twist_phases(prime, precision, root):
    modulus = prime**precision
    lift_modulus = modulus**2
    a, b, c = half_twist_data(prime, precision, root)
    factors = ((c * pow(a, -1, lift_modulus) - 1) % lift_modulus,
               (c * pow(b, -1, lift_modulus) - 1) % lift_modulus)
    assert gcd(c-a, modulus) == gcd(c-b, modulus) == gcd(c-1, modulus) == prime

    phases = Counter()
    for u, v in product(range(prime), repeat=2):
        lifted_u, lifted_v = u * (modulus // prime), v * (modulus // prime)
        bockstein_u, remainder_u = divmod(factors[0] * lifted_u, modulus)
        bockstein_v, remainder_v = divmod(factors[1] * lifted_v, modulus)
        assert remainder_u == remainder_v == 0
        cup = (-lifted_u * bockstein_v + lifted_v * bockstein_u) % modulus
        exponent, remainder = divmod(cup, modulus // prime)
        assert remainder == 0
        assert exponent == (1 - 2 * root) * u*v % prime
        phases[exponent] += 1
    return phases


def check_half_twist(prime, root):
    a, b, c = half_twist_data(prime, 1, root)
    bockstein = (b-a) // prime * pow(c, -1, prime) % prime
    # log(1+p) = p modulo p^2 for odd p, hence 2h/p = 1-2s0 mod p.
    hamiltonian_twice = (1 - 2*root) % prime
    assert bockstein == hamiltonian_twice == 12
    print(f"(a, b, c) modulo {prime}^2: {(a, b, c)}")
    print(f"Bockstein coefficient and 2h/p modulo {prime}: {bockstein}, {hamiltonian_twice}")
    for precision in (1, 2, 3):
        phases = half_twist_phases(prime, precision, root)
        assert phases == half_twist_phases(prime, precision, root + prime)
        assert [phases[0], phases[1]] == [2*prime-1, prime-1]
        assert all(phases[k] == prime-1 for k in range(1, prime))
        # The free base summand and the automorphism group both have order p.
        unit_level = cyclotomic_coefficients(phases, prime, 1)
        divisible_level = cyclotomic_coefficients({0: sum(phases.values())}, prime, 1)
        assert unit_level == {0: prime}
        assert divisible_level == {0: prime**2}
        print(f"N={prime}^{precision}: multiplicities {phases[0]}/{phases[1]}, "
              f"normalized sums {unit_level[0]}/{divisible_level[0]}")


def metacyclic_mass(prime, first_slope, second_slope):
    """Count the quotient triples from the metacyclic presentation."""
    vectors = list(product(range(prime), repeat=2))
    total = 0
    inserted = Counter()
    for wx, wy in vectors:
        # With v1=0, v2 is any vector in the kernel of its relation.
        total += prime**2 if wx == 0 and wy == second_slope else prime
        for vx, vy in vectors[1:]:
            if ((wy - first_slope) * vx - wx * vy) % prime:
                continue
            # With v1 nonzero, v2 runs over scalar multiples of v1.
            second_relation = ((wy - second_slope) * vx - wx * vy) % prime
            choices = 1 if second_relation else prime
            total += choices
            if vx:
                # The insertion uses the ratio of commutator to p-th power.
                ratio = (wy * vx - wx * vy) * pow(vx, -1, prime) % prime
                inserted[ratio] += choices
    return total, inserted


def check_metacyclic_mass(prime, root):
    arithmetic, inserted = metacyclic_mass(prime, root, (1 - root) % prime)
    scalar, _ = metacyclic_mass(prime, root, root)
    assert arithmetic == 3 * prime**3 - prime**2 - prime == 150553
    assert scalar == prime**4 + prime**3 - prime == 1924777
    assert inserted == {root: prime * (prime**2 - prime)}
    print(f"Metacyclic masses, arithmetic and scalar: {arithmetic}, {scalar}")
    print(f"Nonzero inserted mass by residue: {dict(inserted)}")


if __name__ == "__main__":
    p, k = 37, 32
    root_digit = cyclotomic_root_digit(p, k)
    check_hecke_branch(p, k)
    check_half_twist(p, root_digit)
    check_metacyclic_mass(p, root_digit)
