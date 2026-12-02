"""Exact prime-power character sums for the finite CS examples."""

from collections import Counter
from fractions import Fraction
from itertools import product


def cyclotomic_coefficients(counts, prime, precision):
    """Evaluate a phase histogram in Q[z]/(Phi_(p^n)(z)), z primitive.

    Phi_(p^n) = 1 + z^(p^(n-1)) + ... + z^((p-1)*p^(n-1)).
    For each residue modulo p^(n-1), eliminate the highest term using
    that relation. Keys of the returned dictionary are exponents of z.
    """
    step = prime ** (precision - 1)
    modulus = prime * step
    coefficients = [0] * modulus
    for exponent, multiplicity in counts.items():
        coefficients[exponent % modulus] += multiplicity

    degree = (prime - 1) * step
    return {
        exponent: coefficient
        for exponent in range(degree)
        if (coefficient := coefficients[exponent]
            - coefficients[degree + exponent % step])
    }


def check_hyperbolic_blocks(prime):
    """Normalized elimination of v(Du+alpha)+beta*u, all modulo p^2."""
    modulus = prime**2
    cases = (
        (1, 0, 0, 0, 1, "1"),
        (prime, 0, 0, 0, prime, str(prime)),
        (prime, 1, 0, 0, 0, "0"),
        (prime, prime, 1, 0, 0, "0"),
        (prime, prime, prime, modulus-prime, prime,
         f"{prime} * zeta_{modulus}^{modulus-prime}"),
    )
    for differential, alpha, beta, phase, expected_mass, label in cases:
        raw = Counter(
            (v * (differential * u + alpha) + beta * u) % modulus
            for u, v in product(range(modulus), repeat=2)
        )
        direct = cyclotomic_coefficients(raw, prime, 2)
        assert all(value % modulus == 0 for value in direct.values())
        normalized = {key: value // modulus for key, value in direct.items()}
        solutions = Counter(
            beta * u % modulus for u in range(modulus)
            if (differential * u + alpha) % modulus == 0
        )
        assert normalized == cyclotomic_coefficients(solutions, prime, 2)
        expected = cyclotomic_coefficients({phase: expected_mass}, prime, 2)
        assert normalized == expected
        print(f"D={differential}, alpha={alpha}, beta={beta}: {label}")


def check_acyclic_probability_factors(prime):
    """The undisturbed and oscillatory probability averages, exactly."""
    for precision in (1, 2, 3):
        modulus = prime**precision
        phase_counts = Counter(
            u * v % modulus for u, v in product(range(modulus), repeat=2)
        )
        oscillatory = cyclotomic_coefficients(phase_counts, prime, precision)
        constant = cyclotomic_coefficients({0: modulus**2}, prime, precision)
        assert oscillatory == {0: modulus}
        assert constant == {0: modulus**2}
        average = Fraction(oscillatory[0], modulus**2)
        print(f"Acyclic example at modulus {modulus}: h0 = 1, h1 = {average}")


def check_closed_quadratic_algebra(prime):
    """Test half precision on an exterior DGA of cohomological dimension 3.

    The ordered trace extracts e1*e2*e3, and d(e1)=D*e2*e3,
    d(e2)=d(e3)=0. For x*e1+y*e2+z*e3, the curvature is
    D*x*e2*e3 and the action is D*x^2/2. The free y,z sums
    enter by their exact multiplicity.
    """
    for differential, precision, expected_label in (
        (1, 2, "3125"),
        (prime, 2, "-3125 * sqrt(5)"),
        (1, 3, "-78125 * sqrt(5)"),
        (prime, 3, "390625"),
    ):
        modulus = prime**precision
        half = pow(2, -1, modulus)
        raw = Counter()
        for x in range(modulus):
            raw[differential * half * x*x % modulus] += modulus**2
        localized = Counter()
        for residual_x in range(prime):
            if differential * residual_x % prime:
                continue
            # For odd precision select a lift flat modulo p^2, when it exists.
            if precision == 3:
                lifts = [
                    residual_x + prime * digit for digit in range(prime)
                    if differential * (residual_x + prime * digit) % prime**2 == 0
                ]
                if not lifts:
                    continue
                x = lifts[0]
                for variation in range(prime):
                    exponent = (
                        differential * half * x*x
                        + prime**2 * half * differential * variation**2
                    )
                    # p^3 from the top digits and p^4 from y,z and their
                    # middle digits. Then sum the middle digit of x.
                    localized[exponent % modulus] += prime**7
            else:
                exponent = differential * half * residual_x**2
                # p^3 from the top digits and p^2 from residual y,z.
                localized[exponent % modulus] += prime**5
        actual = cyclotomic_coefficients(raw, prime, precision)
        assert actual == cyclotomic_coefficients(localized, prime, precision)

        if precision == 2 and differential == 1:
            assert actual == {0: prime**5}
        elif precision == 3 and differential == prime:
            assert actual == {0: prime**8}
        else:
            # For p=5 the quadratic Gauss sum for x^2 is sqrt(5),
            # represented by 1+2*zeta_5+2*zeta_5^4. Its square is 5.
            step = prime ** (precision - 1)
            positive_gauss = {0: 1, step: 2, 4 * step: 2}
            square = Counter()
            for exponent, coefficient in positive_gauss.items():
                for other_exponent, other_coefficient in positive_gauss.items():
                    square[exponent + other_exponent] += coefficient * other_coefficient
            assert cyclotomic_coefficients(square, prime, precision) == {0: 5}
            # n=2: p^4 free y,z times p^1 repeated x, then the level-p Gauss sum.
            # n=3: p^6 free y,z times p^1, then the level-p Gauss sum.
            scale = prime**5 if precision == 2 else prime**7
            expected = {key: -scale * value for key, value in positive_gauss.items()}
            assert actual == cyclotomic_coefficients(expected, prime, precision)
        print(f"Closed model D={differential}, n={precision}: {expected_label}")


if __name__ == "__main__":
    check_hyperbolic_blocks(5)
    check_acyclic_probability_factors(5)
    check_closed_quadratic_algebra(5)
