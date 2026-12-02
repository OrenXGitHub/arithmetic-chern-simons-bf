"""Obstructions and stabilizer characters for K1/K4 -> K1/K3 at p=3."""

from itertools import product

IDENTITY = (1, 0, 0, 1)
ZERO = (0, 0, 0, 0)
E11 = (1, 0, 0, 0)
E12 = (0, 1, 0, 0)


def multiply(left, right, modulus):
    a, b, c, d = left
    e, f, g, h = right
    return ((a*e+b*g) % modulus, (a*f+b*h) % modulus,
            (c*e+d*g) % modulus, (c*f+d*h) % modulus)


def inverse(matrix, modulus):
    a, b, c, d = matrix
    inverse_determinant = pow(a*d-b*c, -1, modulus)
    return tuple(entry*inverse_determinant % modulus for entry in (d, -b, -c, a))


def power(matrix, exponent, modulus):
    value = IDENTITY
    # Only exponents p=3 occur in the Demushkin relation.
    for _ in range(exponent):
        value = multiply(value, matrix, modulus)
    return value


def commutator(left, right, modulus):
    return multiply(
        multiply(multiply(left, right, modulus), inverse(left, modulus), modulus),
        inverse(right, modulus), modulus,
    )


def demushkin_word(generators, prime, modulus):
    relation = power(generators[0], prime, modulus)
    for i in range(0, len(generators), 2):
        relation = multiply(
            relation, commutator(generators[i], generators[i+1], modulus), modulus
        )
    return relation


def from_digits(prime, *digits):
    """I + p*digits[0] + p^2*digits[1] + ... as an integer matrix."""
    return tuple(
        diagonal + sum(prime**(i+1) * digit[j] for i, digit in enumerate(digits))
        for j, diagonal in enumerate(IDENTITY)
    )


def central_digit(matrix, prime):
    digits = [divmod(entry-diagonal, prime**3)
              for entry, diagonal in zip(matrix, IDENTITY)]
    assert all(remainder == 0 for _, remainder in digits)
    return tuple(digit % prime for digit, _ in digits)


def check_obstructed_field(prime, generator_count, matrices):
    modulus = prime**4
    test = [from_digits(prime, ZERO, E11)] + [IDENTITY] * (generator_count - 1)
    assert demushkin_word(test, prime, prime**3) == IDENTITY
    obstruction = demushkin_word(test, prime, modulus)
    assert central_digit(obstruction, prime) == E11

    # Kernel elements have exponent p and commute with all first congruence
    # elements. Thus changes of lifts in distinct coordinates are independent.
    for digit in matrices:
        kernel_element = from_digits(prime, ZERO, ZERO, digit)
        assert power(kernel_element, prime, modulus) == IDENTITY
        assert all(commutator(kernel_element, g, modulus) == IDENTITY for g in test)
        for i, g in enumerate(test):
            changed = test[:]
            changed[i] = multiply(g, kernel_element, modulus)
            assert demushkin_word(changed, prime, modulus) == obstruction

    # The dual functional extracting the (1,1) entry takes value 1 on E11.
    print(f"Obstructed field: relation modulo {prime}^3 = {IDENTITY}")
    print(f"Obstructed field: relation modulo {prime}^4 = {obstruction}")
    print(f"Central obstruction digit: {central_digit(obstruction, prime)}")


def check_liftable_field(prime, generator_count, matrices):
    base_modulus, lift_modulus = prime**3, prime**4
    x3 = from_digits(prime, E12)
    test = [IDENTITY] * generator_count
    test[2] = x3
    assert demushkin_word(test, prime, lift_modulus) == IDENTITY

    stabilizer_size = 0
    commutator_digits = set()
    for leading, next_digit in product(matrices, repeat=2):
        gauge = from_digits(prime, leading, next_digit)
        if commutator(gauge, x3, base_modulus) != IDENTITY:
            continue
        stabilizer_size += 1
        assert leading[0] == leading[3] and leading[2] == 0
        defect = central_digit(commutator(gauge, x3, lift_modulus), prime)
        commutator_digits.add(defect)

    # Check the image against the Lie bracket [Y,E12].
    expected = {
        tuple((a-b) % prime for a, b in zip(
            multiply(y, E12, prime), multiply(E12, y, prime)
        ))
        for y in matrices
    }
    assert commutator_digits == expected
    assert stabilizer_size == prime**6
    assert len(commutator_digits) == prime**2

    # Local Tate duality lets us enumerate the dual functional at x3.
    # The functional at every other generator is free.
    annihilators = [
        vector for vector in matrices
        if all(sum(a*b for a, b in zip(vector, digit)) % prime == 0
               for digit in commutator_digits)
    ]
    surviving = len(annihilators) * prime ** (4 * (generator_count - 1))
    assert surviving == prime ** (4*generator_count - 2) == 4782969
    print(f"Liftable field: gauge group {prime**8}, stabilizer {stabilizer_size}")
    print(f"Commutator image size {len(commutator_digits)}, dual choices at x3 {len(annihilators)}")
    print(f"Surviving BF fields: {prime}^{4*generator_count-2} = {surviving}")


if __name__ == "__main__":
    p = 3
    d = (p-1) + 2  # [Q_p(mu_p):Q_p]+2
    digits = list(product(range(p), repeat=4))
    check_obstructed_field(p, d, digits)
    check_liftable_field(p, d, digits)
