"""Count the wild Chern–Simons and BF states by matrix enumeration."""

from collections import Counter
from itertools import product

from bf_local_gl2 import ZERO, multiply


def plus(left, right, prime):
    return tuple((x + y) % prime for x, y in zip(left, right))


def bracket(left, right, prime):
    return tuple(
        (x - y) % prime
        for x, y in zip(multiply(left, right, prime), multiply(right, left, prime))
    )


def convolution(first, second, prime):
    result = Counter()
    for left, count_left in first.items():
        for right, count_right in second.items():
            result[plus(left, right, prime)] += count_left * count_right
    return result


def main():
    # Q_5(mu_5) has degree four, hence three generator pairs.
    prime = 5
    genus = 3
    matrices = tuple(product(range(prime), repeat=4))
    ordinary = Counter()
    with_power = Counter()
    centralizer_sizes = Counter()
    for left, right in product(matrices, repeat=2):
        obstruction = bracket(left, right, prime)
        ordinary[obstruction] += 1
        if obstruction == ZERO:
            centralizer_sizes[left] += 1
        with_power[plus(left, obstruction, prime)] += 1

    pair_tail = Counter({ZERO: 1})
    for _ in range(genus - 1):
        pair_tail = convolution(pair_tail, ordinary, prime)
    one_power = convolution(with_power, pair_tail, prime)[ZERO]
    no_power = convolution(ordinary, pair_tail, prime)[ZERO]

    expected_one = prime ** (8 * genus - 4) + (prime**2 - 1) * prime ** (6 * genus - 4)
    expected_zero = prime ** (8 * genus - 3) + (prime**3 - 1) * prime ** (6 * genus - 3)
    assert one_power == expected_one
    assert no_power == expected_zero

    print(f"Q_5(mu_5): {one_power} liftable fields")
    print(f"Three generator pairs, with power term omitted: {no_power} tuples")

    # Dimensions of the second-field fibres come from the centralizer
    # annihilator. Enumerate the centralizers, using the convolution
    # counts for the scalar indices and commutativity for the others.
    assert sum(size == prime**4 for size in centralizer_sizes.values()) == prime
    for has_power, liftable in ((True, one_power), (False, no_power)):
        if not has_power:
            # The local field Q_5(mu_25) has degree twenty.
            genus = 11
            histogram = Counter({ZERO: 1})
            for _ in range(genus):
                histogram = convolution(histogram, ordinary, prime)
            liftable = histogram[ZERO]
        exponent = 2 * genus - int(has_power)
        weighted_count = sum(
            liftable if size == prime**4 else size**exponent
            for size in centralizer_sizes.values()
        )
        dimension = prime ** (8 * genus - 4) * weighted_count
        if has_power:
            scale = 12 * genus - 5
            expected = (prime ** (4 * genus - 2)
                        + (prime**2 - 1) * prime ** (2 * genus - 2)
                        + (prime**3 - 1))
            field = "Q_5(mu_5)"
        else:
            scale = 12 * genus - 3
            expected = (prime ** (4 * genus - 3)
                        + (prime**3 - 1) * prime ** (2 * genus - 3)
                        + (prime**3 - 1))
            field = "Q_5(mu_25)"
        assert dimension == prime**scale * expected
        print(f"{field}: BF dimension / 5^{scale} = {expected}")


if __name__ == "__main__":
    main()
