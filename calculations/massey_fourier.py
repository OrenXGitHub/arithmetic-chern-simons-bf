"""Check the finite Fourier calculation in the Massey-potential section."""

from collections import Counter
from itertools import product

P = 37


def kl3_counts(parameter):
    return Counter(
        (a + b + parameter * pow(a * b, -1, P)) % P
        for a, b in product(range(1, P), repeat=2)
    )


def full_counts(coefficient, charges):
    u, v, w, z = charges
    return Counter(
        (coefficient * r * y * g * s - u * r - v * y - w * g - z * s) % P
        for r, y, g, s in product(range(P), repeat=4)
    )


def verify_fourier():
    c = -14 % P
    for r, z in product(range(P), repeat=2):
        counts = Counter(c * y * (r + z) % P for y in range(P))
        if (r + z) % P == 0:
            assert counts == {0: P}
        else:
            assert len(counts) == P and set(counts.values()) == {1}

    histogram = kl3_counts(-pow(c, -1, P) % P)
    assert [histogram[i] for i in range(3)] == [24, 33, 42]
    full = full_counts(c, (1, 1, 1, 1))
    assert len({full[i] - P * histogram[i] for i in range(P)}) == 1
    assert len(set(full_counts(0, (1, 1, 1, 1)).values())) == 1
    print("Fourier square: reflection on 37 root coordinates")
    print("Kl_3(8) first exponent counts: 24, 33, 42")


def verify_cap_normalization():
    cubic_charge = 1
    arithmetic_charge = -cubic_charge * pow(4, -1, P) % P
    for r, g, s in product(range(P), repeat=3):
        arithmetic_constraint = (22 * r * g * s - arithmetic_charge) % P == 0
        cyclic_constraint = (-14 * r * g * s - cubic_charge) % P == 0
        assert arithmetic_constraint == cyclic_constraint
        for ar_y in (0, 1, 20):
            y = -ar_y * pow(4, -1, P)
            assert (22 * r * ar_y * g * s - arithmetic_charge * ar_y) % P \
                == (-14 * r * y * g * s - cubic_charge * y) % P
    assert -arithmetic_charge * pow(22, -1, P) % P == 8
    assert -pow(22, -1, P) % P == 5
    print("Decorated cap: arithmetic compact charge 9 gives Kl_3(8)/37")


def verify_cartan_cap():
    counts = full_counts(-14, (0, 0, 1, 1))
    nonzero_counts = {counts[i] for i in range(1, P)}
    assert len(nonzero_counts) == 1
    assert counts[0] - nonzero_counts.pop() == -P * (P - 1)
    print("Cartan cap with two unit charges: -36/37")


if __name__ == "__main__":
    verify_fourier()
    verify_cap_normalization()
    verify_cartan_cap()
