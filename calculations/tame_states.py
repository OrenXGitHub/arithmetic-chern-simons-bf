"""Tame cyclic states at residue sizes 7 and 19 (Proposition 4.2.1(3))."""

from collections import Counter
from itertools import product

from finite_phases import cyclotomic_coefficients


def cyclic_cocycle(a, b, c, order, level):
    return level * (a % order) * ((b % order + c % order) // order) % order


def stabilizer_exponent(t, s, g, q, order, level):
    def transgress(a, b):
        return (
            cyclic_cocycle(g, a, b, order, level)
            - cyclic_cocycle(a, g, b, order, level)
            + cyclic_cocycle(a, b, g, order, level)
        )

    return (
        transgress(s, t) - transgress(q*t, s)
        - sum(transgress(j*t, t) for j in range(1, q))
    ) % order


def check_cyclic_states():
    order, level = 3, 1
    for a, b, c, d in product(range(order), repeat=4):
        def omega(x, y, z):
            return cyclic_cocycle(x, y, z, order, level)

        boundary = (
            omega(b,c,d) - omega(a+b,c,d) + omega(a,b+c,d)
            - omega(a,b,c+d) + omega(a,b,c)
        )
        assert boundary % order == 0

    for q, expected in ((7, 3), (19, 9)):
        fluxes, phases = set(), Counter()
        for t, s in product(range(order), repeat=2):
            if (q*t-t) % order:
                continue
            character = [stabilizer_exponent(t, s, g, q, order, level)
                         for g in range(order)]
            assert character == [-((q-1)//order) * t * g % order for g in range(order)]
            phases.update(character)
            if not any(character):
                fluxes.add(t)
        exact = cyclotomic_coefficients(phases, order, 1)
        assert exact == {0: order * expected}
        print(f"C3, q={q}: surviving fluxes {sorted(fluxes)}, dimension {exact[0]//order}")


if __name__ == "__main__":
    check_cyclic_states()
