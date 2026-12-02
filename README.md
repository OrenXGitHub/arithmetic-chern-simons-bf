# Arithmetic Chern–Simons Theory with Boundary

Oren Ben-Bassat and Tony Pantev

Unpublished draft.

## [Read the current manuscript (PDF)](companion-core.pdf)

To follow the script links, [download the PDF](https://github.com/OrenXGitHub/arithmetic-chern-simons-bf/raw/refs/heads/main/companion-core.pdf) and open it in a PDF viewer.

Kim's arithmetic Chern–Simons invariant of a Galois representation becomes, once the number ring has boundary at p, a vector in a line attached to the boundary. We build this structure on cochain models of global, syntomic and local Galois cohomology: the cubic action of each filling is a section of one boundary torsor, with an explicit gauge cocycle that needs no flatness, and the glued action has the Bockstein pairing as its quadratic term. Over Z/p^n the finite phase sums localize on fields flat to half the precision, and states of fillings glue. We compute the state spaces of tame primes (a Frobenius-twisted Verlinde formula), of cyclic levels at wild primes, and of the first congruence quotient of GL_2(Z_p). At an irregular prime of index one at which the p-adic L-function has a simple zero, we describe the Galois group of the positive cyclotomic torus bundle, whose monodromy is governed by that zero. A last chapter treats arithmetic BF theory separately.

## arXiv

The arXiv link will be added here after submission.

## Computations

The scripts in [calculations](calculations/) reproduce the numerical checks described in the guide. The [calculation guide](calculations/README.md) gives the commands, the paper location of each check and the expected output.

## Requirements

- Python 3.8 or newer (standard library only, except `calculations/dilog_lie.py`, which needs sympy and mpmath)
- PARI/GP for the `.gp` scripts (checked with GP 2.19.0)

## Quick check

Without running the computations, check the syntax of the Python scripts with

```bash
python3 -m py_compile calculations/*.py
```
