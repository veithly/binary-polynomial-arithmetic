# Binary polynomial arithmetic

A single Python module for exact arithmetic and deterministic irreducibility
testing in GF(2)[X]. It uses plain, nonnegative Python integers and has no
dependencies outside the standard library. Requires Python 3.10 or later.

## Encoding

Bit `i` gives the coefficient of X to the power `i`. For example,
`0b1011` represents X³ + X + 1, and `X` is `0b10`. Addition and
subtraction both use XOR. Ordinary integer multiplication, division and
remainder are **not** their polynomial counterparts.

Copy `gf2poly.py` beside your code, or try these examples from the checkout:

```pycon
>>> import gf2poly as p
>>> f = 0b1011
>>> p.degree(f)
3
>>> bin(p.add(f, 0b11))
'0b1000'
>>> product = p.multiply(f, 0b111)
>>> bin(product)
'0b110001'
>>> p.divmod_poly(product, f)
(7, 0)
>>> p.gcd(product, f) == f
True
>>> p.pow_mod(p.X, 7, f)
1
>>> p.is_irreducible(f), p.is_irreducible(product)
(True, False)

```

## API and edge cases

| Call | Result |
| --- | --- |
| `degree(f)` | Highest nonzero exponent, or −1 for zero |
| `add(a, b)` | Sum, equivalently difference |
| `multiply(a, b)` | Carryless product, without modular reduction |
| `square(f)` | Unreduced square by doubling exponents |
| `divmod_poly(a, b)` | Quotient and remainder; remainder degree is less than divisor degree |
| `mod(f, modulus)` | Polynomial remainder |
| `gcd(a, b)` | Monic GCD; `gcd(0, 0)` returns zero |
| `pow_mod(base, exponent, modulus)` | Binary exponentiation; the exponent is an ordinary integer |
| `is_irreducible(f)` | Boolean; zero and one are false, both degree-one inputs are true |

Every argument must be a plain `int`. Booleans and other types, including
integer subclasses, raise `TypeError`. Negative inputs raise `ValueError`.
Zero divisors and zero moduli raise `ZeroDivisionError`. A modulus of one
is valid and always gives remainder zero. Exponent zero gives one reduced
modulo the modulus, even for base zero.

## Why the irreducibility test works

Over GF(2), X raised to 2ᵏ minus X is the product, without repetition, of
all monic irreducibles whose degrees divide k. For an input of degree n
greater than one, Rabin's test requires both conditions:

1. After n modular squarings starting from X, the result is X again.
2. After n/p squarings for each distinct prime divisor p of n, the GCD
   of the input with the current result minus X is one.

The first condition forces distinct factors with degrees dividing n.
Every proper divisor of n divides some n/p, so the second condition
rules out all smaller factors. This tests irreducibility, not whether
X generates the multiplicative group of the resulting field.

The module factors only the integer degree by trial division. It reuses
one chain of modular squarings and never constructs the enormous
unreduced power. Operations are variable-time, intended for algebra and
experimentation rather than secret-dependent computation.

## Tests

```sh
python -B -m unittest -v
python -B -m doctest README.md
```

The tests compare all 2,048 encodings through degree ten, including zero,
against independent trial division using coefficient lists. They also
check randomized arithmetic identities, integer-convolution products,
long division, modular powers, reducible products and input errors.
The random seeds are fixed for repeatability.

MIT license. See LICENSE.
