"""Independent coefficient arithmetic, exhaustive factor tests, and identities."""

from math import comb
from random import Random
import unittest

import gf2poly as poly


def coeffs(f):
    """Coefficients from constant term up; use [] for zero."""
    return [int(digit) for digit in reversed(bin(f)[2:])] if f else []


def pack(values):
    return sum((v % 2) * 2**i for i, v in enumerate(values))


def ref_product(a, b):
    """Ordinary integer convolution, then reduce coefficients modulo 2."""
    left, right = coeffs(a), coeffs(b)
    result = [0] * (len(left) + len(right))
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] += x * y
    return pack(result)


def ref_divmod(a, b):
    """Polynomial long division of coefficient lists; no packed arithmetic."""
    rem, divisor = coeffs(a), coeffs(b)
    if not divisor:
        raise ZeroDivisionError
    quotient = [0] * max(0, len(rem) - len(divisor) + 1)
    while len(rem) >= len(divisor):
        offset = len(rem) - len(divisor)
        quotient[offset] = 1
        for i, c in enumerate(divisor):
            rem[offset + i] = (rem[offset + i] - c) % 2
        while rem and rem[-1] == 0:
            rem.pop()
    return pack(quotient), pack(rem)


def trial_irreducible(f):
    n = len(coeffs(f)) - 1
    if n < 1:
        return False
    # Every nontrivial factorization has a factor of degree <= n // 2.
    for divisor in range(2, 2 ** (n // 2 + 1)):
        if ref_divmod(f, divisor)[1] == 0:
            return False
    return True


class ArithmeticTests(unittest.TestCase):
    def test_zero_units_and_linears(self):
        self.assertEqual(poly.X, 2)
        self.assertEqual(poly.degree(0), -1)
        self.assertEqual(poly.degree(1), 0)
        self.assertEqual(poly.add(5, 5), 0)
        self.assertEqual(poly.multiply(0, 7), 0)
        self.assertEqual(poly.square(0), 0)
        self.assertEqual(poly.gcd(0, 0), 0)
        self.assertEqual(poly.gcd(0, 9), 9)
        self.assertEqual(poly.divmod_poly(7, 1), (7, 0))
        self.assertEqual(poly.divmod_poly(2, 7), (0, 2))
        self.assertEqual(poly.pow_mod(0, 0, 7), 1)
        self.assertEqual(poly.pow_mod(0, 0, 1), 0)
        self.assertEqual(poly.pow_mod(3, 47, 1), 0)
        self.assertEqual([poly.is_irreducible(f) for f in range(4)],
                         [False, False, True, True])

    def test_reference_arithmetic(self):
        rng = Random(101)
        for _ in range(500):
            a = rng.getrandbits(rng.randrange(130))
            b = rng.getrandbits(rng.randrange(1, 130)) or 1
            self.assertEqual(poly.multiply(a, b), ref_product(a, b))
            self.assertEqual(poly.square(a), ref_product(a, a))
            self.assertEqual(poly.divmod_poly(a, b), ref_divmod(a, b))
            self.assertEqual(poly.mod(a, b), ref_divmod(a, b)[1])

    def test_gcd_by_common_divisors(self):
        divisors = [set(d for d in range(1, 64) if not ref_divmod(f, d)[1])
                    for f in range(64)]
        for a in range(64):
            for b in range(64):
                if a or b:
                    # Proper divisors have lower degree, hence smaller encoding.
                    expected = max(divisors[a] & divisors[b])
                    self.assertEqual(poly.gcd(a, b), expected)

    def test_random_identities(self):
        rng = Random(202)
        for _ in range(300):
            a, b, c = (rng.getrandbits(rng.randrange(513)) for _ in range(3))
            self.assertEqual(poly.add(a, b), poly.add(b, a))
            self.assertEqual(poly.add(poly.add(a, b), b), a)
            self.assertEqual(poly.multiply(a, poly.add(b, c)),
                             poly.multiply(a, b) ^ poly.multiply(a, c))
            self.assertEqual(poly.multiply(poly.multiply(a, b), c),
                             poly.multiply(a, poly.multiply(b, c)))
            self.assertEqual(poly.square(a ^ b), poly.square(a) ^ poly.square(b))
            d = b or 1
            q, r = poly.divmod_poly(a, d)
            self.assertEqual(poly.multiply(q, d) ^ r, a)
            self.assertLess(poly.degree(r), poly.degree(d))
            self.assertEqual(poly.gcd(a, d), poly.gcd(d, r))
            self.assertEqual(poly.gcd(poly.multiply(a, c), poly.multiply(d, c)),
                             poly.multiply(poly.gcd(a, d), c))

    def test_modular_power_against_repeated_products(self):
        rng = Random(303)
        for _ in range(200):
            base, exponent, modulus = rng.randrange(512), rng.randrange(24), rng.randrange(1, 512)
            expected = ref_divmod(1, modulus)[1]
            for _ in range(exponent):
                expected = ref_divmod(ref_product(expected, base), modulus)[1]
            self.assertEqual(poly.pow_mod(base, exponent, modulus), expected)
        # Binomial coefficients give a separate exact oracle without reduction.
        for power in range(30):
            expected = pack(comb(power, k) for k in range(power + 1))
            self.assertEqual(poly.pow_mod(3, power, 1 << 32), expected)

    def test_sparse_large_width(self):
        f = (1 << 10000) | (1 << 200) | 1
        self.assertEqual(poly.degree(f), 10000)
        self.assertEqual(poly.square(f), (1 << 20000) | (1 << 400) | 1)
        self.assertEqual(poly.divmod_poly(poly.multiply(f, 7), f), (7, 0))

    def test_errors_in_every_argument(self):
        class DerivedInt(int):
            pass
        functions = [(poly.degree, 1), (poly.add, 2), (poly.multiply, 2),
                     (poly.square, 1), (poly.divmod_poly, 2), (poly.mod, 2),
                     (poly.gcd, 2), (poly.pow_mod, 3), (poly.is_irreducible, 1)]
        for function, arity in functions:
            for i in range(arity):
                for value in (True, False, 1.0, None, "2", DerivedInt(1), -1):
                    args = [1] * arity
                    args[i] = value
                    expected = ValueError if value == -1 else TypeError
                    with self.subTest(function=function.__name__, i=i, value=value):
                        with self.assertRaises(expected):
                            function(*args)
        for function, args in [(poly.divmod_poly, (1, 0)), (poly.mod, (0, 0)),
                               (poly.pow_mod, (1, 0, 0)), (poly.pow_mod, (1, 4, 0))]:
            with self.assertRaises(ZeroDivisionError):
                function(*args)


class IrreducibilityTests(unittest.TestCase):
    def test_exhaustive_through_degree_ten(self):
        counts = [0] * 11
        for f in range(2**11):
            actual = poly.is_irreducible(f)
            self.assertIs(actual, trial_irreducible(f), f"f={f:b}")
            if actual:
                counts[len(coeffs(f)) - 1] += 1
        self.assertEqual(counts, [0, 2, 1, 2, 3, 6, 9, 18, 30, 56, 99])

    def test_both_rabin_conditions_matter(self):
        # Two irreducible cubics: final Frobenius equality alone passes.
        f = ref_product(0b1011, 0b1101)
        self.assertEqual(poly.pow_mod(poly.X, 2**6, f), poly.X)
        self.assertFalse(poly.is_irreducible(f))
        # Coprime degrees 2 and 3: the sole degree-5 checkpoint alone passes.
        g = ref_product(0b111, 0b1011)
        self.assertEqual(poly.gcd(0b110, g), 1)
        self.assertFalse(poly.is_irreducible(g))
        self.assertFalse(poly.is_irreducible(ref_product(0b1011, 0b1011)))

    def test_examples_and_composite_degrees(self):
        self.assertTrue(poly.is_irreducible(0b11111))  # Not primitive.
        self.assertEqual(poly.pow_mod(poly.X, 5, 0b11111), 1)
        for f in (0x11B, 0x1100B, (1 << 128) | 0x87):
            self.assertTrue(poly.is_irreducible(f))
        rng = Random(404)
        for _ in range(200):
            a, b = rng.randrange(2, 2**33), rng.randrange(2, 2**33)
            self.assertFalse(poly.is_irreducible(ref_product(a, b)))


if __name__ == "__main__":
    unittest.main()
