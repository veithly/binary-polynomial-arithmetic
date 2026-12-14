"""Exact arithmetic in GF(2)[X]. Bit i is the coefficient of X**i."""

__all__ = (
    "X", "degree", "add", "multiply", "square", "divmod_poly", "mod",
    "gcd", "pow_mod", "is_irreducible",
)

X = 0b10


def _check(value: int, name: str) -> None:
    if type(value) is not int:
        raise TypeError(f"{name} must be a plain int")
    if value < 0:
        raise ValueError(f"{name} must be nonnegative")


def degree(f: int) -> int:
    """Return the degree, using -1 for the zero polynomial."""
    _check(f, "f")
    return f.bit_length() - 1


def add(a: int, b: int) -> int:
    """Add or subtract two polynomials."""
    _check(a, "a")
    _check(b, "b")
    return a ^ b


def multiply(a: int, b: int) -> int:
    """Carryless product, one shifted XOR per set bit of the sparser input."""
    _check(a, "a")
    _check(b, "b")
    if a.bit_count() < b.bit_count():
        a, b = b, a
    result = 0
    while b:
        lowest = b & -b
        result ^= a << (lowest.bit_length() - 1)
        b ^= lowest
    return result


def square(f: int) -> int:
    """Square by doubling exponents: cross terms cancel in characteristic two."""
    _check(f, "f")
    result = 0
    while f:
        lowest = f & -f
        result |= 1 << (2 * (lowest.bit_length() - 1))
        f ^= lowest
    return result


def divmod_poly(a: int, b: int) -> tuple[int, int]:
    """Return quotient and remainder in GF(2)[X]; b must be nonzero."""
    _check(a, "a")
    _check(b, "b")
    if not b:
        raise ZeroDivisionError("zero polynomial divisor")
    quotient = 0
    width = b.bit_length()
    while (shift := a.bit_length() - width) >= 0:
        quotient |= 1 << shift
        a ^= b << shift
    return quotient, a


def mod(f: int, modulus: int) -> int:
    """Return the canonical remainder modulo a nonzero polynomial."""
    return divmod_poly(f, modulus)[1]


def gcd(a: int, b: int) -> int:
    """Monic greatest common divisor, with gcd(0, 0) defined as 0."""
    _check(a, "a")
    _check(b, "b")
    while b:
        a, b = b, mod(a, b)
    return a


def pow_mod(base: int, exponent: int, modulus: int) -> int:
    """Raise base to a nonnegative integer power modulo a nonzero polynomial."""
    _check(exponent, "exponent")
    base = mod(base, modulus)
    result = mod(1, modulus)
    while exponent:
        if exponent & 1:
            result = mod(multiply(result, base), modulus)
        exponent >>= 1
        if exponent:
            base = mod(square(base), modulus)
    return result


def _checkpoints(n: int) -> set[int]:
    """Return n/p for each distinct prime p dividing n, for n >= 2."""
    remaining = n
    result = set()
    p = 2
    while p * p <= remaining:
        if remaining % p == 0:
            result.add(n // p)
            while remaining % p == 0:
                remaining //= p
        p = 3 if p == 2 else p + 2
    if remaining > 1:
        result.add(n // remaining)
    return result


def is_irreducible(f: int) -> bool:
    """Exact Rabin test, including both linear polynomials as irreducible."""
    n = degree(f)
    if n <= 1:
        return n == 1
    if not (f & 1) or f.bit_count() % 2 == 0:
        return False  # Root at 0 or 1.
    checkpoints = _checkpoints(n)
    power = X
    for i in range(1, n + 1):
        power = mod(square(power), f)  # X**(2**i) modulo f
        if i in checkpoints and gcd(power ^ X, f) != 1:
            return False
    return power == X
