"""Logarithmic unit-orbit reduction with exact integer arithmetic.

>>> domain = PellSector(2, 3, 2)
>>> domain.reduce((7, 4))
((5, -2), 1)
>>> domain.reduce((2, 1))  # the tie belongs to the negative wall
((2, -1), 1)
>>> domain.rebuild((2, -1), 1)
(2, 1)
"""
from dataclasses import dataclass
from math import isqrt

Pair = tuple[int, int]


def _ints(*values: int) -> None:
    if any(type(x) is not int for x in values):
        raise TypeError("coordinates and exponents must be plain integers")


@dataclass(frozen=True)
class PellSector:
    """Reduce by powers of the supplied unit, not all units of the order."""

    d: int
    u: int
    v: int

    def __post_init__(self) -> None:
        _ints(self.d, self.u, self.v)
        if self.d <= 1 or isqrt(self.d)**2 == self.d:
            raise ValueError("d must be nonsquare and greater than one")
        if self.u <= 1 or self.v <= 0 or self.u**2 - self.d*self.v**2 != 1:
            raise ValueError("a positive norm-one unit greater than one is required")

    def norm(self, z: Pair) -> int:
        a, b = z
        _ints(a, b)
        return a*a - self.d*b*b

    def _valid(self, z: Pair) -> None:
        if self.norm(z) <= 0 or z[0] <= 0:
            raise ValueError("both real embeddings must be strictly positive")

    def _mul(self, z: Pair, w: Pair) -> Pair:
        a, b = z
        c, e = w
        return a*c + self.d*b*e, a*e + b*c

    def canonical(self, z: Pair) -> bool:
        """True iff z is totally positive and lies in the half-open sector."""
        a, b = z
        return (self.norm(z) > 0 and a > 0 and
                -self.v*a <= (self.u+1)*b < self.v*a)

    def rebuild(self, representative: Pair, exponent: int) -> Pair:
        """Multiply any totally positive point by an integral unit power."""
        self._valid(representative)
        _ints(exponent)
        a,b = representative
        z = a,b
        unit = (self.u, self.v if exponent >= 0 else -self.v)
        k = abs(exponent)
        while k:
            if k & 1:
                z = self._mul(z, unit)
            k >>= 1
            if k:
                unit = self._mul(unit, unit)
        return z

    def reduce(self, z: Pair) -> tuple[Pair, int]:
        """Return (canonical representative, exponent) for an input pair.

        Uses O(log(2+abs(exponent))) quadratic-ring multiplications; size of
        the intermediate integers matters separately.
        """
        self._valid(z)
        a,b = z
        w = a,b
        if self.canonical(w):
            return w, 0
        sign = 1 if (self.u+1)*b >= self.v*a else -1
        unit = (self.u, -sign*self.v)

        def outside(p: Pair) -> bool:
            x,y = p
            if sign > 0:
                return (self.u+1)*y >= self.v*x
            return (self.u+1)*y < -self.v*x

        powers = [unit]
        while outside(self._mul(w, powers[-1])):
            powers.append(self._mul(powers[-1], powers[-1]))
        k = 0
        for i in range(len(powers)-2, -1, -1):
            trial = self._mul(w, powers[i])
            if outside(trial):
                w = trial
                k += 1<<i
        result = self._mul(w, unit)
        return result, sign*(k+1)
