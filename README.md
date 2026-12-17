# Pell sector

Canonicalize integer pairs under powers of a chosen positive Pell unit. Pure Python 3.10+, no dependencies or floating point.

```python
from pell_sector import PellSector

s = PellSector(2, 3, 2)          # 3 + 2√2
z, k = s.reduce((7, 4))         # ((5, -2), 1)
assert s.canonical(z)
assert s.rebuild(z, k) == (7, 4)
assert s.norm(z) == 17
```

For nonsquare integer D > 1, choose u > 1, v > 0 with u² − Dv² = 1. The input (a,b) encodes a + b√D and must have a > 0, a² > Db². Its representative lies in **−va ≤ (u+1)b < va**. The negative wall is included and the positive wall is excluded. A nonfundamental unit reduces only by the subgroup it generates.

The ratio of the two positive real embeddings increases by the constant (u+v√D)² on each forward step. The half-open sector is exactly the interval [1/(u+v√D), u+v√D) for that ratio. This gives existence, uniqueness and a monotone predicate for binary lifting. The implementation uses O(log(2+|k|)) quadratic-ring multiplications; integer lengths and associated costs still grow with the input and exponent.

Run `python -m unittest -v` and `python -m doctest pell_sector.py`. Tests compare with a direct reference loop over six choices of unit, probe both boundaries, and round-trip shifts up to ±10,000.

MIT.
