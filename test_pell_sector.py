from random import Random
import unittest
from pell_sector import PellSector

DOMAINS = ((2,3,2), (3,2,1), (5,9,4), (6,5,2), (7,8,3), (2,17,12))


def reference(d,u,v,a,b):
    n = 0
    while (u+1)*b >= v*a:
        a,b = u*a-d*v*b, u*b-v*a
        n += 1
    while (u+1)*b < -v*a:
        a,b = u*a+d*v*b, u*b+v*a
        n -= 1
    return (a,b), n


class Tests(unittest.TestCase):
    def test_small_grid(self):
        for d,u,v in DOMAINS:
            s = PellSector(d,u,v)
            for a in range(1,81):
                for b in range(-a+1,a):
                    if a*a<=d*b*b:
                        continue
                    z,n = s.reduce((a,b))
                    self.assertEqual((z,n), reference(d,u,v,a,b))
                    self.assertTrue(s.canonical(z))
                    self.assertEqual(s.rebuild(z,n), (a,b))

    def test_both_walls(self):
        for d,u,v in DOMAINS:
            s = PellSector(d,u,v)
            left, right = (u+1,-v), (u+1,v)
            self.assertEqual(s.reduce(left), (left,0))
            self.assertEqual(s.reduce(right), (left,1))

    def test_signed_large_orbits(self):
        rng = Random(2335)
        for d,u,v in DOMAINS:
            s = PellSector(d,u,v)
            for _ in range(120):
                z = rng.randrange(1,10000), 0
                k = rng.randrange(-800,801)
                point = s.rebuild(z,k)
                self.assertEqual(s.norm(z), s.norm(point))
                self.assertEqual(s.reduce(point),(z,k))

    def test_huge_exponent(self):
        s = PellSector(2,3,2)
        for k in (10000,-10000):
            z = s.rebuild((13,3),k)
            self.assertEqual(s.reduce(z),((13,3),k))

    def test_nonfundamental_subgroup(self):
        s = PellSector(2,17,12)
        self.assertEqual(s.reduce((3,2)),((3,-2),1))
        self.assertEqual(PellSector(2,3,2).reduce((3,2)),((1,0),1))

    def test_invalid(self):
        for args in [(1,1,0), (4,1,0), (2,1,0), (3,2,-1), (2,2,1)]:
            with self.assertRaises(ValueError):
                PellSector(*args)
        s = PellSector(2,3,2)
        for z in [(0,0), (1,1), (-4,1)]:
            self.assertFalse(s.canonical(z))
            with self.assertRaises(ValueError):
                s.reduce(z)
        for z in [(1.0,1), (True,0)]:
            with self.assertRaises(TypeError):
                s.reduce(z)
        with self.assertRaises(TypeError):
            s.rebuild((1,0),False)


if __name__ == '__main__':
    unittest.main()
