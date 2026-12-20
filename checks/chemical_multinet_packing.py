"""Exact finite checks for CHEMICAL_MULTINET_PACKING.md. Run with Python 3."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import unittest


E = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
NORMALS = E[1:] + ((1, 1, 1),)


def difference(x, y):
    return tuple(a-b for a,b in zip(x, y))


def dot(x, y):
    return sum(a*b for a,b in zip(x, y))


def translate(x, t, u, s, v):
    return tuple(r+t*a+s*b for r,a,b in zip(x, u, v))


def atan_bounds(q, steps=12):
    """Alternating series for atan(1/q), starting from an even truncation."""
    assert steps % 2 == 0 and q > 1
    low = sum(Q((-1)**r, (2*r+1)*q**(2*r+1)) for r in range(steps))
    return low, low+Q(1, (2*steps+1)*q**(2*steps+1))


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a-4*d, 16*b-4*c  # Machin identity


def packing_per_ge(a, c):
    """Volume lower bound with pi factored out."""
    assert 0 < a <= c
    return 7*c**3/6 - 8*(2*c+a)*(c-a)**2/12


def face_volume_squared(b):
    return Q(27, 2)*(2*b)**6


class MultinetPacking(unittest.TestCase):
    def test_bounds(self):
        lo, hi = pi_bounds()
        self.assertTrue(Q("3.14159265358") < lo < hi < Q("3.14159265360"))
        v = packing_per_ge(Q("2.30"), Q("2.75"))
        upper2 = face_volume_squared(Q("2.44"))
        self.assertTrue(Q("426.99845")**2 < upper2 < Q("426.99855")**2)
        for g, mass, bmin in [(6, "437.4986", "2.45983"), (8, "583.3314", "2.70740")]:
            low, high = g*lo*v, g*hi*v
            self.assertTrue(Q(mass)-Q("0.00005") < low < high < Q(mass)+Q("0.00005"))
            self.assertGreater(low**2, upper2)
            self.assertGreater(low**2, face_volume_squared(Q(bmin)))
            self.assertLess(high**2, face_volume_squared(Q(bmin)+Q("0.00001")))

    def test_faces(self):
        faces = list(combinations(range(4), 3))
        edges = Counter(edge for f in faces for edge in combinations(f, 2))
        self.assertEqual(edges, Counter({edge: 2 for edge in combinations(range(4), 2)}))
        gs = [difference(E[i], E[j]) for i,j in edges]
        G = [[sum(v[i]*v[j] for v in gs) for j in range(3)] for i in range(3)]
        self.assertEqual(G, [[3, -1, -1], [-1, 3, -1], [-1, -1, 3]])
        (a,b,c),(d,e,f),(g,h,i) = G
        self.assertEqual(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g), 16)

    def test_cancellation(self):
        seen = set()
        for i,j,k in combinations(range(4), 3):
            u, v = difference(E[i], E[j]), difference(E[i], E[k])
            n, = [x for x in NORMALS if dot(x,u) == dot(x,v) == 0]
            seen.add(n)
            for u,v,j0 in ((u,v,j), (v,u,k)):
                for m in (1,2,3,11):
                    z = (7,-2,19)
                    lhs, rhs = Counter(), Counter()
                    for s,t in product(range(m), repeat=2):
                        w = translate(z,s,u,t,v)
                        self.assertEqual(dot(w,n), dot(z,n))
                        lhs[difference(w,E[i])] += 1
                        lhs[difference(w,E[j0])] -= 1
                    for t in range(m):
                        rhs[difference(translate(z,0,u,t,v), E[i])] += 1
                        rhs[difference(translate(z,m,u,t,v), E[i])] -= 1
                    self.assertFalse(any(lhs[p] != rhs[p] for p in set(lhs) | set(rhs)))
        self.assertEqual(seen, set(NORMALS))


if __name__ == "__main__":
    unittest.main()
