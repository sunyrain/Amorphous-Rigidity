"""Finite algebraic checks for CHEMICAL_ALL_ONSET_PHYSICAL.md."""
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, e, log
import unittest


def pi(eps, x):
    return ((eps-x)/2, 1-eps, (eps+x)/2)


def trit_step(eps, x, y):
    p, q, r = pi(eps, x)
    h = (y-x)/2
    delta = min(h, q)/2
    return (((p-h)/p, delta/p, (h-delta)/p),
            (0, (q-delta)/q, delta/q), (0, 0, 1))


def reach(n, edges, starts):
    seen = set(starts)
    for _ in range(n):
        for a, b in edges:
            if a in seen:
                seen.add(b)
            if b in seen:
                seen.add(a)
    return seen


def face_count(n, subset):
    result = 0
    for p in subset:
        for i in range(3):
            for d in (-1, 1):
                q = p[:i] + (p[i]+d,) + p[i+1:]
                if 0 <= q[i] < n and q not in subset:
                    result += 1
    return result


class OnsetReview(unittest.TestCase):
    def test_trit_kernel_and_independent_hits(self):
        for eps in (F(1, 1000), F(7, 19), F(1, 2), F(999, 1000)):
            for a, b in combinations(range(-9, 10), 2):
                x, y = eps*a/10, eps*b/10
                transition = trit_step(eps, x, y)
                low = pi(eps, x)
                for j in range(3):
                    self.assertEqual(sum(low[i]*transition[i][j] for i in range(3)),
                                     pi(eps, y)[j])
                minimum = min(row[2] for row in transition)
                self.assertGreater(minimum, 0)
                p = minimum/12
                for i, row in enumerate(transition):
                    self.assertEqual(sum(row), 1)
                    self.assertEqual(sum(row[:i]), 0)
                    for multiplicity in (0, 1, 3, 11):
                        act = 1-(1-p)**multiplicity
                        residual = (row[2]-act)/(1-act)
                        self.assertTrue(0 <= residual <= 1)
                        self.assertEqual(act+(1-act)*residual, row[2])

    def test_potential(self):
        self.assertGreater(1-exp(-1)-2*(e-1)/63, .5)
        for p in (F(1, 100), F(1, 2), F(7, 8), F(1)):
            weight = p**3/64
            for D in range(12):
                for b in range(D+1):
                    q = p**(2*(D-b)+1)
                    self.assertGreaterEqual(q*weight**b, p*weight**D)
                    self.assertEqual((weight/p**2)/(1-weight/p**2)/p,
                                     1/(64-p))

    def test_relative_isoperimetry(self):
        for n, sizes in ((2, range(1, 5)), (3, (1, 2, 3, 4))):
            cube = list(product(range(n), repeat=3))
            for r in sizes:
                for cells in combinations(cube, r):
                    u = set(cells)
                    projections = [len({p[:i]+p[i+1:] for p in u}) for i in range(3)]
                    self.assertGreaterEqual(projections[0]*projections[1]*projections[2], r*r)
                    self.assertGreaterEqual(face_count(n, u), (1-2**(-1/3))*r**(2/3))

    def test_contracted_source_preserves_existence(self):
        # Two nontrivial free labels, one root set. A path after
        # contraction must lift to a path from *some* source member
        # reaching *some* terminal. The extra endpoint identifications
        # are not allowed on the original graph.
        n = 7
        free = [(0, 1), (3, 4)]
        candidates = [(0, 2), (1, 5), (2, 3), (4, 6), (2, 6),
                      (0, 5), (3, 5), (1, 2), (0, 2)]
        starts, roots = {0, 3}, {5, 6}
        label = (0, 0, 2, 0, 0, 5, 5)
        for mask in range(1 << len(candidates)):
            active = [edge for i, edge in enumerate(candidates) if mask & (1 << i)]
            quotient = [(label[i], label[j]) for i, j in active]
            actual = reach(n, free+active, starts)
            self.assertEqual(5 in reach(n, quotient, {0}), bool(roots & actual))

    def test_crossing_count(self):
        for nu in (2, 180, 1306):
            for eta in (F(1, 100), F(1, 10000)):
                zeta = eta/(7*nu)
                self.assertLess(6*zeta*nu, eta)
                self.assertGreater(1-2*zeta-2*zeta**2, 4*zeta)
                self.assertGreaterEqual((1-4*zeta)*(1-2*zeta), 1-6*zeta)
                self.assertGreater(1-zeta, 2*zeta)
        for ell in (1, 2, 7, 31):
            b = 3*ell+4
            delta = F(1, b+2)
            self.assertEqual(2-delta*(b+2), 1)

    def test_nested_density(self):
        for n in range(10, 100000):
            m = (6*n+4)//5
            self.assertGreater(9*(n**3+m**3), 12*m**3)

    def test_chemical_breaks(self):
        for units, germanium, variables in ((2, 2, 4), (1306, 1500, 265), (180, 200, 1)):
            self.assertLessEqual(units, germanium)
            x = lambda t: F(germanium, 5*germanium-variables*t)
            self.assertEqual(x(0), F(1, 5))
            self.assertTrue(x(-1) < x(0) < x(1))
            self.assertEqual(2+2*x(0), F(12, 5))


if __name__ == "__main__":
    unittest.main()
