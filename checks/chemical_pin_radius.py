"""Deterministic checks for CHEMICAL_PIN_RADIUS.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from heapq import heappop, heappush
import unittest


def min_traversal(mask, n):
    """Min good-vertex count on a top-bottom Moore-neighbor crossing."""
    dist = [n*n+1]*(n*n)
    q = []
    for x in range(n):
        dist[x] = (mask >> x) & 1
        heappush(q, (dist[x], x))
    while q:
        cost, i = heappop(q)
        if cost != dist[i]:
            continue
        y, x = divmod(i, n)
        if y == n-1:
            return cost
        for a, b in product((-1, 0, 1), repeat=2):
            if 0 <= x+a < n and 0 <= y+b < n:
                j = i+b*n+a
                d = cost + ((mask >> j) & 1)
                if d < dist[j]:
                    dist[j] = d
                    heappush(q, (d, j))


def crosses(mask, n):
    """Can a good-site nearest-neighbor path go from left to right?"""
    active = [i for i in range(0, n*n, n) if mask & (1 << i)]
    seen = set(active)
    for i in active:
        y, x = divmod(i, n)
        if x == n-1:
            return True
        for a, b in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            j = i + n*b+a
            if (0 <= x+a < n and 0 <= y+b < n and j not in seen
                    and (mask >> j) & 1):
                seen.add(j)
                active.append(j)
    return False


def min_deletion(mask, n):
    available, best = mask, n
    while available:
        cost = bin(mask ^ available).count('1')
        if cost < best and not crosses(available, n):
            best = cost
        available = (available-1) & mask
    return min(best, bin(mask).count('1'))


class RadiusTests(unittest.TestCase):
    def test_planar_duality(self):
        for n in range(1, 4):
            for mask in range(1 << (n*n)):
                self.assertEqual(min_traversal(mask, n), min_deletion(mask, n))

    def test_adjacent_doubling(self):
        # A finite list of unlocking radii, allowing zero for a point
        # which stays locked forever. Counts only, so the common
        # normalization does not enter the comparison.
        for values in product((0, 1, 4, 7, 11, 16, 18, 93), repeat=3):
            for r in range(1, 20):
                total = sum(r < x <= 53 for x in values)
                scales = [2**i for i in range(6) if (2**i)*2 >= r]
                diff = [sum(s < x <= 2*s for x in values) for s in scales]
                self.assertLessEqual(total, sum(diff))
                self.assertLessEqual(r*total, 2*sum(min(s, 20)*d
                                                      for s, d in zip(scales, diff)))

    def test_recursion(self):
        for i in range(200):
            # Absorb C_A into the normalizing constants and take the
            # ratio (i+2)/(i+1) <= 2 explicitly.
            c = F(1, 2**14)
            p = c/(i+1)**12
            u = c/(4*(i+2)**18)
            self.assertLess((i+1)**8*p*p + (i+1)**6*u, c/(i+2)**12)
        for a in (256, 1000, 200000):
            for v in (F(3, 4), F(4, 5), F(9, 10), F(1)):
                self.assertGreater((a-100)*v, v*(a-128)+1)

    def test_exponents(self):
        for ell in (F(1), F(4, 3), F(2), F(5), F(100)):
            beta = 2/(3*ell-1)
            self.assertEqual(2 + beta*(1-3*ell), 0)
            for gamma in map(lambda n: F(n, 100), range(1, 100)):
                self.assertEqual(gamma > 1-beta,
                                 ell < 1+2*gamma/(3*(1-gamma)))


    def test_shell_arithmetic(self):
        for ell in (F(7, 3), F(5, 2), F(8), F(100)):
            for delta in (F(1, 100), F(1, 10), F(1, 2)):
                self.assertLessEqual(F(10, 13)*(3*ell+2+delta), 3*ell+delta)
                self.assertLess(2-F(20, 13)-F(3, 5), 0)
                sigma = F(0)
                limit = 2/(3*ell+delta)
                for _ in range(24):
                    exponent = (1+sigma)/(3*ell+2+delta)
                    updated = 2*exponent
                    self.assertEqual(2-updated, 1-sigma+(3*ell+delta)*exponent)
                    self.assertLess(exponent*ell, 1)
                    self.assertTrue(sigma < updated < limit)
                    sigma = updated

    def test_improvement_above_two_thirds(self):
        for g in (F(667, 1000), F(7, 10), F(9, 10), F(99, 100)):
            for ell in (F(7, 3), F(10), F(10000)):
                initial = 3*(1-g)*ell+g
                denominator = 1 + F(2, 3)/ell
                self.assertLess(max(1, initial/denominator), ell)
                self.assertEqual(ell*denominator-initial, (3*g-2)*(ell-F(1, 3)))
            self.assertLess(1-g, 2/(3*F(7, 3)-1))

    def test_occupancy_subsequence_exponents(self):
        for ell in (F(5, 4), F(2), F(7, 3), F(17, 5), F(22)):
            for d in (F(0), F(1, 4), F(1), F(2)):
                beta = 2 + 2*d/(ell-1) + F(1, 100)
                delta = (ell-1)/500
                a = 3*(ell+delta) + beta - 2 + 2*d + delta
                # R/n grows, H^3 K^d/R vanishes, the level-square
                # exponent improves, and the PR20 ratio loses delta.
                self.assertLess(1+beta, a)
                self.assertLess(3*(ell+delta)+d, a)
                self.assertLess(a/(1+beta), ell)
                self.assertEqual(1+beta+3*(ell+delta)+2*d-3-a, -delta)
                upper = min(F(3, 2)*(ell-1)+d, 2 + 2*d/(ell-1))
                if upper > 1+d/2:
                    self.assertLessEqual((2*upper-2-d)**2, d*d + 8*d + 4)

    def test_low_density_to_void(self):
        for k in range(1, 5000):
            self.assertLess((2*k+1)**3, 50*k**3)
            self.assertGreaterEqual(k-k//2, F(k, 2))

    def test_shell_class_counting(self):
        # A class contains >= one path segment of length k before
        # leaving the tile. At most one class may have a majority.
        for k in (1, 2, 3):
            for masses in product(range(k, k+5), repeat=4):
                mixed_pairs = sum(a*b for i, a in enumerate(masses)
                                  for b in masses[i+1:])
                self.assertGreaterEqual(4*mixed_pairs, 3*k*sum(masses))
                self.assertGreaterEqual(mixed_pairs, 3*k*k)


if __name__ == "__main__":
    unittest.main()
