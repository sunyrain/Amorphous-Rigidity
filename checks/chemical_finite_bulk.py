"""Finite identities behind 94A-C.  No finite example tests a limit law."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod
import unittest

import numpy as np


def parts(n):
    if n == 1:
        yield (0,)
    else:
        for head in parts(n-1):
            for last in range(max(head)+2):
                yield head+(last,)


MUTABLE = tuple(combinations(range(4), 2))
N = len(MUTABLE)
BOUNDARY = ((0, 4, 3), (1, 4, 1), (2, 4, 2), (3, 4, 2))
ALL = tuple(product((-1, 0, 1), repeat=N))


@lru_cache(None)
def fractions(y):
    edges = tuple((v, w, 3+z) for (v, w), z in zip(MUTABLE, y))

    def winner(n, rows):
        def key(q):
            cost = 6*(n-len(set(q)))+sum(w for i, j, w in rows if q[i] != q[j])
            return cost, len(set(q))
        return min(parts(n), key=key)
    a = winner(4, edges)
    b = winner(5, edges+BOUNDARY)
    return F(b.count(b[4])-1, 4), F(max(Counter(a).values()), 4)


class OrderedSamples(unittest.TestCase):
    def test_exact_counts_and_joint_monotonicity(self):
        """Compare all 1,957 ordered lists to iid, conditioned at each step."""
        prob = (F(1, 5), F(1, 2), F(3, 10))
        law = {y: prod(prob[q+1] for q in y) for y in ALL}
        self.assertEqual(sum(law.values()), 1)
        separated = False
        for m in range(N+1):
            recorded = [Counter() for _ in range(m+1)]
            for chosen in permutations(range(N), m):
                prev = (F(0), F(0))
                for j in range(m+1):
                    y = [0]*N
                    for k, v in enumerate(chosen):
                        y[v] = 1 if k < j else -1
                    y = tuple(y)
                    self.assertEqual(sum(y), 2*j-m)
                    recorded[j][y] += 1
                    now = fractions(y)
                    self.assertTrue(all(p <= q for p, q in zip(prev, now)))
                    separated |= now[0] >= F(3, 4) and now[1] <= F(1, 2)
                    prev = now
            for j, freq in enumerate(recorded):
                w = {y: p for y, p in law.items()
                     if y.count(1) == j and y.count(-1) == m-j}
                self.assertEqual(set(w), set(freq))
                self.assertEqual(set(freq.values()), {factorial(j)*factorial(m-j)})
                norm = sum(w.values())
                self.assertEqual({y: F(t, freq.total()) for y, t in freq.items()},
                                 {y: p/norm for y, p in w.items()})
        self.assertTrue(separated)

    def test_count_probability_at_rounding(self):
        # Fixed epsilon, the three probabilities stay away from 0.
        eps = F(7, 23)
        for n in (19, 46, 128, 201, 320, 731, 1024):
            m = round(n*eps)
            for j in range(round(m/3), round(2*m/3)+1, max(1, m//13)):
                mu = F(2*j-m, n)
                p = ((eps+mu)/2, 1-eps, (eps-mu)/2)
                cnt = (j, n-m, m-j)
                self.assertLessEqual(max(abs(n*q-z) for q, z in zip(p, cnt)), 1)
                w = factorial(n)*prod(q**r/factorial(r) for q, r in zip(p, cnt))
                self.assertTrue(F(1, 2) < n*w < 3)

    def test_seam_and_chemical_normalizations(self):
        for g, a in ((2, 4), (1500, 265), (200, 1)):
            for L in (7, 12, 48, 203):
                n = a*L**3
                m = 2*(n//8)
                j0 = (m-L**2+1)//2
                j1 = j0+L**2
                self.assertTrue(0 <= j0 < j1 <= m)
                mu = lambda j: F(2*j-m, n)
                x = lambda j: F(g*L**3, 5*g*L**3-(2*j-m))
                for j in (j0, j0+1, j1):
                    self.assertEqual(x(j), g/(5*g-a*mu(j)))
                    self.assertEqual(2+2*x(j),
                                     F(4*g*L**3+2*(4*g*L**3+m-2*j),
                                       5*g*L**3+m-2*j))
                self.assertEqual(n*(mu(j1)-mu(j0)), 2*L**2)
                self.assertEqual(L*(x(j1)-x(j0)), 2*x(j1)*x(j0)/g)


def det_int(a):
    """Elimination by exact minors with row pivoting."""
    a = [[int(z) for z in row] for row in a]
    scale = sign = 1
    n = len(a)
    for k in range(n-1):
        if not a[k][k]:
            pos = next((r for r in range(k+1, n) if a[r][k]), None)
            if pos is None:
                return 0
            a[k], a[pos] = a[pos], a[k]
            sign *= -1
        for i in range(k+1, n):
            for j in range(k+1, n):
                v = a[k][k]*a[i][j]-a[i][k]*a[k][j]
                a[i][j], rem = divmod(v, scale)
                assert rem == 0
            a[i][k] = 0
        scale = a[k][k]
    return sign*a[-1][-1]


class RealRows(unittest.TestCase):
    def test_angle_dot_product_and_integral_jacobian(self):
        # One full Ge star. Columns on O, A, B, C, D.
        x = np.array([[11, 14, 9], [13, 12, 10], [12, 17, 9],
                      [10, 14, 13], [8, 15, 7]])
        rng = np.random.default_rng(743)

        def measures(pos):
            a = pos[1:]-pos[0]
            r = np.linalg.norm(a, axis=1)
            ca = np.array([a[i]@a[j]/(r[i]*r[j]) for i, j in MUTABLE])
            real = np.r_[r, np.arccos(ca)]
            poly = np.r_[np.sum(a*a, axis=1)/2, [a[i]@a[j] for i, j in MUTABLE]]
            return real, poly
        a = x[1:]-x[0]
        r = np.linalg.norm(a, axis=1)
        transfer = np.zeros((10, 10))
        transfer[:4, :4] = np.diag(r)
        h = np.zeros((10, 5, 3), dtype=int)
        for i, v in enumerate(a):
            h[i, i+1] = v
            h[i, 0] = -v
        for k, (i, j) in enumerate(MUTABLE, 4):
            ca = a[i]@a[j]/(r[i]*r[j])
            transfer[k, i] = r[j]*ca
            transfer[k, j] = r[i]*ca
            transfer[k, k] = -r[i]*r[j]*np.sqrt(1-ca**2)
            h[k, i+1] = a[j]
            h[k, j+1] = a[i]
            h[k, 0] = -a[i]-a[j]
        h = h.reshape(10, -1)
        self.assertEqual(np.linalg.matrix_rank(transfer), 10)
        for _ in range(10):
            v = rng.normal(size=x.shape)
            d = 2.0**-16
            f0, g0 = measures(x-d*v)
            f1, g1 = measures(x+d*v)
            measured = h @ v.ravel()
            np.testing.assert_allclose((g1-g0)/(2*d), measured, atol=2e-8, rtol=0)
            np.testing.assert_allclose(transfer@((f1-f0)/(2*d)), measured,
                                       atol=2e-8, rtol=0)
        # The common rigid motions give rank <=9, a nonzero integer minor
        # witnesses rank >=9. Its absolute value cannot exceed the product.
        s = np.linalg.svd(h, compute_uv=False)
        self.assertEqual(np.sum(s > 1.e-10), 9)
        rows = h[:9]
        cols = [3, 6, 7, 9, 10, 11, 12, 13, 14]
        d = abs(det_int(rows[:, cols]))
        self.assertGreater(d, 0)
        self.assertLessEqual(d, np.prod(s[:9])+1.e-6)
        self.assertLessEqual(d/s[0]**8, s[8])

    def test_leading_total_degree_and_uniform_ball_logs(self):
        # R_1=1, R_2=sqrt(1-X_1^2), R_3=sqrt(1-X_1^2-X_2^2).
        # E[-log R_2] = 5/6 - log 2, E[-log R_3] = 1/3.
        x, w = np.polynomial.legendre.leggauss(160)
        log_r2 = -(w @ ((1-x*x)*np.log(1-x*x)))*3/8
        r = (1+x)/2
        log_r3 = -1.5*(w @ (r*r*np.log(r)))
        self.assertAlmostEqual(log_r2, 5/6-np.log(2), places=7)
        self.assertAlmostEqual(log_r3, 1/3, places=10)
        # A determinant of a matrix of linear forms is homogeneous.
        m = [[2, -1, 0, 1], [3, 1, 1, 2], [-2, 1, 1, 4], [0, 3, 0, 1]]
        self.assertNotEqual(det_int(m), 0)
        for scale in (-3, 0, 2):
            self.assertEqual(det_int(scale*np.array(m)), scale**4*det_int(m))


if __name__ == '__main__':
    unittest.main()
