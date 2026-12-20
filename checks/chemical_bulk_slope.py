"""Exact finite checks for research/CHEMICAL_BULK_SLOPE.md.

Two copies of a graphic matroid suffice for finite derivative tests.
They carry no claim about the infinite-volume threshold.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, prod
import unittest


def partitions(n):
    if n == 1:
        yield (0,)
        return
    for q in partitions(n-1):
        for k in range(max(q)+2):
            yield q+(k,)


EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2))
PARTS = tuple(partitions(5))
N = len(EDGES)
CODES = tuple(product(range(3), repeat=N))


@lru_cache(None)
def state(code, wired):
    """Code 0,1,2 designates Y=-1,0,1 and 0,1,2 copies."""
    values = []
    for q in PARTS:
        if wired and q[0] != q[4]:
            continue
        k = len(set(q))
        r = 2*((4 if wired else 5)-k)
        r += sum(c for (i, j), c in zip(EDGES, code) if q[i] != q[j])
        values.append((r, k, q))
    r, _, q = min(values)
    return sum(code)-r, q


def expectation(p, m):
    # Aggregate by counts, then evaluate the finite bivariate polynomial.
    return tuple(sum(v*m**i*p**j*(1-p-m)**(N-i-j)
                     for (i, j), v in tab.items()) for tab in tables())


@lru_cache(None)
def tables():
    out = ({}, {})
    for code in CODES:
        k = (code.count(0), code.count(2))
        for w in range(2):
            out[w][k] = out[w].get(k, 0)+state(code, w)[0]
    return out


def derivative(eps, mu, dx, dy):
    """Independent degree-N interpolation by the Newton forward formula."""
    h = F(1, 101)
    values = []
    for k in range(N+1):
        x, y = eps+dx*k*h, mu+dy*k*h
        values.append(expectation((x+y)/2, (x-y)/2))
    ans = [0, 0]
    for k in range(1, N+1):
        values = [tuple(b-a for a, b in zip(v, w))
                  for v, w in zip(values, values[1:])]
        for w in range(2):
            ans[w] += (-1)**(k-1)*values[0][w]/(h*k)
    return tuple(ans)


def forced(p, m):
    probs = (m, 1-p-m, p)
    result = [[0, 0] for _ in range(3)]
    for e, (x, y) in enumerate(EDGES):
        for others in product(range(3), repeat=N-1):
            prob = prod(probs[k] for k in others)
            for j in range(2):
                code = others[:e]+(j,)+others[e:]
                _, qf = state(code, 0)
                _, qw = state(code, 1)
                lock_f, lock_w = qf[x] == qf[y], qw[x] == qw[y]
                assert not lock_f or lock_w
                result[0][j] += prob*lock_f
                result[1][j] += prob*lock_w
                result[2][j] += prob*(lock_w and not lock_f)
    return result


def compositions(n):
    if n == 0:
        yield ()
        return
    for j in range(1, n+1):
        for tail in compositions(n-j):
            yield (j,)+tail


class Slope(unittest.TestCase):
    def test_derivatives(self):
        # Derivative by interpolation vs label increments, including zero atoms.
        for p, m in [(F(1, 7), F(2, 5)), (F(2, 5), F(1, 7)),
                     (F(0), F(1, 3)), (F(1, 5), F(0)), (F(0), F(0))]:
            f, w, (gm, g0) = forced(p, m)
            eps, mu = p+m, p-m
            de = derivative(eps, mu, 1, 0)
            du = derivative(eps, mu, 0, 1)
            for i, (fm, f0) in enumerate((f, w)):
                self.assertEqual(de[i], (f0-fm)/2)
                self.assertEqual(du[i], (f0+fm)/2)
            self.assertEqual(de[1]-de[0], (g0-gm)/2)
            self.assertEqual(du[1]-du[0], (g0+gm)/2)
            if gm*g0:
                slope = (gm-g0)/(gm+g0)
                self.assertEqual(derivative(eps, mu, 1, slope)[0],
                                 derivative(eps, mu, 1, slope)[1])
                self.assertEqual((1+slope)/(1-slope), gm/g0)
                self.assertLess(abs(slope), 1)

    def test_complex_likelihood_identity(self):
        # Rational arithmetic on real and imaginary parts separately.
        for r in (F(1, 64), F(1, 128)):
            for p in ((r, 1-2*r, r), (2*r, 1-5*r, 3*r)):
                delta = ((r, 2*r), (-3*r, -r), (2*r, -r))
                self.assertEqual(tuple(map(sum, zip(*delta))), (0, 0))
                left = sum(((t+a)**2+b*b)/t for t, (a, b) in zip(p, delta))
                right = 1+sum((a*a+b*b)/t for t, (a, b) in zip(p, delta))
                self.assertEqual(left, right)
                self.assertLessEqual(left, 1+20*r)

    def test_factorial_products(self):
        for n in range(1, 14):
            for parts in compositions(n):
                self.assertLessEqual(factorial(len(parts))*prod(map(factorial, parts)),
                                     factorial(n))

    def test_motif_arithmetic(self):
        for a, g, r, count, jump in ((4, 2, 25, 6552, 81900),
                                     (265, 1500, 255, 8666, 1104915),
                                     (1, 200, 54445, 18, 490005)):
            self.assertEqual(F(r*count, 2), jump)
            dxdu = F(a, 25*g)
            self.assertEqual(dxdu*F(jump, a), F(count*r, 50*g))


if __name__ == "__main__":
    unittest.main()
