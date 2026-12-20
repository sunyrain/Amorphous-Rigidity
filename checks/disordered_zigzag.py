"""Local checks for the displacement and rescaled spectra, Theorem 100.

No finite sample is used as a test for the absence of Bragg points.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import sqrt
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import zigzag_shear as z


def dot(a, b):
    return np.einsum('i,i->', a, b)


def cones(x, y, r, n):
    h = r-np.linalg.norm(x-y, axis=1)
    s, t = np.argsort(h)[-2:]
    return (h[t]-h[s])*n[t]


def reference_rate(h, k):
    p, q = z.geometry(h)
    q = z.mul(k, q)
    m = z.forms(p, q)
    _, c = z.minors(m, 0)
    plus, minus = (z.minors(m, l)[1] for l in (1, -1))
    b = (plus-minus)/2
    a = (plus+minus)/2-c
    d = z.span(p, q)
    volume = 64*d[0]*d[1]*d[2]
    total = float(16*z.minors(m, 1)[0]/(plus*volume))
    A, B, C = map(float, (a+b+c, b+2*c, c))
    slow = 2*C/(B+sqrt(B*B-4*A*C))
    fast = B/A-slow
    first = total*(.4-slow)/(fast-slow)
    return slow, first, fast, total-first


class Disordered(unittest.TestCase):
    def test_lipschitz_cones_including_changes_of_winner(self):
        rng = np.random.default_rng(23988)
        y = rng.standard_normal((55, 3))
        r = rng.uniform(.5, 1.5, size=55)
        n = rng.standard_normal(y.shape)
        n /= np.linalg.norm(n, axis=1)[:, None]
        x = rng.standard_normal((80, 3))
        winner = set()
        for a in x:
            winner.add(np.argmax(r-np.linalg.norm(a-y, axis=1)))
        self.assertGreater(len(winner), 10)
        values = [cones(a, y, r, n) for a in x]
        for i, j in combinations(range(len(x)), 2):
            self.assertLessEqual(np.linalg.norm(values[i]-values[j]),
                                 2*np.linalg.norm(x[i]-x[j])+1.e-12)
        # Independently rotate inputs, permute outputs.
        for a, v in zip(x, values):
            w = cones(a[::-1], y[:, ::-1], r, n[:, [2, 0, 1]])
            np.testing.assert_allclose(w, v[[2, 0, 1]], atol=1.e-13)

    def test_isometry_of_an_entire_chain(self):
        p = np.ones(3)
        q0 = np.array([1., 1., -1.])
        k = 235/237
        for t in [.0001, .001, .01]:
            def rotate(a):
                return ((1-3*t*t)*a+2*t*np.cross(p, a)+2*t*t*dot(a, p)*p)/(1+3*t*t)
            q = np.asarray(z.geometry(Q(t))[1], float)
            np.testing.assert_allclose(rotate(p), p)
            np.testing.assert_allclose(rotate(q0), q)
            chain = [np.zeros(3), p, p+k*q0, 2*p+k*q0]
            other = [np.zeros(3), p, p+k*q, 2*p+k*q]
            for a, b in zip(chain, other):
                np.testing.assert_allclose(rotate(a), b)
            # An extra Ge arm breaks the congruence.
            arm = np.array([1., -1., -1.])
            self.assertGreater(abs(dot(arm, q-q0)), t)

    def test_spectral_rescaling(self):
        k = Q(235, 237)
        m = float(1/(2*(2-k)*(3*k*k-4*k+12)))
        a = float(64*(2-k)**2*k*k/(9*(2+k)**2*(3*k*k-4*k+12)))
        for t in (Q(1, 100), Q(1, 1000), Q(1, 10000)):
            s, x, f, y = reference_rate(t, k)
            self.assertLess(abs(s/float(t*t)/a-1), 13*float(t)**2)
            self.assertLess(abs(x/m-1), 13*float(t)**2)
            freq = float(t*t)*a
            g = x*1j*freq/(s+1j*freq)+y*1j*freq/(f+1j*freq)
            self.assertLess(abs(g-m*(1+1j)/2), 18*m*float(t)**2)
        # Verify the first order pole goes into the elastic mass at h=0.
        s, x, f, y = reference_rate(0, k)
        self.assertEqual(s, 0)
        self.assertAlmostEqual(x, m)
        self.assertGreater(f*y, 0)


if __name__ == '__main__':
    unittest.main()
