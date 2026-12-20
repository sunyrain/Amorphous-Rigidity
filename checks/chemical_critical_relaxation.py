"""Finite spectral tests accompanying CHEMICAL_CRITICAL_RELAXATION.md."""
from fractions import Fraction as F
from math import exp, expm1, sqrt
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import local_elastic_limit as lm


def real_cell():
    m, b = lm.array()
    twist = lm.blocks()[-1]
    return m.toarray(), b[:, 3], twist


def spectral(m, b, twist, r, d):
    # Orthogonal projection after splitting each torsional row in two.
    a = np.vstack((m[~twist], sqrt(r)*m[twist], sqrt(1-r)*m[twist]))
    f = np.r_[b[~twist], sqrt(r)*b[twist], sqrt(1-r)*b[twist]]
    q, _ = np.linalg.qr(a, mode='reduced')
    p = np.eye(len(a))-np.einsum('ik,jk->ij', q, q)
    y = np.einsum('ij,j->i', p, f)
    op = p[:, -len(d):]/np.sqrt(d)
    u, sig, _ = np.linalg.svd(op, full_matrices=False)
    keep = sig > 1.e-8
    mass = np.einsum('ij,i->j', u[:, keep], y)**2
    K = np.sum(y*y)-np.sum(mass)
    return K, sig[keep]**2, mass


def direct(m, b, twist, r, d, s):
    # Complex equilibrium uses transpose, not conjugate transpose.
    wt = np.ones(len(b), dtype=complex)
    wt[twist] = r+(1-r)*d*s/(1+d*s)
    a = np.einsum('ki,kj->ij', m*wt[:, None], m)
    c = np.einsum('ki,k->i', m, wt*b)
    x = np.linalg.solve(a, c)
    return np.sum(wt*(b-np.einsum('ij,j->i', m, x))**2)


class CriticalRelaxation(unittest.TestCase):
    def test_kernel_bounds(self):
        for u in [F(1, 4096), F(1, 2), F(12)]:
            for r in [0, F(1, 65536), F(1, 2), 1, 10]:
                su = u/(r+u)
                gp = u*u/(r*r+u*u)
                gpp = u*r/(r*r+u*u)
                self.assertTrue(su <= gp+gpp <= 2*su)
                self.assertLessEqual(exp(-r/u), float(su)+1.e-15)
                if r:
                    area = -expm1(-r/u)/float(r)
                    self.assertTrue(float(su/u)-1.e-10 <= area <= float(2*su/u)+1.e-10)
                for s in [u*2, u*7, u+100]:
                    self.assertLessEqual((s/(s+r)-su)/(s-u), gpp/u)

    def test_periodic_auxiliary_projection_and_dynamic_schur(self):
        m, b, twist = real_cell()
        for r in (0., .03, .6):
            d = np.linspace(.25, 4., np.count_nonzero(twist))
            k, rho, mass = spectral(m, b, twist, r, d)
            self.assertTrue(np.all(rho >= r/4-1.e-12))
            self.assertTrue(np.all(rho <= 4+1.e-12))
            self.assertGreater(k, -1.e-10)
            for s in (1.e-2, .11, 3., .02j, 2j):
                val = k+np.sum(mass*s/(s+rho))
                self.assertLess(abs(val-direct(m, b, twist, r, d, s)), 1.e-9)

    def test_multiple_rates_for_one_local_time(self):
        m, b, twist = real_cell()
        d = np.ones(np.count_nonzero(twist))
        k, rho, mass = spectral(m, b, twist, 0., d)
        # This symmetric cell has only two distinct shear-active rates.
        np.testing.assert_allclose(sorted(set(np.round(rho[mass > 1.e-9], 8))),
                                   [.0001197463, .44793827], atol=1.e-8)
        self.assertLess(abs(k), 1.e-10)
        # One stretch coefficient changes. The common microscopic
        # Maxwell time stays exactly the same, but the degeneracy lifts.
        m1 = m.copy()
        b1 = b.copy()
        m1[3] *= 1.01
        b1[3] *= 1.01
        _, rr, ww = spectral(m1, b1, twist, 0., d)
        self.assertGreater(len(set(np.round(rr[ww > 1.e-9], 8))), 7)
        gap = .05
        k2, rho2, mass2 = spectral(m, b, twist, gap, d)
        self.assertGreaterEqual(np.min(rho2), gap-1.e-12)
        self.assertAlmostEqual(k2+sum(mass2), k+sum(mass), places=9)

    def test_finite_sample_limit_order_for_explicit_spectra(self):
        # At positive s the spectra converge, while at zero the inverse
        # moment can only be controlled from below. Smallest rate here
        # is 2^-n. Both faster and slower measurement sequences work.
        for n in (4, 8, 12, 20):
            rates = [F(1, 2**i) for i in range(1, n+1)]
            s = F(1, 2**(n//2-1))
            k = F(1, 2**n)
            for u in (s/2, F(1, 2**(3*n))):
                val = lambda t: k+sum(r*t/(r+t) for r in rates)
                eta = sum(r*r/(r*r+u*u) for r in rates)
                self.assertGreaterEqual(eta, (val(s)-val(u))/(s-u))
                self.assertGreaterEqual(eta, F(n, 4))
                self.assertLessEqual(val(u), k+n*u)


if __name__ == '__main__':
    unittest.main()
