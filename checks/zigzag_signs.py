"""Geometric, algebraic and full 40-atom comparisons for ZIGZAG_SIGNS."""
from itertools import product, combinations
from math import sqrt
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import zigzag_signs as z
from checks.zigzag_shear import full_cell


def points(r, sigma, physical):
    p, q, d, L = z.geometry(r, sigma, physical)
    aa = [np.einsum('ij,j->i', L/2, n) for n in product(range(2), repeat=3) if sum(n) % 2 == 0]
    pts = aa+[x+d[-1] for x in aa]
    for a in aa:
        for i in range(4):
            pts.extend([a+p[i], a+p[i]+q[i]])
    return np.array(pts), L


def matrix_of_distances(x):
    u = np.array(x)
    return np.sum((u[:, None, :]-u[None, :, :])**2, axis=2)


def cross_arm(p, q):
    return [np.linalg.norm(p[i]+q[i]-p[j]-q[j])**2
            for i, j in combinations(range(4), 2) if z.SIG[i, 2] == z.SIG[j, 2]]


class ZigzagSigns(unittest.TestCase):
    def test_volume_and_10_site_objects(self):
        for phys in [False, True]:
            for r in [1.e-4, 1.e-3]:
                objects = []
                vols = []
                for sig in [z.SOFT, z.HARD]:
                    p, q, d, L = z.geometry(r, sig, phys)
                    vols.append(np.linalg.det(L))
                    for i in range(4):
                        # Remove known branch signs and the possible mirror.
                        t = z.SIG[i]
                        a = p*t
                        b = q[i]*t
                        perm = np.array([0, 1, 2]) if sig[i] == 1 else np.array([1, 0, 2])
                        c = np.array(sorted(tuple(u[perm]) for u in a))
                        d0 = d[i]*t
                        end = d0[perm]
                        self.assertTrue(np.allclose(2*c[-1]+b[perm], end))
                        obj = np.vstack([np.zeros(3), end, c, end-c])
                        objects.append(matrix_of_distances(obj))
                self.assertAlmostEqual(*vols, places=9)
                if phys:
                    self.assertAlmostEqual(vols[0], 64*z.W, places=9)
                for ob in objects:
                    np.testing.assert_allclose(ob, objects[0], atol=1.e-12)

    def test_across_neighboring_cells(self):
        for phys in [True, False]:
            for sigma in [z.SOFT, z.HARD]:
                pts, L = points(.0001, sigma, phys)
                i, j = np.triu_indices(40, k=1)
                vals = []
                # Bound other images from below by the least singular value.
                radius = np.max(np.linalg.norm(pts[i]-pts[j], axis=1))
                scale = np.min(np.linalg.svd(L, compute_uv=False))
                n = int((radius+4)/scale)
                for h in product(range(-n, n+1), repeat=3):
                    disp = pts[i]-pts[j]+np.einsum('ij,j->i', L, h)
                    vals.extend(np.linalg.norm(disp, axis=1))
                self.assertGreater(scale, 4-1.e-8)
                vals.sort()
                self.assertEqual(np.sum(np.array(vals) < (2.75 if phys else 2.)), 48)
                if phys:
                    self.assertGreater(vals[48], 3.4)
                else:
                    self.assertEqual(np.sum(np.array(vals) < 2.84), 128)

    def test_five_site_separation(self):
        for r in [.01, .001]:
            soft, hard = (cross_arm(*z.geometry(r, sig)[:2]) for sig in (z.SOFT, z.HARD))
            self.assertAlmostEqual(soft[0], soft[1])
            self.assertAlmostEqual(min(hard), soft[0])
            self.assertAlmostEqual(max(hard)-soft[0], 8*r*r)
            self.assertEqual(sum(x > soft[0]+4*r*r for x in hard), 1)

    def test_internal_rotation_and_lift(self):
        for phys in [False, True]:
            for r in [.01, .001]:
                p, q, d, L = z.geometry(r, z.SOFT, phys)
                a, _, b = p[-1]
                H = np.mean(d[:, 0]*z.SIG[:, 0])
                J = d[-1, 2]
                K = b*H-a*J
                D = (-K*H+b*r*r)/J
                u = [0, 0, (H*H-r*r)/J]
                omega = [0, D/(b*r), -K*D/(2*a*b*r*r)]
                v = np.r_[np.cross(omega, p).ravel(), u, 1.]
                rows, _ = z.rows(r, z.SOFT, phys)
                self.assertLess(np.linalg.norm(np.einsum('ij,j->i', rows, v)), 1.e-7)
                hard, _ = z.rows(r, z.HARD, phys)
                self.assertEqual(np.linalg.matrix_rank(hard), 16)
                self.assertEqual(np.linalg.matrix_rank(rows), 15)

    def test_full_periodic_shear(self):
        for phys in (False, True):
            for sig in (z.HARD, z.SOFT):
                for lam in (0., .007):
                    r = .01
                    pts, L = points(r, sig, phys)
                    val, rank = full_cell(pts, L, lam)
                    self.assertAlmostEqual(val/np.linalg.det(L),
                                           z.response(r, sig, lam, phys), places=9)
                    if lam:
                        self.assertEqual(rank, 6)

    def test_fourth_order_transition(self):
        for phys in (False, True):
            m, torque, ell, alpha = z.constants(phys)
            self.assertAlmostEqual(alpha*ell**2*torque, m)
            for r in [.004, .002, .001]:
                for scale in [.25, 1., 4.]:
                    out = z.response(r, z.SOFT, scale*alpha*r**4, phys)
                    self.assertLess(abs(out/m-scale/(1+scale)), .0001)
                self.assertGreater(z.response(r, z.HARD, 0., phys), .8*m)


if __name__ == '__main__':
    unittest.main()
