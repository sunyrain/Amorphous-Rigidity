"""Finite compressions and virtual-work checks for CHEMICAL_CRITICAL_LOAD.

The finite algebra here checks the conventions in (93.2), (93.5),
(93.11) and section 7. It is not a numerical test of a critical exponent.
"""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
import unittest

import numpy as np


def qrank(rows):
    pivots = {}
    for row in rows:
        r = list(map(F, row))
        for i in range(len(r)):
            c = r[i]
            if not c:
                continue
            if i not in pivots:
                pivots[i] = [x/c for x in r]
                break
            r = [x-c*y for x, y in zip(r, pivots[i])]
    return len(pivots)


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def axis(x, y):
    return cross(x, y) + tuple(b-a for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


class BridgeMoments(unittest.TestCase):
    def test_independent_selenium_orientations(self):
        P = (17, 6, -13)
        Q = (23, -1, -5)
        rng = Random(2316)
        axis_force = sub(Q, P) + cross(P, sub(Q, P))
        for m in range(1, 6):
            rows = []
            for _ in range(12):
                pts = ([P] + [tuple(rng.randrange(-20, 20) for _ in range(3))
                              for _ in range(m)] + [Q])
                r = [axis(x, y) for x, y in zip(pts, pts[1:])]
                self.assertEqual(qrank(r), m+1)
                rows.extend(r)
            # Intersection of all tested transmission spaces. The
            # one-Se exception is exactly a force on the P--Q line.
            self.assertEqual(6-qrank(rows), int(m == 1))
            ok = all(sum(x*y for x, y in zip(row, axis_force)) == 0
                     for row in rows)
            self.assertEqual(ok, m == 1)

    def test_chemical_coin_cost(self):
        old = [F(13, 500), F(945, 1000), F(29, 1000)]
        for t in [F(1, 1000), -F(1, 1000), F(1, 20000)]:
            new = [old[0]-t/2, old[1], old[2]+t/2]
            p = abs(t)/(2*min(old))
            alt = [(n-(1-p)*o)/p for o, n in zip(old, new)]
            self.assertGreaterEqual(min(alt), 0)
            self.assertEqual(sum(alt), 1)
            self.assertEqual([(1-p)*o+p*a for o, a in zip(old, alt)], new)

    def test_moments_reconstructed_from_atomic_residual(self):
        # Central star constraints use squared lengths and angle dot
        # products. A four-coordinated atom is surrounded by two-site
        # chains connecting to distinct terminal atoms.
        rng = np.random.default_rng(772)
        pts = rng.normal(size=(13, 3))
        edges = [(0, 1+3*i) for i in range(4)]
        edges += [(1+3*i+j, 2+3*i+j) for i in range(4) for j in range(2)]
        adj = [[] for _ in pts]
        rows, centers = [], []

        def put(i, vals):
            a = np.zeros_like(pts)
            for j, f in vals:
                a[j] += f
                a[i] -= f
            rows.append(a)
            centers.append(i)

        for i, j in edges:
            put(i, [(j, pts[j]-pts[i])])
            adj[i].append(j)
            adj[j].append(i)
        for i, nbr in enumerate(adj):
            for j, k in combinations(nbr, 2):
                put(i, [(j, pts[k]-pts[i]), (k, pts[j]-pts[i])])
        # A second central site at the other end of every arm, with an
        # independent prescribed frame, prevents exact unloading.
        for k in (3, 6, 9, 12):
            for j in (3, 6, 9, 12):
                if k == j:
                    continue
                put(k, [(k-1, pts[j]-pts[k]), (j, pts[k-1]-pts[k])])
                if k < j:
                    put(k, [(j, pts[j]-pts[k])])
        A = np.array(rows)
        strain = np.array([[2, -.2, .6], [-.2, .3, 1], [.6, 1, -.7]])
        vel = pts @ strain.T
        target = np.einsum("kij,ij->k", A, vel)
        free = [i for i in range(len(pts)) if i not in (3, 6, 9, 12)]
        M = A[:, free, :].reshape(len(A), -1)
        solution = np.linalg.lstsq(M, target, rcond=None)[0]
        self.assertTrue(np.isfinite(solution).all())
        res = target-np.einsum('ij,j->i', M, solution)
        self.assertGreater(res @ res, .1)
        self.assertAlmostEqual(res @ res, res @ target, places=8)
        q = np.zeros((len(pts), len(pts), 3))
        for center, row, power in zip(centers, A, res):
            q[center] += row*power
        f = q-q.swapaxes(0, 1)
        m = np.cross(pts[None, :, :], q)
        m = m-m.swapaxes(0, 1)
        np.testing.assert_allclose(f.sum(axis=1)[free], 0, atol=1e-10)
        np.testing.assert_allclose(m.sum(axis=1)[free], 0, atol=1e-10)
        power = 0.
        for i, j in combinations(range(len(pts)), 2):
            power += f[i, j] @ (vel[j]-vel[i])
            self.assertAlmostEqual(np.dot(axis(pts[i], pts[j]),
                                            np.r_[f[i, j], m[i, j]]),
                                   0., places=9)
        self.assertAlmostEqual(power, res @ res, places=8)
        self.assertGreater(np.max(np.abs(f[0, :])), 1e-6)
        for i in (1, 4, 7, 10):
            for g in (f, m):
                np.testing.assert_allclose(g[0, i], g[i, i+1], atol=1e-10)
                np.testing.assert_allclose(g[0, i], g[i+1, i+2], atol=1e-10)


def tile_potential(n, bad, axisid, M):
    # Periodic quotient of an infinite lifted coordinate with deterministic
    # slope. Solve the shortest-path inequalities by direct relaxation.
    sites = tuple(product(range(n), repeat=2))
    d = {x: 0 for x in sites}
    out = []
    for x in sites:
        for a in range(2):
            y = list(x)
            y[a] = (y[a]+1) % n
            y = tuple(y)
            price = M*int(not ({x, y} & bad))
            out.append((x, y, int(a == axisid), price))
    for _ in range(len(sites)+1):
        old = d.copy()
        for x, y, jump, price in out:
            d[x] = min(d[x], price+jump+d[y])
            d[y] = min(d[y], price-jump+d[x])
        if old == d:
            return d, out
    raise ValueError("zero-cost winding")


class ReferenceCoordinates(unittest.TestCase):
    def test_finite_torus_changing_the_work_reference(self):
        n = 11
        bad = {(0, 0), (1, 1), (4, 6), (5, 6), (8, 6), (9, 10)}
        rng = Random(96)
        psi = {x: rng.randrange(-10, 11) for x in product(range(n), repeat=2)}
        for axisid in (0, 1):
            d, out = tile_potential(n, bad, axisid, 4)
            self.assertTrue(min(d.values()) < 0)
            for extra in (0, 3):
                force, affine, corrected = {x: 0 for x in d}, 0, 0
                for u, v, shift, cost in out:
                    dz = shift+d[v]-d[u]
                    self.assertLessEqual(abs(dz), cost)
                    if u in bad or v in bad:
                        self.assertEqual(dz, 0)
                    x, y = u
                    if u[1] == v[1]:
                        f = 3+psi[u]-psi[x, (y-1) % n]
                    else:
                        f = -5+psi[(x-1) % n, y]-psi[u]
                    if u == (0, 0):
                        f += extra
                    force[u] -= f
                    force[v] += f
                    affine += shift*f
                    corrected += dz*f
                self.assertEqual(corrected-affine,
                                 sum(d[x]*force[x] for x in d))
                if not extra:
                    self.assertFalse(any(force.values()))
                    self.assertEqual(corrected, (3, -5)[axisid]*n*n)
        with self.assertRaises(ValueError):
            tile_potential(n, set((x, 0) for x in range(n)), 0, 4)

    def test_aligned_crossing_segments(self):
        rng = Random(845)
        # Even if a path wanders far across its transverse coordinates,
        # each assigned segment reaches its own outer annulus.
        for m in (7, 17, 25):
            for sign in (-1, 1):
                for dim in range(3):
                    path = [(0, 0, 0)]
                    for h in range(18*m):
                        for _ in range(rng.randrange(1, 8)):
                            a = rng.choice([i for i in range(3) if i != dim])
                            b = list(path[-1])
                            b[a] += rng.choice((-1, 1))
                            path.append(tuple(b))
                        b = list(path[-1])
                        b[dim] += sign
                        path.append(tuple(b))
                    hits = [next(j for j, v in enumerate(path)
                                 if v[dim] == sign*k*m)
                            for k in range(19)]
                    for j, k in zip(hits, hits[1:]):
                        center = [m*round(x/m) for x in path[j]]
                        center[dim] = path[j][dim]-sign*m
                        def radius(v):
                            return max(abs(x-y) for x, y in zip(center, v))
                        self.assertEqual(radius(path[j]), m)
                        self.assertGreaterEqual(radius(path[k]), 2*m)
                        self.assertTrue(any(radius(v) == 2*m
                                            for v in path[j:k+1]))


if __name__ == "__main__":
    unittest.main()
