"""Exact algebra for dynamic chain elimination and force / moment transfer.

All tests use rational or integer arithmetic.  Angles in tests use the
cosine derivative multiplied by the fixed reference arm lengths.  This
gives rational rows.  Arbitrary positive diagonal weights are allowed.
"""
from fractions import Fraction as Q
import itertools as it
import random
import unittest

try:
    from .selenium import diff, axes
    from .chain_observables import cross, dot
except ImportError:
    from selenium import diff, axes
    from chain_observables import cross, dot


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def mul(a, b):
    return tuple(a*x for x in b)


def trans(a):
    return list(zip(*a))


def mv(a, x):
    return [dot(r, x) for r in a]


def mm(a, b):
    return [[dot(r, c) for c in trans(b)] for r in a]


def rref(a):
    a = [list(map(Q, r)) for r in a]
    if not a:
        return [], []
    piv = []
    for j in range(len(a[0])):
        i = len(piv)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[k], a[i] = a[i], a[k]
        piv.append(j)
        a[i] = list(mul(1/a[i][j], a[i]))
        for l in range(len(a)):
            if l != i and a[l][j]:
                a[l] = list(diff(a[l], mul(a[l][j], a[i])))
    return a, piv


def rank(a):
    return len(rref(a)[1])


def nullspace(a):
    b, piv = rref(a)
    basis = []
    for free in range(len(b[0])):
        if free in piv:
            continue
        v = [0]*len(b[0])
        v[free] = 1
        for i, j in enumerate(piv):
            v[j] = -b[i][free]
        basis.append(v)
    return basis


def solve(a, b):
    m = len(a)
    c, piv = rref([list(r)+[x] for r, x in zip(a, b)])
    assert piv == list(range(m))
    return [r[-1] for r in c]


def point(gen):
    return tuple(gen.randint(-6, 6) for _ in range(3))


def velocity(arm, v):
    return mul(Q(1, dot(arm, arm)), cross(arm, v))


def angle_delta(u, w, du, dw):
    # |u| |w| times D cos(theta)
    return (dot(u, dw) + dot(w, du)
            - dot(u, w)*(Q(dot(u, du), dot(u, u))
                        + Q(dot(w, dw), dot(w, w))))


def chain_rows(ps):
    n = len(ps)
    cols = []
    for k in range(3*n):
        v = [tuple(int(3*i+j == k) for j in range(3)) for i in range(n)]
        col = [dot(diff(ps[i+1], ps[i]), diff(v[i+1], v[i]))
               for i in range(1, n-2)]
        for i in range(1, n-1):
            col.append(angle_delta(diff(ps[i-1], ps[i]), diff(ps[i+1], ps[i]),
                                   diff(v[i-1], v[i]), diff(v[i+1], v[i])))
        cols.append(col)
    return trans(cols)


def chain_matrix_blocks(ps):
    rows = chain_rows(ps)
    return ([r[6:-6] for r in rows], [r[:6]+r[-6:] for r in rows])


def kinetic_certificate():
    ps = [(2,-1,1), (0,1,-3), (3,3,-3), (3,-3,2),
          (0,-2,1), (4,-3,-2), (-2,0,-2)]
    a, b = chain_matrix_blocks(ps)
    load = mv(b, [0]*6 + [1,0,0]*2)
    y = solve(a, mul(-1, load))
    mass = dot(y, y)
    h = mm(trans(a), a)
    rhs = mv(trans(a), load)
    z = Q(1, 10**9)
    shifted = [[v-(z if i == j else 0) for j, v in enumerate(row)]
               for i, row in enumerate(h)]
    S = dot(load, load) - dot(rhs, solve(shifted, rhs))
    return mass, -S/z


def angular_columns(u):
    # Map scalar angular forces to half-edge moments (one row per angle).
    n = len(u)
    rows = []
    for i, j in it.combinations(range(n), 2):
        m = cross(u[i], u[j])
        row = [0]*(3*n)
        row[3*i:3*i+3] = m
        row[3*j:3*j+3] = mul(-1, m)
        rows.append(row)
    return rows


class EnergyTests(unittest.TestCase):
    def test_static_chain_schur_ranks(self):
        g = random.Random(937)
        for length in range(2, 12):
            ps = [point(g) for _ in range(length+2)]
            a, b = chain_matrix_blocks(ps)
            self.assertEqual(rank(chain_rows(ps)), 2*length-1)
            self.assertEqual(rank(a), min(3*(length-2), 2*length-1))
            residuals = nullspace(trans(a)) if length > 2 else [
                [int(i == j) for j in range(3)] for i in range(3)]
            self.assertEqual(rank(mm(residuals, b)), max(5-length, 0))

    def test_inertial_response(self):
        mass, dynamic = kinetic_certificate()
        self.assertGreater(mass, 0)
        self.assertGreater(dynamic, mass)
        self.assertLess(dynamic-mass, mass*Q(1, 10000))

    def test_angular_dual(self):
        gen = random.Random(391)
        for degree in (2, 3, 4, 5, 6):
            u = [point(gen) for i in range(degree)]
            rows = angular_columns(u)
            self.assertEqual(rank(rows), 2*degree-3)
            for row in rows:
                m = [row[3*j:3*j+3] for j in range(degree)]
                self.assertEqual(tuple(map(sum, zip(*m))), (0, 0, 0))
                self.assertFalse(any(dot(x, y) for x, y in zip(u, m)))

    def test_pair_differential_and_reaction(self):
        gen = random.Random(711)
        for step in range(50):
            u, w, du, dw, h, dh = [point(gen) for _ in range(6)]
            m = cross(u, w)
            self.assertEqual(angle_delta(u, w, du, dw),
                             dot(m, diff(velocity(u, du), velocity(w, dw))))
            mi, mj = cross(u, w), cross(u, h)
            t = add(mul(3, u), mul(Q(1, dot(u,u)), cross(add(mi,mj), u)))
            self.assertEqual(cross(u, t), add(mi, mj))
            self.assertEqual(dot(t, du),
                             3*dot(u, du)+dot(add(mi,mj), velocity(u, du)))

    def test_chain_moment_signs(self):
        g = random.Random(441)
        for length in range(7):
            ps = [(0,0,0)] + [point(g) for _ in range(length+1)]
            basis = nullspace(axes(ps))
            self.assertEqual(len(basis), max(5-length, 0))
            for z in basis:
                m, t = z[:3], z[3:]
                w = [diff(m, cross(y, t)) for y in ps]
                for j, d in enumerate(diff(v,u) for u,v in zip(ps,ps[1:])):
                    self.assertEqual(dot(w[j], d), 0)
                    self.assertEqual(diff(w[j],w[j+1]), cross(d, t))

    def test_prune_generic_stars(self):
        # All nonempty multisets of capacities with weight <= 6,
        # up to four incident chains. Even coincident far terminals work.
        for d in range(1,5):
            for cap in it.combinations_with_replacement((1,2,3,4), d):
                if sum(cap)>6:
                    continue
                gen = random.Random(2921 + sum((j+1)*c for j,c in enumerate(cap)))
                x, y = (0,0,0), (18,6,3)
                candidates = []
                for c in cap:
                    ps = [x] + [point(gen) for j in range(5-c)] + [y]
                    candidates.extend(nullspace(axes(ps)))
                self.assertEqual(rank(candidates), sum(cap), cap)


if __name__ == '__main__':
    unittest.main(verbosity=2)
