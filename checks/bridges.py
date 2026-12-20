"""Exact checks of bridge work and moment balance in BRIDGE_ELASTICITY.md.

These are finite tests, including periodic equilibrium with explicit
translational periods. They do not replace the infinite-volume argument.
"""
from fractions import Fraction as Q
import itertools as it
from pathlib import Path
import random
import sys
import unittest

try:
    from .selenium import axes, diff
    from .chain_observables import cross, dot
    from .chain_energy import add, mul, mv, trans, rank, nullspace, solve
except ImportError:
    from selenium import axes, diff
    from chain_observables import cross, dot
    from chain_energy import add, mul, mv, trans, rank, nullspace, solve

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import elastic_diagnostics as diag

ZERO = (0, 0, 0)
IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def force_columns(v, i, j, d, admissible=None):
    """Nodal wrench fields: source (T,m), destination (-T,d x T - m)."""
    space = admissible
    if space is None:
        space = [tuple(int(i == j) for i in range(6)) for j in range(6)]
    for w in space:
        T, m = tuple(w[:3]), tuple(w[3:])
        a = [ZERO+ZERO for _ in range(v)]
        a[i] = add(a[i], T+m)
        a[j] = add(a[j], mul(-1, T)+diff(cross(d, T), m))
        yield sum(a, ())


def equilibrium(v, edges):
    cols = []
    for i, j, d in edges:
        cols.extend(force_columns(v, i, j, d))
    return nullspace(trans(cols))


def restricted_power(basis, edges, F, mixed=False):
    def energy(w, z):
        val = dot(w, z)
        if mixed:
            for i in range(len(edges)):
                b = tuple(i+2*k-4 for k in range(6))
                val += dot(b, w[6*i:6*i+6])*dot(b, z[6*i:6*i+6])
        return val

    K = [[energy(w, z) for w in basis] for z in basis]
    power = [sum(dot(z[6*i:6*i+3], mv(F, d))
                 for i, (_, _, d) in enumerate(edges)) for z in basis]
    return dot(power, solve(K, power))


def path_sequence(yz, mult=1):
    # Displacement summed along one period is m*e1. Transverse position is yz.
    m = len(yz)
    out = []
    for i in range(m):
        j = (i+1) % m
        out.extend((i, j, (1,)+diff(yz[j], yz[i])) for _ in range(mult))
    return out


def center(vectors):
    return mul(Q(1, len(vectors)), tuple(map(sum, zip(*vectors))))


def point(rng):
    return tuple(rng.randrange(-50, 51) for _ in range(3))


def atomic_to_core(v, chains):
    """Independent chain wrenches moved from endpoint Ge to the same origin."""
    rng = random.Random(7201+v)
    nodes = [point(rng) for _ in range(v)]
    columns = []
    for i, j, length in chains:
        path = [nodes[i]]+[point(rng) for _ in range(length)]+[nodes[j]]
        space = nullspace(axes(path))  # global origin, (moment, force)
        assert len(space) == 5-length
        for w in space:
            column = [ZERO+ZERO for _ in range(v)]
            column[i] = tuple(w)
            column[j] = mul(-1, w)
            columns.append(sum(column, ()))
    return columns


class BridgeTests(unittest.TestCase):
    def test_wrench_sign_and_work(self):
        rng = random.Random(47)
        for _ in range(22):
            a, b, T, m, translation, rotation = [point(rng) for _ in range(6)]
            for w in force_columns(2, 0, 1, diff(b, a), [T+m]):
                va = add(translation, cross(rotation, a))
                vb = add(translation, cross(rotation, b))
                self.assertEqual(dot(w, va+rotation+vb+rotation), 0)

    def test_glued_core_dual_static_determinacy(self):
        for d in (2, 3, 4):
            if d == 2:
                sides = list(it.combinations(range(4), 2))
            else:
                sides = [(v, v+d) for v in range(d)]
                sides += [(s+i, s+(i+1) % d) for s in (0, d) for i in range(d)]
            cols = atomic_to_core(2*d, [(a, b, 2 if i < 6 else 1)
                                        for i, (a, b) in enumerate(sides)])
            self.assertEqual(len(cols), 12*d-6)
            self.assertEqual(rank(cols), len(cols))
        for n, length in it.product((3, 4), (2, 3)):
            cols = atomic_to_core(n+1, [(i, i+1, length)
                                        for i in range(n) for _ in range(2)])
            self.assertEqual(rank(cols), 2*n*(5-length))
            mid = [z[6:-6] for z in cols]
            self.assertEqual(len(cols)-rank(mid), 6 if length == 2 else 0)

    def test_only_cycle_edges_have_finite_stress(self):
        for edges, bridges, expected in [
            ([(0, 1), (1, 2), (2, 3)], {0, 1, 2}, 0),
            ([(0, 1), (0, 1), (1, 2), (2, 3)], {2, 3}, 6),
            ([(0, 1), (1, 2), (2, 0), (1, 3), (3, 4), (4, 3)], {3}, 12),
        ]:
            rng = random.Random(218)
            p = [point(rng) for _ in range(1+max(max(xy) for xy in edges))]
            E = [(i, j, diff(p[j], p[i])) for i, j in edges]
            basis = equilibrium(len(p), E)
            self.assertEqual(len(basis), expected)
            for i in range(len(E)):
                pwr = [z[6*i:6*i+6] for z in basis]
                self.assertEqual(rank(pwr), 0 if i in bridges else 6)
            for z in basis:
                for f in [IDENTITY, [(1, 2, 3), ZERO, ZERO]]:
                    self.assertEqual(sum(dot(mv(f, d), z[6*k:6*k+3])
                                         for k, (_, _, d) in enumerate(E)), 0)

    def test_periodic_wandering_formula(self):
        rng = random.Random(543)
        for n in (2, 3, 5, 8, 9):
            yz = [point(rng)[1:] for _ in range(n)]
            edges = path_sequence(yz)
            basis = equilibrium(n, edges)
            self.assertEqual(len(basis), 4)  # pure moments plus the axial load
            mu = center(yz)
            var = sum(dot(diff(v, mu), diff(v, mu)) for v in yz)/n
            cesaro = sum(Q(dot(diff(v, w), diff(v, w)), 2*n*n)
                         for v, w in it.product(yz, repeat=2))
            self.assertEqual(var, cesaro)
            stiffness = restricted_power(basis, edges, IDENTITY)
            self.assertEqual(stiffness/n, 1/(1+var))

    def test_decoration_and_noncentral_mixing_do_not_change_direction(self):
        yz = [(1, 2), (4, -1), (2, 1)]
        for copies in (1, 2, 3):
            edges = path_sequence(yz, copies)
            # One branch to a finite double-edge decoration.
            edges += [(0, 3, (2, 1, 7)), (3, 4, (5, -8, 1)), (3, 4, (5, -8, 1))]
            basis = equilibrium(5, edges)
            stiffness = restricted_power(basis, edges, IDENTITY, True)
            self.assertGreater(stiffness, 0)
            for x in (-2, 0, 1):
                F = [(x, 1, 4), (1, 3, 5), (7, 6, -1)]
                self.assertEqual(restricted_power(basis, edges, F, True), x*x*stiffness)

    def test_no_periodic_winding_no_modulus(self):
        p = [ZERO, (1, 0, 4), (6, 4, -2), (3, 1, 3)]
        edges = [(i, (i+1) % 4, diff(p[(i+1) % 4], v)) for i, v in enumerate(p)]
        basis = equilibrium(4, edges)
        self.assertEqual(len(basis), 6)
        self.assertEqual(restricted_power(basis, edges, IDENTITY), 0)

    def test_five_deviatoric_directions(self):
        # Trace-free orthogonal basis, normalized by squared norm.
        matrices = [
            [(1, 0, 0), (0, -1, 0), ZERO],
            [(1, 0, 0), (0, 1, 0), (0, 0, -2)],
        ]
        for i, j in it.combinations(range(3), 2):
            H = [[0]*3 for _ in range(3)]
            H[i][j] = H[j][i] = 1
            matrices.append(H)
        for n in [(1, 0, 0), (3, 4, -1), (1, 1, -2), (-1, 2, 5)]:
            g10 = sum(Q(dot(n, mv(M, n))**2, dot(n, n)**2*sum(dot(u, u) for u in M))
                      for M in matrices)
            self.assertEqual(g10, Q(2, 3))
            self.assertEqual(5*g10/10, 3*Q(1, 9))

    def test_elastic_diagnostics(self):
        a = [diag.assess(row) for row in diag.PAIRS]
        self.assertEqual(a[0]['ratio'], Q(1473, 573))
        self.assertAlmostEqual(float(a[0]['Kmin']), .16496945)
        self.assertAlmostEqual(float(a[0]['allowed']), .01393908)
        self.assertAlmostEqual(float(a[3]['Gmin']), .08791209)
        for row in a[:3]:
            self.assertTrue(row['poisson_consistent'])
        for row in a:
            eta, r = row['allowed'], row['ratio']
            factor = (1+eta)/(1-eta)
            self.assertEqual(r*factor if r < Q(5, 2) else r/factor, Q(5, 2))
        for row in diag.PAIRS:
            allx = [diag.assess(row, delta) for delta in (Q(0), Q(1, 200), Q(1, 100), Q(3, 200))]
            for col in ('Krobust', 'Grobust'):
                seq = [a[col] for a in allx]
                self.assertEqual(sorted(seq, reverse=True), seq)
                self.assertEqual(seq[-1], 0)


if __name__ == "__main__":
    unittest.main()
