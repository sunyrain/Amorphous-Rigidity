"""Finite checks of ACOUSTIC_SUPPORT.md. Standard library, Python 3.9+.

The small matrices use rational linear algebra. The checks of wave numbers
use explicit Bloch symbols of two comparison lattices with known limits.
They do not constitute a thermodynamic-limit proof for a disordered sample.
"""
from fractions import Fraction as Q
import itertools as it
from math import sin, sqrt
import random
import unittest
try:
    from .selenium import diff
    from .chain_energy import add, mul, mv, mm, trans, rank, nullspace, solve
    from .chain_observables import dot
    from .intermediate import axes, directions
except ImportError:
    from selenium import diff
    from chain_energy import add, mul, mv, mm, trans, rank, nullspace, solve
    from chain_observables import dot
    from intermediate import axes, directions


def I(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def zero(n):
    return (0,)*n


def matrix(xs, edges):
    rows = []
    for i, j in edges:
        d = diff(xs[j], xs[i])
        row = [zero(3) for _ in xs]
        row[j] = d
        row[i] = mul(-1, d)
        rows.append(sum(row, ()))
    return rows


def proj(space, v):
    if not space:
        return zero(len(v))
    gram = mm(space, trans(space))
    coeff = solve(gram, mv(space, v))
    return mv(trans(space), coeff)


def sigma_flux(D, xs, anchors, w):
    """Sum of d_{alpha,i} tensor (x_i-c_alpha) times the row reaction."""
    ans = [[0]*3 for _ in range(3)]
    for a, row in enumerate(D):
        for j, p in enumerate(xs):
            for r, s in it.product(range(3), repeat=2):
                ans[r][s] += w[a]*row[3*j+r]*(p[s]-anchors[a][s])
    return ans


def bloch(q, target, amp=1):
    """Nine bond directions, central forces, centers at bond midpoints."""
    # d dot sym(F) d is the affine extension times length. All gradient
    # rows have a common imaginary phase after centering at the midpoint.
    rows = [mul(2*sin(dot(d, q)/2)/sqrt(dot(d, d)), d) for d in directions]
    g = [amp*dot(d, mv(target, d))/sqrt(dot(d, d)) for d in directions]
    return rows, g


def bond_shift_energy(k):
    """Solve the real positive-frequency least-squares problem along axis 1."""
    rows, g = bloch((k, 0, 0), I(3))
    if k == 0:
        return dot(g, g)
    gram = mm(trans(rows), rows)
    assert all(abs(gram[i][j]) < 1e-12 for i,j in it.permutations(range(3), 2))
    step = [t/gram[i][i] for i,t in enumerate(mv(trans(rows), g))]
    residual = diff(g, mv(rows, step))
    return dot(residual, residual)


class AcousticChecks(unittest.TestCase):
    def test_flux_and_affine_pairing_with_arbitrary_anchor(self):
        rng = random.Random(82)
        pt = [tuple(rng.randrange(-9, 10) for _ in range(3)) for _ in range(8)]
        ed = list(it.combinations(range(8), 2))
        D = matrix(pt, ed)
        c = [tuple(rng.randrange(-5, 6) for _ in range(3)) for _ in D]
        w = tuple(rng.randrange(-5, 6) for _ in D)
        flux = sigma_flux(D, pt, c, w)
        self.assertEqual(flux, sigma_flux(D, pt, [zero(3)]*len(D), w))
        self.assertEqual(flux, [list(x) for x in trans(flux)])
        for i, j in it.product(range(3), repeat=2):
            affine = sum([mul(p[j], axes[i]) for p in pt], ())
            self.assertEqual(dot(mv(D, affine), w), flux[i][j])
        for s in nullspace(trans(D)):
            self.assertFalse(any(any(row) for row in sigma_flux(D, pt, c, s)))

    def test_modulation_by_parts(self):
        # Linear scalar envelope. Taylor expansion is exact in this case.
        xs = [(1,3,4), (0,1,-3), (1,-2,2), (-2,-2,3), (3,3,-1), (1,0,1)]
        edges = list(it.combinations(range(len(xs)), 2))
        D = matrix(xs, edges)
        v = tuple((j*j+5*j+3) % 7 for j in range(3*len(xs)))
        a = [mul(Q(1,2), add(xs[i], xs[j])) for i,j in edges]
        h = (2, -3, 1)
        for w in nullspace(trans(D)):
            modulated = [z*dot(h,p) for z,p in zip(w,a)]
            left = dot(mv(D, v), modulated)
            right = -sum(w[k]*dot(diff(x, a[k]), h)*dot(row[3*i:3*i+3], v[3*i:3*i+3])
                         for k,row in enumerate(D) for i,x in enumerate(xs))
            self.assertEqual(left, right)

    def test_symmetric_stress_cutoff_and_constant_core(self):
        # Third derivatives of psi are symmetric, so the divergence vanishes.
        rng = random.Random(2442)
        for _ in range(11):
            S = [[0]*3 for _ in range(3)]
            for i, j in it.combinations_with_replacement(range(3),2):
                S[i][j] = S[j][i] = rng.randrange(-7, 6)
            t = Q(sum(S[i][i] for i in range(3)), 2)
            H = [[t*(i==j)-S[i][j] for j in range(3)] for i in range(3)]
            L = sum(H[i][i] for i in range(3))
            self.assertEqual(S, [[L*(i==j)-H[i][j] for j in range(3)] for i in range(3)])
            d = {key:rng.randrange(-17, 24)
                 for key in it.combinations_with_replacement(range(3),3)}
            def d3(i,j,k):
                return d[tuple(sorted((i,j,k)))]
            for r in range(3):
                div = sum((r==s)*sum(d3(s,j,j) for j in range(3))-d3(s,r,s)
                          for s in range(3))
                self.assertEqual(div, 0)

    def test_positive_spectrum_moment_and_zero_sector(self):
        xs = [(1, 0, 2), (0, 0, 0), (1, -2, 1), (0, 2, 1), (3, 4, -1), (5, 0, 2)]
        D = matrix(xs, list(it.combinations(range(len(xs)), 2)))
        A = trans(D)
        L, H = mm(A,D), mm(D,A)
        r = rank(D)
        self.assertEqual(len(nullspace(L)), 6)
        self.assertEqual(len(nullspace(H)), len(D)-r)
        self.assertNotEqual(len(nullspace(L)), len(nullspace(H)))
        powerL, powerH = I(len(L)), I(len(H))
        for _ in range(5):
            powerL, powerH = mm(powerL, L), mm(powerH, H)
            self.assertEqual(sum(x[i] for i, x in enumerate(powerL)),
                             sum(x[i] for i, x in enumerate(powerH)))

    def test_compact_support_decomposition(self):
        xs = [(1,0,1),(-1,2,0),(0,1,2),(4,-2,1),(3,1,0)]
        xs += [add(p, (10,0,0)) for p in xs]
        first = list(it.combinations(range(5), 2))
        second = list(it.combinations(range(5,10), 2))
        E = first + second + [(2,5)]
        D = matrix(xs, E)
        P = nullspace(trans(D))
        self.assertEqual(len(P), 2)
        self.assertEqual(rank([z[:10] for z in P]), 1)
        self.assertEqual(rank([z[10:20] for z in P]), 1)
        self.assertTrue(all(z[-1] == 0 for z in P))
        base = [dot(diff(xs[j], xs[i]), diff(xs[j], xs[i])) for i,j in E]
        self.assertFalse(any(proj(P, base)))
        piecewise = [b*(5 if k < 10 else -1) for k, b in enumerate(base)]
        self.assertFalse(any(proj(P, piecewise)))
        g = [b*(1+Q(k,11)) for k, b in enumerate(base)]
        e1 = proj(P, g)
        e2 = proj(P, [(b+y)/2 for b, y in zip(base, g)])
        self.assertGreater(dot(e1,e1), 0)
        self.assertEqual(dot(e1,e1), 4*dot(e2,e2))

    def test_volume_modulation_and_compatible_relaxation(self):
        # Isotropic stiffness with K=5/3, G=1. Angular frequency k along e1.
        self.assertAlmostEqual(bond_shift_energy(0), 15)
        for k in [.001, .05, 1.3, 2.2]:
            self.assertAlmostEqual(bond_shift_energy(k), 20/3)
            rows, _ = bloch((k,0,0), I(3))
            gram = mm(trans(rows), rows)
            for j, ratio in enumerate((3,1,1)):
                self.assertAlmostEqual(gram[j][j], 4*sin(k/2)**2*ratio)
        for n in (4,8,12,16):
            # Mean trace of the symbol along the first axis, including k=0.
            self.assertAlmostEqual(sum(20*sin(k*3.141592653589793/n)**2
                                       for k in range(n))/n, 10.)

    def test_finite_window_nullity_gap(self):
        # A bounded-range matrix. Restrictions of infinite balanced fields
        # lie between interior equilibrium and full equilibrium conditions.
        xs = list(it.product(range(2), range(2), range(3)))
        edges = [(i,j) for i,j in it.combinations(range(len(xs)),2)
                 if max(map(abs,diff(xs[i], xs[j]))) <= 1]
        D = matrix(xs, edges)
        interior = [i for i,p in enumerate(xs) if p[2] == 1]
        A = trans(D)
        row = [A[3*i+j] for i in interior for j in range(3)]
        self.assertLessEqual(rank(A)-rank(row), 3*(len(xs)-len(interior)))
        self.assertGreater(rank(A), rank(row))


if __name__ == "__main__":
    unittest.main()
