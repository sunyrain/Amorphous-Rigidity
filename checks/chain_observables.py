"""Checks for six-Se modes, short rings, spectroscopic counts and tuning.

Run with: python3 -B checks/chain_observables.py
No numerical packages or downloads are required.
"""
import itertools as it
from collections import Counter
from fractions import Fraction as Q
import random
import unittest
try:
    from .selenium import Molecule, P, axes, composition, det, diff, rank
except ImportError:
    from selenium import Molecule, P, axes, composition, det, diff, rank


def cross(u, v):
    return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2],
            u[0]*v[1]-u[1]*v[0])


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def solve_sextet(pts):
    """7 consecutive axes, 6 moving stars, at most 4 moving atom centers."""
    assert len(pts) == 8
    a = axes(pts)
    minors = [(-1)**i * det(a[:i] + a[i+1:]) for i in range(7)]
    assert minors[0] and minors[-1]
    twist = [0]*6
    vel = [(0,0,0)]
    for h, m, x in zip(a, minors, pts[1:]):
        twist = [v + m*y for v, y in zip(twist, h)]
        vel.append(tuple(b+c for b, c in zip(twist[3:], cross(twist[:3], x))))
    assert not any(twist)
    return vel


def decorated_counts(t):
    r = min(6*t, 1)
    a = 39 + Q(9, 4)*(1+r+2*t)
    x = composition(t)
    p = 2*x/(1-x)
    q = 1-p
    old = [303, 78+16*a, 16*(63-a), 0]
    reserved = [1306+320, 0, 0, 0]
    short = [4000*p*q**k-old[k]-reserved[k] for k in range(4)]
    n_long = 4000*q**4
    line_probability = n_long/(600*p)
    return p, old, short, n_long, line_probability


def chords(w):
    """Cycle on 1305-w vertices with exactly 320 contacts duplicated from a path."""
    n = 1305-w
    blocks = [(2*i, 2*i+1) for i in range(320)]
    blocks += [(j,) for j in range(640, n)]
    order = list(it.chain.from_iterable(blocks[::2] + blocks[1::2]))
    return list(zip(order, order[1:] + order[:1]))


def small_group():
    coords = list(it.product(range(2), repeat=3))
    edges = {(i, j) for i, x in enumerate(coords) for j, y in enumerate(coords)
             if i < j and sum(a != b for a, b in zip(x, y)) == 1}
    tree = set()
    for i, x in enumerate(coords):
        if i == 0:
            continue
        j = x.index(1)
        y = x[:j] + (0,) + x[j+1:]
        tree.add((coords.index(y), i))
    return coords, edges, tree


class ChainObservableTests(unittest.TestCase):
    def test_six_se_sliding_basis(self):
        gen = random.Random(731)
        for length in range(6, 28):
            ps = [tuple(gen.randrange(-130,131) for _ in range(3))
                  for _ in range(length+2)]
            n = len(ps)
            support = []
            for i in range(length-5):
                u = [(0,0,0)]*n
                u[i:i+8] = solve_sextet(ps[i:i+8])
                moved = [j for j, v in enumerate(u) if any(v)]
                self.assertEqual(moved, list(range(i+2, i+6)))
                # Keep all radial constraints and angle-equivalent bars.
                for step in (1,2):
                    for j in range(n-step):
                        self.assertEqual(dot(diff(ps[j+step], ps[j]),
                                             diff(u[j+step], u[j])), 0)
                support.append({3*j+k: value for j, v in enumerate(u)
                                for k, value in enumerate(v)})
            self.assertEqual(rank(support), length-5)

    def test_four_rings(self):
        # Four Ge around a cycle. Every pair of successive Ge shares two Se.
        h = Molecule()
        h.ng = 4
        h.chains = [(i, (i+1) % 4, 1) for i in range(4) for j in range(2)]
        n, m, r, f, s = h.measures()
        self.assertEqual((n, m, f, s), (12, 48, 0, 14))
        self.assertGreaterEqual(s, 2*4)

    def test_six_point_and_environment_bounds(self):
        for lengths in it.combinations_with_replacement(range(1, 13), 4):
            u = [sum(max(k-j+1, 0) for k in lengths) for j in range(1,7)]
            self.assertEqual(u[5], u[0] - 5*len(lengths) + sum(
                (5-k)*lengths.count(k) for k in range(1,5)))
            self.assertGreaterEqual(u[5], max(0, 4*u[2]-3*u[1]))
            self.assertLessEqual(u[5], u[2])
            for j in range(4):
                self.assertEqual(u[j] - 2*u[j+1]+u[j+2], lengths.count(j+1))

    def test_conditioned_es_bound(self):
        x = Q(1,5)
        phi = Q(8,100)
        p = 2*x/(1-x)
        sextets = (1-x)*(1-p)**5
        pairs = (1-x)*phi
        self.assertEqual(sextets, Q(25,1000))
        self.assertEqual(pairs, Q(64,1000))
        self.assertEqual(pairs-sextets, Q(39,1000))
        self.assertEqual(Q(12,5)+pairs*Q(2,5), Q(24256,10000))

    def test_fixed_rank_groups(self):
        coords, edges, tree = small_group()
        self.assertTrue(tree.issubset(edges))
        self.assertEqual((len(edges), len(tree)), (12, 7))
        selected = set(sorted(tree)[:4])
        finite = tree | set(sorted(edges-tree)[:2])
        self.assertEqual(Q(len(selected), 24), Q(1, 6))
        self.assertEqual(len(tree-selected) + 3, 6)
        self.assertEqual(len(finite-selected) + 1, 6)

    def test_tree_scaling(self):
        self.assertEqual(7*Q(1,8)/(1-Q(1,8)), 1)
        h, e, a, u = 13, 63, Q(87,2), 3
        self.assertEqual((u+3)*e, 378)
        self.assertEqual(6*(u+1)*e+6*h-2*u*a, 1329)
        self.assertEqual(6*(a-h), 5*378-1707)

    def test_chord_histogram(self):
        for w in range(601):
            edges = chords(w)
            deg = Counter(i for e in edges for i in e)
            self.assertEqual(set(deg), set(range(1305-w)))
            self.assertTrue(all(k == 2 for k in deg.values()))
            self.assertEqual(len(set(tuple(sorted(e)) for e in edges)), len(edges))
            self.assertEqual(sum(abs(i-j) == 1 for i,j in edges), 320)
            self.assertEqual(len(edges)-320, 985-w)

    def test_flory_calibration(self):
        for k in range(601):
            t = Q(k, 600)
            p, old, short, w, probability = decorated_counts(t)
            self.assertTrue(Q(49,100) <= p <= Q(52,100))
            self.assertTrue(all(z > 0 for z in short))
            self.assertTrue(0 < probability < 1)
            self.assertEqual(sum(short), 985-w)
            self.assertEqual(sum(old)+1306+320+sum(short)+w, 4000)
            hist = [old[j]+short[j]+(1626 if j == 0 else 0) for j in range(4)]
            self.assertEqual(hist, [4000*p*(1-p)**j for j in range(4)])
            se = sum((j+1)*z for j, z in enumerate(hist)) + w*(4+1/p)
            self.assertEqual(se, 4000/p)
            self.assertEqual(2000/(2000+se), composition(t))
        p, old, short, w, probability = decorated_counts(Q(1,6))
        self.assertEqual((p, w, probability), (Q(1,2), 250, Q(5,6)))
        self.assertEqual(short, [71, 214, 200, 250])


if __name__ == '__main__':
    unittest.main(verbosity=2)
