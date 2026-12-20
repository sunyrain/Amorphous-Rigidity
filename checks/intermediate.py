"""Exhaustive small checks for INTERMEDIATE_PHASE.md. No numerical libraries."""
from collections import Counter
from fractions import Fraction as Q
import itertools as it
import math
import random
import unittest
try:
    from .chain_observables import dot, cross
    from .chain_energy import add, mul, mv, rank
except ImportError:
    from chain_observables import dot, cross
    from chain_energy import add, mul, mv, rank

axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
directions = axes + [add(axes[i], mul(sign, axes[j]))
                     for i, j in it.combinations(range(3), 2) for sign in (-1, 1)]


def layer_data(d):
    j = d.index(1)
    b = d.index(0)
    return j, axes[b]


def arcs(word, row=0, perm=None, offset=0):
    if perm is None:
        perm = {}
    m = len(word)
    def label(i, r, a):
        return (i, r, a ^ perm.get((i, r), 0))
    out = []
    for j, bit in enumerate(word):
        i = j+offset
        for a in (0, 1):
            to = label(i+1, row, a ^ bit)
            if j == m-1:
                to = label(i+1, row+(a ^ bit), 0)
            out.append((label(i, row, a), to))
    return out


def closest_ancestors(L, R, coins):
    return [i for i in range(L-1, R+1) if L <= i+coins[i-L+1] <= R]


def analyze(t):
    p = min(1, max(0, 2*t-1))
    keep = p+(1-p)*min(t, Q(1, 2))
    h = 9*3
    e = 9*(2*2*2+3+2)+h-1
    a = 9*(2*keep+t)
    core = [6*e-6*h, 6*h, 0]
    counts = add(core, (0, 6*a, 6*(e-a)))
    g = 6*e
    total = g+dot((1, 2, 3), counts)
    return h, e, a, g, counts, Q(g, total), p, max(t-2, 0)


class IntermediateChecks(unittest.TestCase):
    def test_lattice_layers(self):
        self.assertEqual(len(set(directions)), 9)
        for d in directions:
            j, h = layer_data(d)
            self.assertEqual(dot(h, d), 0)
            self.assertEqual((d[j], h[j]), (1, 0))
            k = next(a for a in range(3) if a != j and not h[a])
            self.assertEqual(abs(dot(cross(d, h), axes[k])), 1)
            self.assertLess(math.dist((0, 0, 0), add(d, h)), 2)

    def test_completion_rule_and_dummy_branch(self):
        rng = random.Random(61)
        for m in range(2, 9):
            perm = {(i, j): rng.randrange(2) for i in range(m+1) for j in (0, 1)}
            for word in it.product((0, 1), repeat=m):
                A = arcs(word, perm=perm)
                D = dict(A)
                self.assertEqual(len(D), 2*m)
                for a in (0, 1):
                    cur = (0, 0, a ^ perm[0, 0])
                    for _ in range(m):
                        cur = D[cur]
                    r = a ^ (sum(word) % 2)
                    self.assertEqual(cur, (m, r, perm[m, r]))
                self.assertNotIn((m, 0, 1 ^ perm[m, 0]), D.values())

    def test_one_side_uses_only_one_hidden_bit(self):
        m = 7
        rng = random.Random(315)
        perm = {(i, j): rng.randrange(2) for i in range(m+1) for j in (0, 1)}
        full = {w: arcs(w, perm=perm) for w in it.product((0, 1), repeat=m)}
        for j in range(m):
            counts = [Counter(), Counter()]
            for w, edges in full.items():
                partial = tuple(edges[:2*j]+edges[2*j+2:])
                counts[sum(w) % 2][partial] += 1
            self.assertEqual(*counts)

    def test_forest_and_all_coarse_connections(self):
        rng = random.Random(174)
        m = 6
        for ways in it.product((0, 1), repeat=7):
            E = {}
            for i, target in enumerate(ways):
                bits = [rng.randrange(2) for _ in range(m-1)]
                bits.append((sum(bits)+target) % 2)
                sub = dict(arcs(bits, row=i))
                E.update(sub)
                E.update(arcs(bits, row=i, offset=m))
            self.assertEqual(len(E), 4*m*len(ways))
            self.assertTrue(all(x[0]+1 == y[0] for x, y in E.items()))
            self.assertFalse(any(y[2] and y[0] % m == 0 for y in E.values()))
            # Run a union test independent of the one-outgoing argument.
            parent = {k: k for k in set(E) | set(E.values())}
            def root(k):
                while parent[k] != k:
                    k = parent[k]
                return k
            for x, y in E.items():
                a, b = root(x), root(y)
                self.assertNotEqual(a, b)
                parent[a] = b
            for row, bit in enumerate(ways):
                k = (0, row, 0)
                for _ in range(m):
                    k = E[k]
                self.assertEqual(k, (m, row+bit, 0))

    def test_backward_interval_process(self):
        for k in range(1, 11):
            C = Counter()
            for bits in it.product((0, 1), repeat=k+1):
                pre = closest_ancestors(4, k+3, bits)
                self.assertTrue(not pre or pre == list(range(pre[0], pre[-1]+1)))
                C[len(pre)-k] += 1
            self.assertEqual(C, {-1: 2**(k-1), 0: 2**k, 1: 2**(k-1)})
        for R in range(2, 20):
            for k in range(1, R):
                self.assertEqual((Q(k-1, R)+2*Q(k, R)+Q(k+1, R))/4, Q(k, R))

    def test_composition_rank_and_thresholds(self):
        prev = Q(0)
        for i in range(121):
            t = Q(i, 40)
            h, e, a, g, counts, x, p, q = analyze(t)
            self.assertEqual((h, e, g), (27, 143, 858))
            self.assertEqual(counts, (696, 162+6*a, 858-6*a))
            self.assertEqual(sum(counts), 2*g)
            self.assertEqual(x, Q(143, 742-a))
            self.assertGreater(x, prev)
            prev = x
            self.assertEqual(5*x-1, 6*(a-h)*x/g)
            self.assertEqual(a, 27*t if t <= 1 else 27+9*(t-1))
            self.assertEqual(max(0, 5*x-1), 6*9*max(0, t-1)*x/g)
            self.assertEqual(p+q > 0, t > Q(1, 2))
            self.assertEqual(q > 0, t > 2)
        self.assertEqual([analyze(t)[5] for t in (Q(1, 2), Q(1), Q(2))],
                         [Q(286, 1457), Q(1, 5), Q(143, 706)])

    def test_uniform_gauge(self):
        for m in range(2, 6):
            ref = None
            for internal in it.product((0, 1), repeat=m-1):
                bit = (0,)+internal+(0,)
                count = Counter(tuple(x ^ y for x, y in zip(bit, gauge))
                                for gauge in it.product((0, 1), repeat=m+1))
                if ref is not None:
                    self.assertEqual(count, ref)
                self.assertEqual(len(count), 2**(m+1))
                ref = count

    def test_isotropic_fourth_moment(self):
        self.assertEqual(rank([tuple(d[i]*d[j] for i in range(3)
                                     for j in range(i+1)) for d in directions]), 6)
        for i, j, k, l in it.product(range(3), repeat=4):
            value = sum(Q(d[i]*d[j]*d[k]*d[l], dot(d, d)) for d in directions)
            expected = int(i==j and k==l) + int(i==k and j==l) + int(i==l and j==k)
            self.assertEqual(value, expected)
        v = [[1, 2, -8], [2, 0, 1], [-8, 1, -3]]
        self.assertEqual(sum(Q(dot(d, mv(v, d))**2, dot(d, d)) for d in directions),
                         sum(v[i][i] for i in range(3))**2+2*sum(dot(r,r) for r in v))

    def test_folded_walk(self):
        def fold(v):
            return min(v % 14, 14-v % 14)
        rng = random.Random(165)
        z = 14.
        for _ in range(1000):
            w = z+rng.uniform(-.01, .01)
            self.assertLessEqual(abs(fold(w)-fold(z)), abs(w-z)+1e-14)
            z = w
        for N in (8, 32, 70):
            seq = [fold(Q(2*i+1, 2*N)) for i in range(14*N)]
            self.assertEqual(Counter(seq), {Q(2*i+1, 2*N): 2 for i in range(7*N)})


if __name__ == "__main__":
    unittest.main()
