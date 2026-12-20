"""Exact finite checks for B43, B46, (93.7)–(93.9), NF1 and LR14.

Run with python3 -B checks/chemical_reveal.py. Only the standard library is
used. These are checks of finite identities, not simulations of criticality.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random
import unittest


def conditional_means(states, mass, values):
    """Conditional expectations indexed by the bit mask of revealed sites."""
    n = len(states[0])
    table = {}
    for mask in range(1 << n):
        keys = [tuple(x[i] for i in range(n) if (mask >> i) & 1)
                for x in states]
        numerator, denominator = {}, {}
        for key, x in zip(keys, states):
            numerator[key] = numerator.get(key, 0) + mass[x] * values[x]
            denominator[key] = denominator.get(key, 0) + mass[x]
        table[mask] = {x: numerator[k] / denominator[k]
                       for k, x in zip(keys, states)}
    return table


def check_reveals(laws, seed):
    """Integrate the reveal probability polynomial by its coefficients."""
    n = len(laws)
    rng = Random(seed)
    states = list(product(*(range(len(p)) for p in laws)))
    mass = {x: prod(p[j] for j, p in zip(x, laws)) for x in states}
    assert sum(mass.values()) == 1
    values = {x: F(rng.randint(-23, 31), rng.randint(1, 4)) for x in states}
    avg = sum(mass[x] * values[x] for x in states)
    variance = sum(mass[x] * (values[x] - avg) ** 2 for x in states)
    table = conditional_means(states, mass, values)
    integral = F(0)
    by_degree = [F(0) for _ in range(n)]
    for e in range(n):
        bit = 1 << e
        for mask, before in table.items():
            if mask & bit:
                continue
            after = table[mask | bit]
            delta2 = sum(mass[x] * (after[x] - before[x]) ** 2 for x in states)
            k = bin(mask).count("1")
            # This exact revealed set has probability (1-p)^k p^(n-1-k).
            for i in range(k + 1):
                by_degree[n - 1 - k + i] += (-1) ** i * comb(k, i) * delta2
            integral += delta2 / (n * comb(n - 1, k))
    return variance, integral, sum(v / (j + 1) for j, v in enumerate(by_degree))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b) if x and y)


def cross(a, b):
    return tuple(a[(i + 1) % 3] * b[(i + 2) % 3]
                 - a[(i + 2) % 3] * b[(i + 1) % 3] for i in range(3))


POINTS = ((0, 0, 0), (2, 0, 1), (1, 3, 1))
EDGES = ((0, 1), (1, 2), (2, 0), (0, 2))
DIM = len(EDGES) * 6


def finite_constraints():
    """Six-dimensional wrench balances and rational reciprocal rows."""
    # All moments use the same origin on this finite graph.
    nodes = []
    for i in range(len(POINTS)):
        balance = []
        for j in range(6):
            row = [0] * DIM
            for e, (a, b) in enumerate(EDGES):
                row[6 * e + j] = int(i == a) - int(i == b)
            balance.append(row)
        nodes.append(balance)
    hinges = []
    for e, (a, b) in enumerate(EDGES):
        chain = [POINTS[a], (e + 1, 1 - e, 3)]
        if e % 2:
            chain.append((1 - e, e + 2, 2))
        chain.append(POINTS[b])
        rows = []
        for x, y in zip(chain, chain[1:]):
            h = cross(x, y) + tuple(t - s for s, t in zip(x, y))
            row = [0] * DIM
            row[6 * e:6 * e + 6] = h
            rows.append(row)
        hinges.append(rows)
    return nodes, hinges


def orthogonal_rows(rows):
    """Exact rational Gram-Schmidt without square roots."""
    base = []
    for source in rows:
        v = list(map(F, source))
        for u, norm in base:
            c = dot(v, u)
            if c:
                v = [a - (c / norm) * b for a, b in zip(v, u)]
        sq = dot(v, v)
        if sq:
            base.append((v, sq))
    return base


def added_modes(nodes, hinges, unknown, holes):
    """Basis of ker(relaxed constraints) orthogonal to ker(original)."""
    kept, dropped = [], []
    for i, rows in enumerate(nodes):
        (dropped if (holes >> i) & 1 else kept).extend(rows)
    for i, rows in enumerate(hinges):
        (dropped if (unknown >> i) & 1 else kept).extend(rows)
    rows = orthogonal_rows(kept + dropped)
    return rows[len(orthogonal_rows(kept)):], kept, dropped


def apply_projection(basis, vec):
    ans = [F(0)] * DIM
    for u, sq in basis:
        c = dot(u, vec) / sq
        ans = [a + c * b for a, b in zip(ans, u)]
    return ans


class Reveal(unittest.TestCase):
    def test_b43_independent_nonidentical_noise(self):
        for n in range(1, 6):
            laws = [(F(i + 1, n + 3), F(n + 2 - i, n + 3)) for i in range(n)]
            v, direct, polynomial = check_reveals(laws, 837847 + n)
            self.assertGreater(v, 0)
            self.assertEqual(direct, v)
            self.assertEqual(polynomial, v)

    def test_b43_ternary_product_law(self):
        laws = [(F(1, 8), F(5, 8), F(1, 4)),
                (F(2, 7), F(4, 7), F(1, 7)),
                (F(1, 9), F(7, 9), F(1, 9)),
                (F(1, 10), F(3, 5), F(3, 10))]
        v, direct, polynomial = check_reveals(laws, 9307)
        self.assertEqual(direct, v)
        self.assertEqual(polynomial, v)

    def test_b46_and_93_8(self):
        nodes, hinges = finite_constraints()
        all_rows = [r for block in nodes + hinges for r in block]
        rank = len(orthogonal_rows(all_rows))
        self.assertLess(rank, DIM)  # Nonzero original self-stress is present.
        probe = [i * i - 17 * i + 31 for i in range(DIM)]
        cases = 0
        for mask in range(1 << len(EDGES)):
            for holes in range(1 << len(POINTS)):
                q, kept, dropped = added_modes(nodes, hinges, mask, holes)
                # Nestedness, positive projection and an exact trace budget.
                self.assertEqual(len(q), rank - len(orthogonal_rows(kept)))
                self.assertTrue(all(not dot(r, u) for r in kept for u, _ in q))
                self.assertLessEqual(len(q), len(dropped))
                self.assertLessEqual(len(dropped), 6 * (bin(mask).count("1")
                                                       + bin(holes).count("1")))
                residual = apply_projection(q, probe)
                self.assertEqual(apply_projection(q, residual), residual)
                self.assertEqual(dot(probe, residual), dot(residual, residual))
                diag = [sum(u[j] ** 2 / sq for u, sq in q) for j in range(DIM)]
                self.assertEqual(sum(diag), len(q))
                for j in range(0, DIM, 6):
                    part = residual[j:j + 6]
                    self.assertLessEqual(dot(part, part),
                                         sum(diag[j:j + 6]) * dot(probe, probe))
                cases += 1
        self.assertEqual(cases, 128)

    def test_93_9_only_change_the_observed_marginal(self):
        # Two local labels forced high, and an independent copy of the noise
        # replaces the one stored on each forced bridge. The two observed
        # coordinates have the original conditional law, even though the
        # joint law with the copy is singular in an atomless version.
        probs = (F(1, 9), F(7, 9), F(1, 9))
        noise = (F(3, 8), F(5, 8))
        natural, replaced = {}, {}
        for (i, j, x, y, u, v) in product(range(3), range(3), *([range(2)] * 4)):
            mass = probs[i] * probs[j] * noise[x] * noise[y] * noise[u] * noise[v]
            key = (i, j, x, y)
            natural[key] = natural.get(key, 0) + mass
            key = (2, 2, u, v)
            replaced[key] = replaced.get(key, 0) + mass
        self.assertEqual(sum(replaced.values()), 1)
        for key in natural:
            exact = natural[key] / probs[2] ** 2 if key[:2] == (2, 2) else 0
            self.assertEqual(replaced.get(key, 0), exact)




# NF1, exact Plücker spans. The configurations certify polynomial identities
# on the full coordinate space, so they need not obey physical length bounds.
WITNESSES = {
    1: ([(3,), (23,), (11,), (15,), (2,), (17,), (13,)],
        (6, 7, 8, 9, 10, 12, 13), 8),
    2: ([(13, 24), (12, 3), (18, 5), (22, 15), (15, 20), (13, 16),
         (0, 8), (22, 10), (9, 2), (22, 6), (5, 2), (21, 23), (6, 12),
         (1, 3), (5, 19), (11, 15), (12, 18), (15, 9)],
        (1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19),
        -358400),
    3: ([(21, 18, 15), (15, 7, 19), (0, 22, 4), (0, 13, 22), (3, 1, 13),
         (7, 5, 9), (2, 21, 0), (6, 9, 11), (14, 22, 20), (16, 8, 3),
         (8, 10, 17), (12, 16, 17), (23, 22, 18), (21, 0, 1), (9, 24, 21)],
        tuple(range(15)), 643483648),
    4: ([(7, 22, 9, 14), (7, 23, 5, 12), (13, 11, 21, 17),
         (6, 8, 3, 19), (9, 14, 18, 8), (24, 5, 6, 4)],
        tuple(range(6)), 2304000),
}


def determinant(rows):
    """Fraction-free Gaussian elimination with row pivoting."""
    a = [list(row) for row in rows]
    n = len(a)
    prev, sign = 1, 1
    for k in range(n - 1):
        i = next((j for j in range(k, n) if a[j][k]), None)
        if i is None:
            return 0
        if i != k:
            a[i], a[k] = a[k], a[i]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = pivot * a[i][j] - a[i][k] * a[k][j]
                a[i][j], rem = divmod(num, prev)
                if rem:
                    raise ArithmeticError("Nonexact Bareiss division")
        prev = pivot
    return sign * a[-1][-1]


def hinge_minors(indices):
    a, b = (0, 0, 0), (1, 0, 0)
    points = [x for x in product((-1, 0, 1), repeat=3) if x not in (a, b)]
    chain = [a] + [points[t] for t in indices] + [b]
    axes = [cross(x, y) + tuple(v - u for u, v in zip(x, y))
            for x, y in zip(chain, chain[1:])]
    return {j: determinant([[row[i] for i in j] for row in axes])
            for j in combinations(range(6), len(axes))}


class HingeSpans(unittest.TestCase):
    def test_nf1_plucker_determinants(self):
        for n, (samples, columns, expected) in WITNESSES.items():
            arr = []
            for seq in samples:
                self.assertEqual(len(seq), n)
                pl = hinge_minors(seq)
                if n == 1:
                    self.assertTrue(all(pl[0, j] == 0 for j in range(1, 6)))
                    self.assertEqual(pl[1, 2], 0)
                    self.assertEqual(pl[4, 5], 0)
                    self.assertEqual(pl[1, 4] + pl[2, 5], 0)
                elif n == 2:
                    self.assertEqual(pl[0, 1, 2], 0)
                    self.assertEqual(pl[0, 1, 4] + pl[0, 2, 5], pl[0, 4, 5])
                row = list(pl.values())
                arr.append([row[j] for j in columns])
            self.assertEqual(len(samples), len(columns))
            self.assertEqual(determinant(arr), expected)



    def test_lr14_constant_force_variable_moment(self):
        # A = 0, B = (1,0,0), f = B, m = p x (B-q).
        a, b = (0, 0, 0), (1, 0, 0)
        points = [v for v in product((-1, 0, 1), repeat=3) if v not in (a, b)]
        moments = []
        for p, q in product(points, repeat=2):
            if p == q:
                continue
            m = cross(p, tuple(x - y for x, y in zip(b, q)))
            for x, y in ((a, p), (p, q), (q, b)):
                hinge = cross(x, y) + tuple(v - u for u, v in zip(x, y))
                self.assertEqual(dot(hinge, b + m), 0)
            moments.append(m)
        # The example is a full affine 3-plane, not a constant wrench.
        self.assertEqual(len(orthogonal_rows(
            [tuple(x - y for x, y in zip(m, moments[0])) for m in moments[1:]])), 3)


if __name__ == "__main__":
    unittest.main()
