"""Finite exact checks of CHEMICAL_CONTACT_ONSET.md (CO1-CO6).

The checks cover the two-layer coupling, conditioning, six-forest
probe accounting and the weighted cuts. They do not establish an
infinite-volume estimate or a start scale for any concrete mixture.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import math
import unittest


def product_mass(bits, params):
    return math.prod(p if x else 1 - p for x, p in zip(bits, params))


def bits(n):
    return product((0, 1), repeat=n)


def chemical(eps, mu):
    return (1-eps) / (1-(eps+mu)/2), (eps+mu)/2


def cap(pair):
    x, y = pair
    return 2 + x + (2-x)*y


def partitions(n):
    if n == 1:
        yield (0,)
        return
    for prefix in partitions(n-1):
        for x in range(max(prefix)+2):
            yield prefix + (x,)


E = tuple(combinations(range(4), 2))
PARTS = tuple(partitions(4))
ANCHORS = (0, 1, 2)
PROBES = tuple(j for j, (x, y) in enumerate(E)
               if x in ANCHORS and y in ANCHORS)


@lru_cache(None)
def rank(weights):
    return min(6*(4-len(set(q))) +
               sum(w for (x, y), w in zip(E, weights) if q[x] != q[y])
               for q in PARTS)


def augment(weights, e, n=1):
    return tuple(w + (n if j == e else 0) for j, w in enumerate(weights))


def weld(weights):
    for j in PROBES:
        weights = augment(weights, j, 6)
    return weights


def apply(weights, marks):
    for j, mark in enumerate(marks):
        if mark:
            weights = augment(weights, j)
    return weights


def probe_ledger(low, high, outcomes):
    base = low
    success = 0
    opportunities = []
    for j, flag in zip(PROBES, outcomes):
        trial = augment(base, j)
        active = rank(trial) > rank(base)
        opportunities.append(active)
        if flag:
            base = trial
            high = augment(high, j)
            success += int(active)
    return success, tuple(opportunities), base, high


class ContactChecks(unittest.TestCase):

    def test_posterior_on_overlapping_chemical_probes(self):
        # The three increasing events deliberately use overlapping bits.
        eps = F(3, 5)
        mid = chemical(eps, F(-1, 5))*3
        top = chemical(eps, F(1, 5))*3
        read = ((0, 1), (1, 2), (0, 2))
        alpha = (F(1, 4), F(1, 5), F(1, 6))

        def eligible(y):
            w = [cap(y[2*i:2*i+2]) for i in range(3)]
            return (w[0]+w[1] >= 7, w[1] >= 3 and w[2] >= 3,
                    w[0]+w[2] >= 6)

        whole = tuple(bits(6))
        for i, (p, q) in enumerate(zip(mid, top)):
            self.assertGreaterEqual(
                math.prod(1-a for a, r in zip(alpha, read) if i//2 in r),
                p*(1-q) / (q*(1-p)))
        m = [sum(product_mass(x, mid) for x in whole if eligible(x)[j])
             for j in range(len(alpha))]
        self.assertTrue(all(0 < t < 1 for t in m))
        checks = 0
        for size in range(len(alpha)+1):
            for history in bits(size):
                mass = {x: product_mass(x, top)*product_mass(
                    history, tuple(a*u for a, u in zip(alpha, eligible(x))))
                    for x in whole}
                total = sum(mass.values())
                self.assertGreater(total, 0)
                if size < len(alpha):
                    pnext = sum(w for x, w in mass.items()
                                if eligible(x)[size])/total
                    self.assertGreaterEqual(pnext, m[size])
                for i, p in enumerate(mid):
                    for x in whole:
                        if x[i]:
                            continue
                        y = x[:i] + (1,) + x[i+1:]
                        self.assertGreaterEqual(mass[y]*(1-p), mass[x]*p)
                        checks += 1
        self.assertEqual(checks, 15*6*32)

    def test_rank_after_weld_and_inverse_edits(self):
        # X and Y promote up to four independently indexed capacities.
        # We add all probes to both graphs, including non-opportunities.
        count = 0
        strict = 0
        for w in ((3, 3, 2, 2, 2, 2), (3, 2, 3, 3, 2, 3),
                  (2, 4, 2, 3, 3, 2)):
            for x in bits(4):
                X = apply(w, x)
                h = rank(weld(X)) - rank(X)
                for y in bits(4):
                    Y = apply(w, y)
                    T = sum(a > b for a, b in zip(x, y))
                    high = weld(apply(w, tuple(a | b for a, b in zip(x, y))))
                    self.assertLessEqual(rank(high)-rank(Y), h + T)
                    for flags in bits(len(PROBES)):
                        j, opp, final, end = probe_ledger(Y, high, flags)
                        self.assertEqual(rank(end)-rank(final),
                                         rank(high)-rank(Y)-j)
                        self.assertLessEqual(j, h + T)
                        for active, e in zip(opp, PROBES):
                            if rank(augment(final, e)) > rank(final):
                                self.assertTrue(active)
                        strict += j < h + T
                        count += 1
        self.assertEqual(count, 3*16*16*8)
        self.assertGreater(strict, 0)

    def test_exponential_budget_after_failure_conditioning(self):
        # Work with two unequal low Bernoulli parameters and three
        # independent probes. Failure biases both the input and the probes.
        low, mid = (F(1, 3), F(2, 5)), (F(3, 5), F(3, 4))
        prob = (F(1, 2), F(1, 3), F(1, 4))
        w = (3, 3, 2, 3, 2, 2)
        mass = {}
        for y in bits(2):
            for z in bits(3):
                base = apply(w, y)
                _, _, final, _ = probe_ledger(base, weld(base), z)
                if rank(weld(final)) > rank(final):
                    mass[y, z] = product_mass(y, mid)*product_mass(z, prob)
        fail = sum(mass.values())
        self.assertTrue(0 < fail < 1)
        by_y = {y: sum(mass.get((y, z), 0) for z in bits(3))
                for y in bits(2)}
        self.assertGreater(min(by_y.values()), 0)

        def posterior(prefix):
            k = len(prefix)
            return sum(pr for y, pr in by_y.items()
                       if y[:k+1] == prefix + (1,)) / sum(
                pr for y, pr in by_y.items() if y[:k] == prefix)

        # Overlap lengths of the intervals for X_i and Y_i under a
        # common uniform variable give the exact joint law.
        def kernel(x, y):
            joint = F(1)
            for i, p in enumerate(low):
                q = posterior(y[:i])
                a, b = ((0, p) if x[i] else (p, 1))
                c, d = ((0, q) if y[i] else (q, 1))
                joint *= max(0, min(b, d)-max(a, c))
            return joint*fail/by_y[y]

        kappa = min(float(q-p)**2/2 for p, q in zip(low, mid))
        rho = 1-math.exp(-1)
        exp_law = exp_fail = exp_T = 0.
        for x in bits(2):
            self.assertEqual(sum(kernel(x, y)*by_y[y] for y in bits(2)),
                             product_mass(x, low)*fail)
        for y in bits(2):
            self.assertEqual(sum(kernel(x, y) for x in bits(2)), 1)
            for x in bits(2):
                for z in bits(3):
                    pr = product_mass(y, mid)*product_mass(z, prob)*kernel(x, y)
                    post = mass.get((y, z), 0)*kernel(x, y)/fail
                    self.assertLessEqual(post*fail, pr)
                    T = sum(a > b for a, b in zip(x, y))
                    exp_T += float(post)*math.exp(kappa*T)
                    base = apply(w, y)
                    j, opp, _, _ = probe_ledger(base, weld(base), z)
                    count = sum(p*u for p, u in zip(prob, opp))
                    ratio = math.exp(rho*float(count)-j)
                    exp_law += float(pr)*ratio
                    exp_fail += float(post)*ratio
        self.assertLessEqual(exp_T, 1/math.sqrt(float(fail))+1e-12)
        self.assertLessEqual(exp_law, 1+1e-12)
        self.assertLessEqual(exp_fail, 1/float(fail)+1e-12)

    def test_cut_loss_when_dropping_nonmembers(self):
        vertices = tuple(range(7))
        for color in product(range(3), repeat=len(vertices)):
            if 0 not in color or 1 not in color:
                continue
            old = lost = kept = F(0)
            for x, y in combinations(vertices, 2):
                s, t = color[x], color[y]
                w = F(1, (1+abs(x-y))**7)
                old += w*((s == 1) != (t == 1))
                lost += w*((s == 2) != (t == 2))
                kept += w*({s, t} == {0, 1})
            self.assertLessEqual(old, kept+lost)

    def test_coarse_occupancy_partition(self):
        # Extreme case of one point per occupied cube. Removing up to two
        # cubes still leaves an edge across any nontrivial bipartition.
        cubes = tuple(product((0, 1), repeat=3))
        neighbor = [(i, j) for i, j in combinations(range(8), 2)
                    if sum(a != b for a, b in zip(cubes[i], cubes[j])) == 1]
        minimum = [12]*3
        for coloring in product(range(3), repeat=8):
            missing = coloring.count(2)
            if missing >= 3 or 0 not in coloring or 1 not in coloring:
                continue
            cut = sum({coloring[i], coloring[j]} == {0, 1}
                      for i, j in neighbor)
            minimum[missing] = min(minimum[missing], cut)
        self.assertEqual(minimum, [3, 2, 1])


if __name__ == "__main__":
    unittest.main()
