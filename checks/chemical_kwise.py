"""Independent finite checks for CHEMICAL_KWISE.md."""
from collections import deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_kwise as kw
from research import chemical_exchange_geometry as eg


def upward_sets_333():
    """All increasing sets on a ternary 3-cube as monotone 3x3 heights."""
    def visit(thresholds):
        i = len(thresholds)
        if i == 9:
            yield tuple(9*r+3*c+j for r, c in product(range(3), repeat=2)
                        for j in range(thresholds[3*r+c], 3))
            return
        bound = 3
        if i % 3:
            bound = min(bound, thresholds[i-1])
        if i >= 3:
            bound = min(bound, thresholds[i-3])
        for t in range(bound+1):
            yield from visit(thresholds+(t,))
    yield from visit(())


def increasing_transport(p, q):
    """Feasibility of P<=Q via rational flows on the ternary cube."""
    adj = {w: {} for w in p}
    start, end = "s", "t"
    adj[start] = {}
    adj[end] = {}
    def edge(x, y, cap):
        adj[x][y], adj[y][x] = cap, F(0)
    for w in p:
        if p[w] > q[w]:
            edge(start, w, p[w]-q[w])
        elif p[w] < q[w]:
            edge(w, end, q[w]-p[w])
        for i, val in enumerate(w):
            if val < 1:
                edge(w, w[:i]+(val+1,)+w[i+1:], F(1))
    while True:
        parent = {start: None}
        todo = deque([start])
        while todo and end not in parent:
            u = todo.popleft()
            for v, cap in adj[u].items():
                if cap and v not in parent:
                    parent[v] = u
                    todo.append(v)
        if end not in parent:
            return not any(adj[start].values())
        path = []
        v = end
        while v != start:
            u = parent[v]
            path.append((u, v))
            v = u
        amount = min(adj[u][v] for u, v in path)
        for u, v in path:
            adj[u][v] -= amount
            adj[v][u] += amount


class Kwise(unittest.TestCase):
    def test_marginal_identity(self):
        # The correction on any specified set of r<=k target signs cancels.
        for n in (3, 4, 6, 25, 49, 54445, 76910):
            for k in sorted({2, min(5, n-1), min(24, n-1)}):
                for r in range(k+1):
                    total = sum(comb(n-r, i-r)*kw.coefficient(n, k, i)
                                for i in range(r, k+1))
                    self.assertEqual(total, -1)
                self.assertEqual(kw.coefficient(n, k, n), 1)
                for i in (k+1, n-1):
                    if k < i < n:
                        self.assertEqual(kw.coefficient(n, k, i), 0)
        # For n=k+1 the signed correction is the full alternating cube.
        for i in (0, 1, 2, 8, 333, 54443, 54444, 54445):
            self.assertEqual(kw.coefficient(54445, 54444, i), (-1)**(54445-i))

    def test_product_law_and_first_difference(self):
        for n, k in ((3, 2), (4, 2), (5, 3)):
            h = F(1, 4*n+2)
            for sign in (-1, 1):
                for mu in (-2*h, F(0), h, 2*h):
                    p = kw.probabilities(h, mu)
                    intensity = F(7, 8)
                    law = {w: kw.packet_probability(w, sign, k, h, mu, intensity)
                           for w in product((-1, 0, 1), repeat=n)}
                    self.assertEqual(sum(law.values()), 1)
                    for word, q in law.items():
                        self.assertGreaterEqual(8*q, prod(p[y] for y in word))
                    for idx in combinations(range(n), k):
                        marginal = {}
                        for word, q in law.items():
                            key = tuple(word[j] for j in idx)
                            marginal[key] = marginal.get(key, 0)+q
                        for key, q in marginal.items():
                            self.assertEqual(q, prod(p[y] for y in key))
                    all_sign = sum(q for w, q in law.items() if w[:k+1] == (sign,)*(k+1))
                    self.assertEqual(all_sign, p[sign]**(k+1)
                                     +intensity*p[sign]**k*p[0]**(n-k))
                    counts = [kw.target_count_mass(n, k, i, p[sign], p[0], intensity)
                              for i in range(n+1)]
                    self.assertEqual(sum(counts), (p[sign]+p[0])**n)
                    for i, q in enumerate(counts):
                        self.assertEqual(q, sum(v for w, v in law.items()
                                                if -sign not in w and w.count(sign) == i))

    def test_stochastic_comparison(self):
        ups = list(upward_sets_333())
        self.assertEqual(len(ups), 980)
        h = F(1, 100)
        for sign in (-1, 1):
            previous = None
            for mu in (-2*h, -h, F(0), h, 2*h):
                probs = [kw.packet_probability(w, sign, 2, h, mu, F(7, 8))
                         for w in product((-1, 0, 1), repeat=3)]
                cur = [sum(probs[i] for i in subset) for subset in ups]
                if previous is not None:
                    for sub, l, r in zip(ups, previous, cur):
                        if 0 < len(sub) < 27:
                            self.assertLess(l, r)
                        else:
                            self.assertEqual(l, r)
                previous = cur

    def test_diamond_counts(self):
        e = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
        def end(z, i):
            return tuple(x-y for x, y in zip(z, e[i]))
        a_neg = {tuple(x+y-1 for x, y in zip(u, v))
                 for u, v in combinations(e, 2)}
        b_neg = {tuple(t-1 for t in u) for u in e}
        a_pos, b_pos = ({(1-x, 1-y, 1-z)
                         for u, x, y, z in product(range(3), repeat=4)
                         if u+x+y+z == s} for s in (3, 4))
        contacts = {(z, i) for z, i in product(product(range(-2, 3), repeat=3), range(4))
                    if z in a_neg or end(z, i) in b_neg}
        internal = {(z, i) for z, i in product(a_pos, range(4)) if end(z, i) in b_pos}
        minus, plus = kw.diamond_tables()
        self.assertEqual((tuple(sorted(contacts)), tuple(sorted(internal))),
                         kw.diamond_tables(0))
        self.assertTrue(set(minus) <= contacts and set(plus) <= internal)
        self.assertEqual((len(minus), len(plus)), (25, 49))
        self.assertEqual(6*(len(a_neg)+len(b_neg))-(3*len(contacts)-len(minus)), 1)
        self.assertEqual(3*len(internal)+len(plus)-6*(len(a_pos)+len(b_pos)-1), 1)
        self.assertEqual(max(abs(t) for z, _ in minus+plus for t in z), 1)
        self.assertEqual(kw.centre_probability(1), F(1, 250))

    def test_spacing_formula_and_radius(self):
        for k in (2, 24, 54444, 54445, 100000, 10**8):
            d = kw.design(k)
            P, n1, n2 = d["P"], d["n_minus"], d["n_plus"]
            self.assertGreater(n1, k)
            self.assertGreater(n2, n1)
            self.assertTrue(P == 90 or kw.minus(P-91) <= k)
            self.assertEqual(d["theta"], F(1, 2*prod(2*w+1 for w in d["widths"])))
            self.assertEqual(d["widths"][:2], (9, 8))
            r = d["radius_in_centi_angstrom"]
            self.assertLessEqual((117+r)**3, k*117**3)
            self.assertGreater((118+r)**3, k*117**3)
            h = d["sampling_positivity_only"]
            self.assertEqual(2*h/(1-2*h), F(1, 2*n2))
        self.assertEqual(kw.design(54444)["radius_in_centi_angstrom"], 4317)
        self.assertEqual(kw.design(54445)["P"], 180)

    def test_packets_and_radii(self):
        n, p = kw.strip_packets(1)
        self.assertEqual((len(n), len(p)), (64, 90))
        for rows, count in ((n, 54445), (p, 76910)):
            self.assertEqual(sum(y1-y0+1 for h, i, y0, y1 in rows), count)
            self.assertEqual(len({(h, i) for h, i, y0, y1 in rows}), len(rows))
            self.assertLessEqual(len({i for h, i, y0, y1 in rows}), 9)
            for j in {i for h, i, y0, y1 in rows}:
                self.assertLessEqual(sum(i == j for h, i, y0, y1 in rows), 10)
        self.assertEqual(kw.packet_widths(1), (9, 8, 1079))
        self.assertEqual(kw.design(54444)["theta"], F(1, 1394714))
        for num, R, bound in ((1, 2700, 52984), (2, 1800, 23715), (3, 1500, 16550)):
            self.assertEqual(kw.strip_ball_bound(R), bound)
            self.assertLess(num*bound, 54444)
        for k in (2, 5, 24, 54444):
            d = kw.design(k)
            ratio = 2*d["sampling_positivity_only"]/(1-2*d["sampling_positivity_only"])
            for n in (d["n_minus"], d["n_plus"]):
                self.assertLessEqual(2*n*ratio, 1)
                for i in (k, k-1, max(0, k-5)):
                    self.assertLessEqual(abs(kw.coefficient(n, k, i)), n**(k-i))

    def test_geometry_and_readout(self):
        T, P = eg.load()
        volumes, _, _ = eg.check_layers(T, P)
        vd, vr, vf, vp = [F(v, eg.S**3) for v in volumes]
        leading = 20*vd+20*vr+50*vf
        self.assertEqual(leading, F("29788.21347822"))
        self.assertEqual(vf-vp, F("17.4483765348"))
        b = F("0.9998")
        self.assertGreater(2*(b*F("5.3"))**2, F("7.49")**2)
        self.assertGreater((b*(leading-vf+vp))**2, 3*(F("28.09")*611)**2)
        self.assertLess(F("2.372")+2*F("2.352"), F("7.09"))
        for V in (leading, leading-vf+vp):
            scale3 = 1000/V/F("0.03359")
            self.assertLess(F("0.9998")**3, scale3)
            self.assertGreater(F("1.000001")**3, scale3)
        self.assertGreater(F("0.9998")*F("2.90956")-F(".0012"), F("2.907"))
        self.assertEqual(eg.check_pairs(T, P)[:2], (123773, 84))
        self.assertEqual(eg.check_stars(T, P)[0], 201)
        self.assertEqual(eg.check_axes(T, P)[0], 26)
        for L in (1, 2, 5, 10000):
            h = F(1, 100)
            for mu in (-2*h, F(0), 2*h):
                p = kw.probabilities(h, mu)
                n = (310*L-3+p[1], 4-2*h, p[-1], 0, 50*L-1, 40*L)
                self.assertEqual(sum(n), 400*L)
                S = sum(i*t for i, t in enumerate(n, 1))
                self.assertEqual(S, 800*L-mu)
                q = sum(max(i-2, 0)*t for i, t in enumerate(n, 1))
                c = n[0]-40*L
                self.assertEqual((q, c, S-q-c),
                                 (310*L-3+p[-1], 270*L-3+p[1], 220*L+6-mu-2*h))

    def test_overlapping_mother(self):
        groups = ({0, 1, 2}, {2, 3, 4})
        k, h = 2, F(1, 96)
        for sign in (-1, 1):
            prev = None
            for mu in (-2*h, -h, F(0), h, 2*h):
                p = kw.probabilities(h, mu)
                law = {w: kw.mother_probability(w, groups, sign, k, h, mu, F(7, 8))
                       for w in product((-1, 0, 1), repeat=5)}
                self.assertEqual(sum(law.values()), 1)
                for word, mass in law.items():
                    self.assertGreaterEqual(8*mass, prod(p[y] for y in word))
                for S in combinations(range(5), 2):
                    marginal = {}
                    for w, mass in law.items():
                        outcome = tuple(w[i] for i in S)
                        marginal[outcome] = mass+marginal.get(outcome, 0)
                    self.assertEqual(marginal, {(x, y): p[x]*p[y]
                                     for x, y in product((-1, 0, 1), repeat=2)})
                # Third ordinary Se-count moment from two overlapping packets.
                moment = sum(mass*(2*len(w)-sum(w))**3 for w, mass in law.items())
                initial = sum(prod(p[y] for y in w)*(2*len(w)-sum(w))**3 for w in law)
                d = F(7, 8)*p[sign]**k*p[0]**(5-k)
                self.assertEqual(moment-initial, 6*len(groups)*(-sign)**3*d)
                if prev:
                    self.assertTrue(increasing_transport(prev, law))
                prev = law

    def test_hierarchy(self):
        # A small two-level analogue. Each level partitions 16^3 points,
        # and two packets from distinct levels intersect in at most one.
        prefixes = set()
        groups = {}
        for point in product(range(16), repeat=3):
            labels = []
            for M, D in ((4, 2), (16, 8)):
                label = (M, tuple((x//M, x%D) for x in point))
                labels.append(label)
                groups[label] = groups.get(label, 0)+1
            self.assertNotIn(tuple(labels), prefixes)
            prefixes.add(tuple(labels))
        self.assertEqual(set(groups.values()), {8})
        self.assertEqual(sum(groups.values()), 2*16**3)
        plans = kw.three_plans()
        self.assertEqual([p["sufficient"] for p in plans.values()], [26, 256, 54446])
        self.assertEqual(plans["strip90"]["mu_H_leading"], -50)
        self.assertEqual(plans["strip90"]["mu_S_leading"], 14)
        for plan in plans.values():
            D1, c = plan["coarse_D1"], plan["factor_c"]
            self.assertGreater(D1, 4*(plan["k"]+6)+4)
            self.assertGreater(plan["xi_lower"], plan["xi"])
            self.assertEqual(plan["xi_lower"], F(7*(plan["J"]-1), 128))
            self.assertLess(plan["mu_H_leading"], 0)
            self.assertGreater(plan["mu_S_leading"], 0)
            d = D1
            for j in range(1, 5):
                m = c*d**3
                self.assertEqual((2*m)**2, (2*c)**(3**j-1)*D1**(2*3**j))
                self.assertEqual(m%d, 0)
                size = (m//d)**3
                self.assertGreater(size, plan["k"])
                self.assertLess(8*plan["C0"]*m**2, size)
                d = 2*m

    def test_central_rank_calibration(self):
        # Check normalizations and the zero-error limit of the two equations.
        for g, a, b0, theta in ((2, 4, 0, F(1, 250)), (200, 1, 40, kw.design(2)["theta"])):
            h, k, d = F(1, 101), 2, F(1, 32)
            for i in range(-16, 17):
                u = d*i/8
                f, s, chi = kw.matched_pressures(g, a, b0, theta, h, k, u)
                mu = theta*h**k*u/a
                x = kw.composition(g, a, mu)
                self.assertEqual(s-f, 5*x-1)
                self.assertGreater(chi, 0)
                for sign in (-1, 1):
                    t = sign*d*min(1, max(0, 2-abs(u)/d))
                    alpha = F(1, 2)-max(0, u-t)
                    beta = alpha-t
                    self.assertTrue(F(1, 4) <= alpha <= F(3, 4))
                    self.assertTrue(F(1, 8) <= beta <= F(7, 8))
                    self.assertEqual(max(alpha, u+beta), F(1, 2))
                    self.assertEqual(u > t, u > sign*d)
                    self.assertEqual(u == t, u == sign*d)


if __name__ == "__main__":
    unittest.main()
