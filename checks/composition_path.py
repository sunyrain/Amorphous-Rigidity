"""Check the finite certificates for research/COMPOSITION_PATH.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import composition_path as a


class CompositionPathTests(unittest.TestCase):

    def test_independent_geometry(self):
        self.assertEqual(a.t.independent_geometry(),
                         (113664, 5382378070566, 5760638350676, 8496761796786))
        self.assertEqual(a.m.verify_bodies(), [(3, 71), (13, 69), (42, 66)])
        primes = (1000003, 1000033)
        for prime in primes:
            self.assertTrue(all(prime % j for j in range(2, 1001)))
            self.assertEqual(set(a.star_ranks(prime).values()), {6})
        self.assertEqual(a.reservoir_certificate(primes),
                         (56972, 161, 5308649932829, 5884760250281, 8381025738289))
        self.assertEqual(set(a.choices()), set(range(-14, 35)))
        for d, states in a.choices().items():
            self.assertEqual(sum(len(a.chain_points(k, s))-2 for k, s in zip(a.R, states)),
                             55+d)
        # The optional rescaling to constant atomic density keeps the cutoff.
        self.assertGreater(366*289**3, 380*275**3)
        self.assertLess(414*243**3, 380*275**3)

    def test_uniform_and_mixed_chains(self):
        for digits in product("012", repeat=3):
            code = "".join(digits)+"000"
            _, ge, _, adj = a.m.atom_data(code)
            v = 3-digits.count("0")
            self.assertEqual(len(ge), 76+v)
            chains = list(a.m.lr.chains(ge, adj))
            hist = Counter(len(x)-2 for x in chains)
            hist.setdefault(5, 0)
            self.assertEqual(hist, {1: 105+2*v, 2: 8, 3: 14, 4: 11,
                                    5: v, 6: 1+v, 7: 13-2*v})
            pairs = Counter((x[0], x[-1]) for x in chains if len(x) == 3)
            self.assertEqual(max(pairs.values()), 2)
            self.assertEqual(list(pairs.values()).count(2), 12)
            self.assertEqual(sum(max(0, k-5)*n for k, n in hist.items()), 27-3*v)

    def test_local_geometry_of_blocks(self):
        self.assertEqual(a.support_certificate(), (234, 221, 210, 624))
        self.assertEqual(len(a.CHAMBER_CANDIDATES), 160)
        self.assertEqual(len(a.FRAME), 19)
        self.assertEqual(len(a.FIXED), 7)
        self.assertEqual(len(a.CHAMBER), 96)
        self.assertTrue(a.CHAMBER.isdisjoint(a.FRAME))
        for k in (0, 1):
            self.assertGreater(624*(6+90*k), 512*(6+108*k))

    def test_partition_and_crossings(self):
        for path in a.ARCHITECTURES:
            for s in product(a.SAMPLES, repeat=3):
                hits = a.gate_law(path, s)
                # Exact independent Bernoulli reliability on each disjoint rail.
                groups = a.grouping(path, s)
                p = F(19, 37)
                for line, ids, n in zip(a.RAILS, hits, s):
                    prob = F(0)
                    for flags in product((0, 1), repeat=n):
                        active = set().union(*(groups[j][0] for j, on in zip(ids, flags) if on))
                        if active.issuperset(line):
                            prob += p**sum(flags)*(1-p)**(n-sum(flags))
                    self.assertEqual(prob, p**n)
            delta_by_flag = {flag: sum(a.reservoir_pattern(path, flag)) for flag in (False, True)}
            for flags_s in [(1, 1, 1), (2, 6, 3), (6, 6, 6)]:
                k = a.unit_count(path)
                for count in range(k+1):
                    flags = [int(i < count) for i in range(k)]
                    u, delta = a.law(path, F(count, k))[:2]
                    for c in (False, True):
                        state = a.block_states(path, flags_s, flags, c)
                        self.assertEqual(len(state), 343)
                        self.assertEqual(sum(d != 0 for d, z in state.values()), u*343)
                        self.assertEqual(sum(delta_by_flag[z] for _, z in state.values()), 343*512*delta)

    def test_passive_and_active_controls(self):
        for path, m, p, q, k in (("broad", 388, F(377, 720), F(541, 1552), F(5, 21)),
                                 ("nmr", 384, F(1267, 2340), F(533, 1536), F(128, 765))):
            n, prob, low, high, qnmr, phi = a.fixed_count_scan(path)
            self.assertEqual((n, prob, qnmr), (m, p, q))
            self.assertLess(low, F(1, 5))
            self.assertGreater(high, F(1, 5))
            front, back = a.law(path, 0), a.law(path, 1)
            dg = back[2]-front[2]
            self.assertEqual(dg/(dg+(front[3]-back[3])/5), k)
            for delta in range(-14, 35):
                x, qn, es, f = a.control(path, p, delta)
                self.assertEqual(a.invert_control(path, x, es), (p, delta))
                self.assertEqual(qn+F(47, 24)*es, (1-3*x)/(1-x))
        p = a.solve_x("nmr")
        self.assertEqual(a.control("nmr", p, 34)[0], F(5875, 31671))
        self.assertEqual(a.control("nmr", p, -14)[0], F(5875, 27999))

    def test_stoichiometry_and_rank(self):
        for path in a.ARCHITECTURES:
            p0 = a.exact_checks(path)
            self.assertEqual(set(a.threshold_gaps(path)), {2, 3, 6})
            expected = (F(229, 432), F(2273, 6520), F(63, 815), F(136049, 1597400))
            if path == "nmr":
                expected = (F(38633, 71604), F(347, 1000), F(459, 5875),
                            F(21426973, 261966250))
            a0 = a.law(path, p0)
            self.assertEqual((p0, a0[5], a0[6], a0[-1]), expected)
            x0, f0 = a.law(path, 0)[4::4]
            x1, f1 = a.law(path, 1)[4::4]
            self.assertLess(x0, F(1, 5))
            self.assertGreater(x1, F(1, 5))
            for j in range(101):
                p = F(j, 100)
                u, d, g, n, x, q, phi, b, f = a.law(path, p)
                self.assertEqual((f-f0)*(x1-x0), (f1-f0)*(x-x0))
                self.assertEqual(f+5*x-1, (30+6*u-b)/n)
                self.assertGreaterEqual(f+5*x-1, (1-x)*phi)
                self.assertEqual(a.solve_x(path, x), p)
            for x in (F(1995, 10000), F(1, 5), F(2005, 10000)):
                p = a.solve_x(path, x)
                self.assertGreater(p, F(1, 2))
                self.assertLess(p**3, F(1, 5))


if __name__ == "__main__":
    unittest.main()
