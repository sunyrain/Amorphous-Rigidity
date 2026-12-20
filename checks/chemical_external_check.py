"""Independent chain, NMR and conditional-null checks. Standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_external_check as ce


def window_counts(length):
    # Classify centres using only local species, not the length identities.
    word = 'G'+'S'*length+'G'
    labels = ['-']*len(word)
    for i in range(2, len(word)-2):
        if word[i-1:i+2] == 'SSS':
            labels[i] = 'ABC'[(word[i-2]+word[i+2]).count('G')]
    n = Counter(labels)
    adjacent = Counter(''.join(sorted(x)) for x in zip(labels, labels[1:]))
    return n['A'], n['B'], n['C'], adjacent['AA'], adjacent['AB']


def graph_histogram(long_edges):
    # Circulant 25-vertex four-coordinated network, with one Ge double link.
    edges = [(i, (i+j) % 25) for i in range(25) for j in (1, 2)]
    edges.remove((0, 2))
    edges.remove((24, 1))
    edges += [(0, 1), (2, 24)]
    lengths = [1]*len(edges)
    pos = [i for i, edge in enumerate(edges) if edge != (0, 1)]
    for i, l in zip(pos, long_edges):
        lengths[i] = l
    degree = Counter(v for edge in edges for v in edge)
    assert degree == {v: 4 for v in range(25)}
    bridges = Counter(tuple(sorted(edge)) for edge, l in zip(edges, lengths) if l == 1)
    assert [e for e, v in bridges.items() if v > 1] == [(0, 1)]
    return Counter(lengths)


class ExternalChemistry(unittest.TestCase):
    def test_two_local_formulas_and_weighted_deduction(self):
        for l in range(1, 200):
            a, b, c, aa, ab = window_counts(l)
            tab = ce.classes({l: 1})
            for key, num in zip(('A', 'B', 'C', 'U', 'B_long'), (a, b, c, aa, ab)):
                self.assertEqual(tab[key], F(num, l))
            self.assertEqual(a-F(ab, 2), aa)
            self.assertEqual(ce.bb_bound(tab['q'], {l: 1}), tab['U'])

    def test_period_counts_and_direction_free_kernels(self):
        for eps in (F(0), F(1, 10), F(1, 2), F(1)):
            for mu in (-eps, 0, eps):
                r = ce.model(eps, mu)
                s = r['S']
                self.assertEqual(s, 6000-265*mu)
                self.assertEqual(s*r['q'], 2082-265*mu)
                self.assertEqual(r['A'], 2*r['phi'])
                self.assertEqual(r['B_long'], r['A'])
                self.assertEqual(r['U'], r['phi'])
                self.assertEqual(r['B']*s, 776+265*(eps-mu))
                self.assertEqual(r['C']*s, 265*(2-eps))
                self.assertEqual((r['b']+r['C'])/2, r['tau'])
                self.assertEqual(r['tau']*(r['d22']+r['d24']+r['d44']), r['b']**2)
        # Form an unlabelled chain ring. Each link sees the next link at
        # either Ge. The uniform 3s and variable 3s are not labels in the test.
        for y in product((2, 3, 4), repeat=6):
            edges = [l for item in y for l in (item, 3)]
            observed = Counter()
            for i, l in enumerate(edges):
                left, right = edges[i-1], edges[(i+1) % len(edges)]
                if l == 3 and left != 3 and right != 3:
                    observed[tuple(sorted((left, right)))] += 1
            expected = Counter(tuple(sorted((a, b))) for a, b in zip(y, y[1:]+y[:1])
                               if a != 3 and b != 3)
            self.assertEqual(observed, expected)

    def test_same_five_sites_and_both_signs(self):
        r = ce.model(F(1, 10))
        low, high = dict(r['n']), dict(r['n'])
        a, v = low[4], F(high[6])
        low[4], low[5], low[6] = 0, 2*a, v-a
        high[4], high[6], high[7] = a+v/3, 0, 2*v/3
        for h, sign in ((low, -a), (high, v/3)):
            x = ce.classes(h)
            for key in ('S', 'A', 'B', 'C', 'q'):
                self.assertEqual(x[key], r[key])
            self.assertEqual((x['U']-r['phi'])*r['S'], sign)

    def test_nmr_extrema_and_witness(self):
        lo, hi = ce.nmr_limits()
        self.assertEqual(lo, (F(-9, 200), F(3, 8), F(33, 100)))
        self.assertEqual(hi, (F(79, 800), F(79, 200), F(79, 200)))
        self.assertEqual(ce.nmr_limits(None)[1][0], F(79, 200))
        for long_edges, gap in (([4]*6+[5]*8, -2), ([2]*5+[6]*9, 7)):
            n = graph_histogram(long_edges)
            tab = ce.classes(n)
            self.assertEqual(tab['S'], 100)
            self.assertEqual(tab['q'], F(36, 100))
            self.assertEqual(n[1]-2, 34)
            self.assertEqual(tab['U']*100-2, gap)
        pred = ce.model()
        v = ce.nmr_discrepancy()
        target = F(36,100), F(33,100), F(31,100)
        self.assertEqual(sum(abs(pred[k]-t) for k,t in zip(('q','c','M'), target))/2,
                         v['tv_box'])
        self.assertEqual(v['response'], F(3336, 2387))
        self.assertEqual(v['tv_after_response'], F(15499, 868300))

    def test_fpmd_envelope(self):
        self.assertEqual(sum(ce.SIGMA.values()), ce.AB+ce.BB)
        self.assertEqual(sum(2*h/l for l,h in ce.SIGMA.items()), ce.AB)
        self.assertEqual(ce.bb_bound(ce.BB, ce.SIGMA), F(2, 96))
        self.assertEqual(ce.stress()['U_upper'], F(355, 10000))
        self.assertEqual(ce.stress()['phi_lower'], F(4025, 100000))
        self.assertEqual(ce.stress()['TV_25_lower'], F(29, 80))
        self.assertEqual(ce.stress()['excess'], F(53, 600))
        self.assertEqual(ce.model_tv(1), F(919, 2400))
        for i in range(101):
            self.assertGreaterEqual(ce.model_tv(F(i,100)), ce.model_tv(1))

    def test_exact_conditioning(self):
        for cycles in ((3,), (5,), (3, 4), (5, 6), (4, 3, 5)):
            N = sum(cycles)
            for k in range(N+1):
                observed = Counter()
                for places in combinations(range(N), k):
                    pos = set(places)
                    off = hits = 0
                    for size in cycles:
                        hits += sum((i+off in pos) and ((i+1) % size + off in pos)
                                    for i in range(size))
                        off += size
                    observed[hits] += 1
                exact = ce.conditional(cycles, k)
                self.assertEqual(exact, {j: F(v, comb(N,k)) for j,v in observed.items()})
                self.assertEqual(sum(j*w for j, w in exact.items()), F(k*(k-1), N-1))
        self.assertEqual(sum(w for j,w in ce.conditional([100],10).items() if j>=3),
                         F(1027130591, 22480921372))


if __name__ == '__main__':
    unittest.main()
