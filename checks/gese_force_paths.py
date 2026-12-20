"""Offline regression and independent small-instance checks. Standard library."""
from collections import Counter, defaultdict
from itertools import combinations, product
import csv
import json
from pathlib import Path
import random
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import gese_force_paths as f
from checks.gese_md_elastic import B, D, pairs, read


def ring(n, multiplicity):
    routes = []
    for i in range(n):
        j = (i+1) % n
        for r in range(multiplicity if j else 1):
            se = n+i*multiplicity+r
            if i < j:
                routes.append(((i, se, j), (0, 0, 0)))
            else:
                routes.append(((j, se, i), (-1, 0, 0)))
    return routes


def rmc_contacts(cut):
    """Independent integer bin search, displacement-to-gain conversion."""
    box = B['header']
    data = read(D/'antipas_ge_se4.csv')
    coords = [tuple(int(row[k]) % a for k, a in zip('xyz', box)) for row in data]
    out = []
    for dist, i, j, dx in pairs(box):
        if dist > cut**2:
            continue
        vec = tuple(d+x-y for x, y, d in zip(coords[i], coords[j], dx))
        assert all(z % a == 0 for z, a in zip(vec, box))
        out.append((i, j, tuple(z//a for z, a in zip(vec, box))))
    return out


def exhaustive_limits(edges, species, target):
    candidates = []
    for selected in product((0, 1), repeat=len(edges)):
        total = sum(selected)
        hetero = 0
        ends, ss = Counter(), Counter()
        for used, (i, j, _) in zip(selected, edges):
            if used:
                ends.update([i, j])
                if species[i] != species[j]:
                    hetero += 1
                else:
                    ss.update([i, j])
        if all(species[i] or ends[i] <= 2 for i in ends):
            candidates.append((total, hetero, sum(d == 2 for d in ss.values())))
    hi = [r for r in candidates if r[2] >= target]
    return [max(row[j] for row in candidates) for j in range(3)]+[
        max((row[j] for row in hi), default=-1) for j in range(2)]


class TestForcePaths(unittest.TestCase):
    def test_sparse_and_tight_ring(self):
        # 11*6 + 1 = 67 = 6*12-5. Every proper subset spans a forest of
        # paths with at most 6 copies per edge, so this circuit must survive.
        strong = ring(12, 2)
        result = list(f.screen(strong, 4, 7))
        self.assertEqual((result[-1]['stage'], result[-1]['bad_balls']), (6, 12))
        self.assertTrue(all(r['h'] == 1 and r['routes'] == 23 for r in result))
        weak = ring(12, 1)
        self.assertEqual(list(f.screen(weak))[-1]['status'], 'excluded')
        # The closing edge lies on the induced boundary, not the BFS tree.
        self.assertEqual(f.winding_balls(ring(11, 1), 5), 11)
        self.assertEqual(f.winding_balls(ring(11, 1), 4), 0)

    def test_se_dp_by_all_subsets(self):
        rng = random.Random(1307)
        ge = [True, True]+[False]*5
        pool = [(i, j, f.ZERO) for i, j in combinations(range(7), 2) if not ge[j]]
        for t in range(24):
            e = rng.sample(pool, 5+t % 6)
            row = f.se_limits(e, ge, t % 4)
            vals = [row[k] for k in ('Se_max', 'H2', 'SSS_max', 'Se_max_q', 'H2_q')]
            self.assertEqual(vals, exhaustive_limits(e, ge, t % 4))

    def test_from_integer_archive(self):
        e = rmc_contacts(3_000_000)
        ge = [True]*600+[False]*2400
        self.assertEqual((len(e), sum(ge[i] for i, j, _ in e)), (3734, 2334))
        r = f.se_limits(e, ge, 701)
        self.assertEqual((r['Se_ends'], r['Se_max'], r['H2']), (3869, 2877, 2253))
        self.assertEqual((r['SSS_max'], r['Se_max_q'], r['H2_q']), (775, 2663, 1603))
        # Independent counting obstruction for the 775 bound.
        adj = defaultdict(set)
        for i, j, _ in e:
            if not ge[i]:
                adj[i].add(j)
                adj[j].add(i)
        groups = [{j for j in adj[i] if len(adj[j]) == 2} for i in adj]
        groups = [a for a in groups if len(a) > 2]
        self.assertEqual(sum(len(a) >= 2 for a in adj.values()), 792)
        self.assertEqual((sum(map(len, groups)), len(set.union(*groups))), (49, 49))
        self.assertEqual(sum(len(a)-2 for a in groups), 17)
        # Screening run with unlimited Ge and fully independent integer pairs.
        candidates = f.make_routes(e, ge)
        stats = list(f.screen(candidates, cap=0, depth=3))
        self.assertEqual([(v['h'], v['wrap_pairs']) for v in stats],
                         [(3, 1272), (3, 381), (3, 274), (0, 0)])
        self.assertEqual((stats[-1]['routes'], stats[-1]['Ge_touched']), (268, 78))

    def test_signed_certificate(self):
        # A 12-cycle with only one bridge per link has s=8. A linear
        # potential gives each lifted step cost 1 (including the crossing).
        routes = ring(12, 1)
        states = f.stars(routes, cap=0)
        cert = [2]+[0]*12+[-i for i in range(12)]
        self.assertEqual(f.verify_dual(routes, states, 0, cert), 11)
        cert[-1] = -100
        with self.assertRaises(AssertionError):
            f.verify_dual(routes, states, 0, cert)

    def test_archive_summary(self):
        with f.DATA.open() as fp:
            rows = list(csv.DictReader(fp))
        final = {(r['label'], r['frame'], r['cutoff'], r['Ge_cap']): r for r in rows}
        dual = json.loads(f.DUAL.read_text())
        for key, row in final.items():
            self.assertTrue(row['h'] == '0' or row['dual'] == 'xyz', key)
            if row['dual']:
                witness = dual['-'.join(key)]
                self.assertEqual(len(witness), 3)
                self.assertTrue(all(v and v[0] > 0 for v in witness))
        for c in ('2900', '2903'):
            self.assertEqual(sum(k[0] == 'MD40' and k[2] == c for k in final), 19)
        for label in ('RMC', 'RMC_image'):
            self.assertEqual(final[label, '1', '3100000', '0']['dual'], 'xyz')


if __name__ == '__main__':
    unittest.main()
