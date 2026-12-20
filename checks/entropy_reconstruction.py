"""Exact tests of the finite parts, independent of any assumed critical value."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import entropy_reconstruction as e


class Inference(unittest.TestCase):
    def test_linear_measurements(self):
        self.assertEqual([v[0] for v in e.bands()], [16,30,19,59,33,120,85,94,87])
        self.assertEqual(e.inverse_rows(), ((1,1,0,0)*2+(0,)*4, (0,)*8+(1,1,0,0)))
        # Every deterministic microscopic state gives its actual open counts.
        for b in product(range(4), repeat=3):
            y = [1]*3+[sum(r[1+4*j+i] for j, i in enumerate(b)) for r in e.bands()]
            self.assertEqual([sum(c*v for c,v in zip(w,y)) for w in e.WEIGHTS],
                             [4*sum(t<2 for t in b[:2]), 4*int(b[2]<2)])

    def test_two_tetrahedra(self):
        self.assertEqual(e.tetra(0), (e.TEMPLATE[0],))
        self.assertEqual(e.tetra(1), (e.TEMPLATE[1],))

    def test_spin_graphs(self):
        for k, dual in product(range(2), repeat=2):
            law = e.signs(k, dual)
            for r in (1,2,3):
                for ids in combinations(range(4),r):
                    s = Counter()
                    for x,c in law.items():
                        s[tuple(x[i] for i in ids)] += c
                    self.assertEqual(len(s),2**r)
                    self.assertEqual(len(set(s.values())),1)
            self.assertEqual(sum(n*prod(w) for w,n in law.items()),
                             (k==dual)*sum(law.values()))

    def test_fourth_measurement(self):
        for p in (F(9,20),F(1,2),F(11,20)):
            for a in (F(0),F(1,8),F(2,5)):
                for dual in (False,True):
                    self.assertEqual(16*e.readout(0,dual,p,a),
                                     p**3*(1-p)-(not dual)*a**4)
                    self.assertEqual(16*e.readout(1,dual,p,a),
                                     (1-p)**4+dual*a**4)

    def test_boundary_partitions(self):
        rows = list(e.partition_words())
        self.assertEqual(len(rows),15)
        self.assertEqual({w:e.top_coefficient(w) for w in rows},
                         {w:int(w in ((0,1,2,3),(0,1,0,1))) for w in rows})

    def test_isolated_cycle(self):
        for n in (4,6,8):
            x = set(product(range(2),repeat=n))
            for j in range(n):
                self.assertEqual(sum((-1)**sum(w) for w in x
                                     if all(t for i,t in enumerate(w) if i!=j)),0)
            self.assertEqual(sum((-1)**sum(w)*e.cycles(tuple(range(n)),w)
                                 for w in x),1)


if __name__ == "__main__":
    unittest.main()
