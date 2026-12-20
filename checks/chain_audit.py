"""Check several incompatible interpretations of three published Se counts."""
import unittest
import itertools
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chain_audit as d
from research import bath_diagnostics as bath


class AuditChecks(unittest.TestCase):
    def test_normalization(self):
        self.assertEqual(d.G4.candidate_pairs(), ([60], [10]))
        self.assertEqual(d.G3.candidate_pairs(), ([], [13]))
        self.assertEqual(d.G4.mean_deficits(), [10,8,6])
        self.assertEqual(d.G3.mean_deficits(), [0])

    def test_deficit(self):
        self.assertEqual(d.G4.budgets(60,10)['excess'], 30)
        self.assertEqual(d.G3.budgets(99,13)['excess'], 15)
        # Ge neighbor count of every Se can be 0,1,2 or even higher.
        for deg in itertools.product(range(5), repeat=6):
            a = sum(x*(x-1)//2 for x in deg)
            b = len(deg)-sum(deg)
            self.assertEqual(deg.count(0), b+sum(max(x-1,0) for x in deg))
            self.assertLessEqual(deg.count(0), b+a)
            self.assertEqual(deg.count(0)==b+a, max(deg)<=2)

    def test_independent_extrema(self):
        for model,C,E,limits in [(d.G4,60,10,(3,18)),(d.G3,99,13,(1,15))]:
            low,high = model.complete_lengths(C,E)
            for n in low,high:
                self.assertGreaterEqual(min(n.values()),0)
                self.assertEqual(sum(n.values()), model.components)
                self.assertEqual(sum(j*c for j,c in n.items()),model.se)
                self.assertEqual(tuple(n[j] for j in (4,5,6)),model.trials)
                self.assertEqual(n[1],C+2*E)
            self.assertEqual((d.chain_modes(low),d.chain_modes(high)),limits)
            # Dynamic program over unlabeled remaining increments; lengths
            # 4,5,6 are fixed and cannot be added by this optimization.
            extra = model.se - C-2*E - sum(t*i for i,t in enumerate(model.trials,4))
            n = model.components - (C+2*E) - sum(model.trials)
            r = extra-2*n
            states = {(0,model.trials[2])}
            for _ in range(n):
                states = {(t+j,c+max(j-3,0)) for (t,c) in states
                          for j in range(r+1-t) if j not in {2,3,4}}
            counts = {c for (t,c) in states if t==r}
            self.assertEqual((min(counts),max(counts)),limits)

    def test_window_identity(self):
        n = d.sufficient_histogram_g4()
        self.assertEqual(sum(n.values()),d.G4.components)
        self.assertEqual(sum(j*v for j,v in n.items()),d.G4.se)
        self.assertEqual(tuple(d.windows(n,j) for j in (4,5,6)),d.G4.trials)
        self.assertEqual(d.chain_modes(n),13)
        for n in [{i:1} for i in range(1,22)]+[n]:
            self.assertEqual(d.windows(n,4),d.chain_modes(n))
            for j in range(1,20):
                a,b,c = [d.windows(n,k) for k in range(j,j+3)]
                self.assertEqual(a-2*b+c,n.get(j+2,0))
        a,b,c = d.G3.trials
        self.assertLess(a-2*b+c,0)

    def test_coarse_geometry(self):
        curves = bath.read_data()
        phi = 2*10/d.G4.se
        cutoff,avg,_ = bath.es_extrema(curves['g4_GeGe'],phi)
        self.assertAlmostEqual(cutoff,3.36233609,7)
        self.assertAlmostEqual(avg,3.28300320,7)
        I = bath.reciprocal(curves['S4_GeGe'],4)[0]
        self.assertAlmostEqual(2*10/d.G4.ge*bath.sinc(.16*bath.A)**4-I,.07433126,7)


if __name__ == '__main__':
    unittest.main()
