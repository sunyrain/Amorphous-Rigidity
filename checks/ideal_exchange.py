"""Certificates for sharp atom displacements in the 3k equal-length families."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys
import unittest
import json
import importlib.util
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import ideal_exchange as g

class IdealExchangeTests(unittest.TestCase):
    def test_movements(self):
        r,d=g.R,g.D
        for f in g.CASES:
            self.assertEqual(f.disp2,(d-r)**2/2 if f.wide else (d*d-r*r)**2/(2*r*r+d*d))
            first,last=map(f.slots,(f.names[0],f.names[-1]))
            diff={i for i,(x,y) in enumerate(zip(first,last)) if x!=y}
            self.assertEqual(diff,set(f.alt))
            self.assertGreaterEqual(min(diff),600)
            self.assertEqual(len(diff),(8 if f.pair else 32)//(1 if f.wide else 2))
            E0=set(g.ex.bonds(f.names[0]))
            E1=set(g.ex.bonds(f.names[-1]))
            self.assertEqual(len(E0-E1),4 if f.pair else 16)
            self.assertTrue(all(i in diff or j in diff for i,j in E0^E1))
            self.assertEqual(len(E0^E1),4*len(f.templates))
        self.assertLess((g.ALPHA**2*g.L2-Fraction(74,100)**2),Fraction(1,10000))
        self.assertEqual(g.Family(True,True).disp2,Fraction(961,5000))

    def test_deposition_and_lifts(self):
        for f,counts in zip(g.CASES,((822,692,1438),(822,676,1438),(844,696,1448),(844,692,1448))):
            ma,edges,angles,tight,steps=f.framework()
            self.assertEqual(Counter(len(p) for i,p in steps),dict(enumerate(counts)))
            self.assertEqual(len(ma),g.v.N+len(f.alt))
            self.assertEqual(len(tight),len(f.templates)*(4 if f.wide else 6))
            self.assertTrue(all(f.shift(j,k)==g.sub(f.shift(i,k),f.shift(i,j)) for i,j,k in angles))
            self.assertTrue(min(g.BOX)>4*g.v.U*g.D)

    @unittest.skipUnless(importlib.util.find_spec('flint'),'requires python-flint')
    def test_exact_real_open_set(self):
        for f in g.CASES:
            angles,rms=g.real_sample(f)
            self.assertTrue(77<angles[0]<angles[1]<144)
            self.assertTrue(2.1<rms[0]<=rms[1]<2.5)

    def test_specialization(self):
        tables=json.loads(g.RECORD.read_text())
        self.assertEqual(set(tables),{f.key for f in g.CASES})
        for f in g.CASES:
            table=tables[f.key]
            self.assertEqual(len(g.field_sample(f)),len(f.ident))
            check=g.joint(f,table)
            if f.pair:
                self.assertEqual([table[k][:2] for k in f.names],[[8839,0],[8839,6]])
            else:
                self.assertEqual(sum(check.values()),10231)
                self.assertEqual(g.restricted(table),{1:72,2:900,3:5200,4:14400,5:19584})

if __name__=='__main__':unittest.main()
