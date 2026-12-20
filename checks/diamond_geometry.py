"""Checks of the ideal diamond coordinates and the consequences of m_v=8."""
import sys
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations_with_replacement,product
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import diamond_geometry as d


class Diamond(unittest.TestCase):
    def test_proper_neighbours(self):
        for i in range(4):
            direction=d.sub((d.D,)*3,d.lattice(d.OFF[i]))
            self.assertEqual(direction,d.transform(i,(d.D,)*3))
        self.assertEqual(abs(d.det([d.lattice(p) for p in d.OFF[1:]])),16*d.D**3)
        for u,v in product(d.OFF[1:],repeat=2):
            self.assertEqual(d.dot(d.lattice(u),d.lattice(v)),
                             (8 if u==v else 4)*d.D**2)

    def test_integer_census(self):
        for mode,n in (('all',42157),('scan',36169)):
            table,c=d.distances(mode)
            self.assertEqual(table[0],n)
            self.assertEqual(table[237000000],24)
            self.assertEqual(table[235000000],12)
            self.assertGreater(c[0],(291811700 if mode=='all' else 303315300)**2)

    def test_hinges_and_arms(self):
        for mode in d.SEEDS:
            ge,se,j=d.stars(mode)
            self.assertEqual(ge[0],972 if mode=='all' else 372)
            self.assertEqual(se[0],24)
            self.assertGreaterEqual(min(ge[1],se[1]),75.99)
            self.assertLess(max(ge[2],se[2]),155.01)
            self.assertGreater(j,F(5,2))

    def test_microcell(self):
        # A torus with three A-B pairs in each index direction. Recompute
        # vertex degrees from endpoints, including wrapped B stars.
        n=3
        for code in range(6):
            deg={}
            for u in product(range(n),repeat=3):
                for j,o in enumerate(d.OFF):
                    m=1+(sum(a*b for a,b in zip(u,(1,2,2)))+j+code)%3
                    v=tuple((a-b)%n for a,b in zip(u,o))
                    path=[('a',u)]+[(u,j,k) for k in range(m)]+[('b',v)]
                    for l,r in zip(path,path[1:]):
                        for t in (l,r):
                            deg[t]=deg.get(t,0)+1
            self.assertEqual(len(deg),10*n**3)
            self.assertTrue(all(k==(4 if len(t)==2 else 2) for t,k in deg.items()))

    def test_star_histogram(self):
        hist=[t for t in combinations_with_replacement(range(1,6),4) if sum(t)==8]
        self.assertEqual(len(hist),5)
        for t in hist:
            self.assertEqual(sum(max(0,l-2) for l in t),t.count(1))
            self.assertLessEqual(t.count(1),2+t.count(5))
        for q,s in ((F(347,1000),F(97,125)),(F(292,1000),F(42,125))):
            self.assertEqual(8*q-2,s)
            self.assertEqual((3*s+2*(1-s))/8,q)

    def test_volume_limits(self):
        density,f1,f2=d.density_and_limits()
        self.assertLess(abs(density-F(33585,10**6)),F(1,10**6))
        self.assertGreater(f1,F(7219,10000))
        self.assertGreater(f2,F(5677,10000))


if __name__=='__main__':
    unittest.main()
