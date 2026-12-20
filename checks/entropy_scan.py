"""Theorem 81. Exact finite checks for the scan and its probability identities."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import entropy_scan as r


class ScanTests(unittest.TestCase):
    def test_composition(self):
        rows=r.opposite_cuts()
        self.assertEqual([v[1] for v in rows],[F(41,480),F(1,4),F(109,120)])
        self.assertTrue(all(r.fraction(q)==x for x,q,u in rows))
        self.assertEqual(rows[1][2],F(121,256))
        self.assertLess(rows[0][2],F(1,5))
        self.assertGreater(rows[2][2],F(9985,10000))
        self.assertEqual(r.polynomial_bound(),(F(19572,100000),F(19784,100000)))

    def test_gate_polynomials(self):
        for i in range(25):
            q=F(i,24)
            self.assertEqual(r.classify(q,0),(1,r.gate(q),(1-q)**2,[q]*4))
            iso=1-2*q if q<=F(1,4) else F(1,2)*(4*(1-q)/3)**2
            self.assertEqual(r.classify(q,1),(1,r.fixed(q),iso,[q]*4))
            self.assertEqual(2*(1-q)*(1-q*q)+2*q*(1-q)**2, 2-6*q*q+4*q**3)

    def test_centered_product(self):
        p=F(2,5)
        for n in range(1,8):
            a=F(-1,5**n)
            law=r.binary_block(n,p,a)
            self.assertEqual(sum(law.values()),1)
            self.assertGreater(min(law.values()),0)
            for m in range(1,n+1):
                for ids in combinations(range(n),m):
                    self.assertEqual(r.moment(law,p,ids),a if n==m else 0)

    def test_overlapping_lift(self):
        p,old,new=r.local_lift_example()
        for law in (old,new):
            self.assertEqual(sum(law.values()),1)
            self.assertGreater(min(law.values()),0)
        for n in range(1,4):
            for ids in combinations(range(4),n):
                self.assertEqual(r.moment(new,p,ids),0)
                self.assertEqual(r.moment(old,p,ids)==0,n==1)

    def test_isolation_when_opening(self):
        delta,changes=r.cycle_test()
        self.assertEqual(changes,[(0,0,0,1,1,0,0,0,0)]*3)
        for i in range(4):
            z={}
            for w,m in delta.items():
                v=w[:i]+w[i+1:]
                z[v]=z.get(v,0)+m
            self.assertTrue(all(t==0 for t in z.values()))

    def test_hats_and_outer_volume(self):
        for a,c,b,s,left,right in r.hats(65):
            self.assertTrue(0<left<a<c<b<right<1)
            self.assertGreaterEqual(min(left,1-right),s/5)
            self.assertLessEqual(max(c,1-c),1-s/3)
            self.assertLessEqual(min(c,1-c),s)


if __name__=="__main__":
    unittest.main()
