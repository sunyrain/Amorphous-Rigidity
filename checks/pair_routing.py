"""Check finite combinatorics, soft/hard inequalities and moment support."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import pair_routing as a
from research import pair_routing_moments as b


class Routing(unittest.TestCase):
    def test_grades(self):
        wanted={0:118,1:48,400:8,800:14,1200:8,1600:6,2664:6,3464:6,4264:6}
        for i in (0,1):
            self.assertEqual(Counter(a.grade3(w)[i] for w in a.WORDS if sum(w)==3),wanted)
        h=a.conditional(395,3,True)
        s=a.conditional(395,3,False)
        self.assertEqual(len(set(h)|set(s)),116)
        # Independent brute force over the occupied subsets. No direction symmetry needed.
        for r in (1,2):
            for idx in combinations(range(12),r):
                p,q=(sum(v for w,v in d.items() if all(w[i] for i in idx)) for d in (h,s))
                self.assertEqual(p,q)
                if r==1:self.assertEqual(p,F(1,4))

    def test_counts(self):
        for N,k in ((395,2),(395,3),(395,4),(388,1),(388,2)):
            h=a.conditional(N,k,True)
            s=a.conditional(N,k,False)
            first,counts,left,right=a.match(h,s)
            self.assertEqual(counts,{k:1})
            if N==395:
                self.assertEqual(set(first),{F(k,12)})
                self.assertTrue(a.hard_test(left))
                if k==3:self.assertTrue(a.soft_test(right))
                else:self.assertTrue(a.hard_test(right))

    def test_comparison(self):
        for name in a.RULES:
            x,h,s=a.check(name)
            self.assertEqual(x,F(1,5))
            self.assertTrue(a.hard_test(h))
            self.assertTrue(a.soft_test(s))
            self.assertEqual(h[2],s[2])
            self.assertEqual(h[3],s[3])
            self.assertEqual(h[3],0)
        _,h,s=a.check('small')
        self.assertEqual(h[2],F(1,12500))
        self.assertEqual(s[0],F(2,125))
        _,h,s=a.check('window')
        self.assertEqual(h[2],F(1999,1000000))
        self.assertEqual(s[0],F(499,5000))

    def test_common_tilt(self):
        for N in (388,395):
            name='small' if N==388 else 'window'
            xold=F()
            for z in (F(1,3),F(1),F(5)):
                x,h,s=a.check(name,z)
                self.assertGreater(x,xold)
                xold=x
                self.assertTrue(a.hard_test(h))
        # This tests equality and the strictly soft side only. The theorem
        # uses a sufficiently small positive eps for hard-side stability.
        for z in (F(1),F(2)):
            for hard in (False,True):
                _,mu=a.law('window',hard,z,F(1,10**6))
                self.assertEqual(len(mu),4096)
            x,h,s=a.check('window',z,F(1,10**6))
            self.assertTrue(a.soft_test(s))

    def test_labels_and_support(self):
        for ge,n,minimum,labels,second in ((False,8500,5055740,(219,224,228),5081800),
                                           (True,68,6348693,(215,220,225),6444700)):
            d=b.visible_list(ge)
            self.assertEqual(len(d),n)
            self.assertEqual(d[0][1:],((5,6,7),labels))
            self.assertGreater(d[0][0],minimum**2)
            self.assertLess(d[0][0],(minimum+1)**2)
            self.assertGreater(d[1][0],second**2)
        for N in (388,395):
            L=b.lengths(N)
            self.assertEqual(len(L),68)
            self.assertEqual(tuple(map(min,zip(*L.values()))),(6,9))

    def test_triangle_separation(self):
        self.assertEqual(len(b.triangle_shapes()),1)
        for T,C in b.WINDOWS.items():
            (points,squares),=b.triangle_shapes(64000,C)
            self.assertEqual(points,tuple(((0,0,0),i+76)for i in T))
            self.assertTrue(all((c-1000)**2<d<(c+1000)**2 for c,d in zip(C,squares)))
            w=tuple(int(i in T)for i in range(12))
            self.assertEqual(a.grade3(w),(0,1600))
        D=b.diameters()
        self.assertEqual(len(D),68)
        self.assertLess(D[0][0],12383000**2)
        self.assertEqual(D[0][1:],((5,6,7),F(1,60)))
        self.assertGreater(D[1][0],12887000**2)
        for name,q in (('fixed',F(1,60)),('small',F(1,375))):
            for hard in (True,False):
                _,mu=a.law(name,hard)
                p=sum(v for w,v in mu.items()if any(all(w[i]for i in T)for T in b.WINDOWS))
                self.assertEqual(p,0 if hard else 4*q)
        self.assertEqual(tuple(b.sample95(d)for d in (60,375,15,F(375,4))),
                         (179,1122,44,280))


if __name__=='__main__':
    unittest.main()
