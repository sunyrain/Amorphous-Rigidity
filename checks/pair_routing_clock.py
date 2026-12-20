"""Rational audits for the clock family and the soft-side Green function."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import factorial
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import pair_routing_clock as c


def step(x,i):
    return tuple(a+int(j==i)for j,a in enumerate(x))


def walk(m):
    h=Counter()
    for u in product(range(3),repeat=m):
        x=(0,0,0)
        for i in u:x=step(x,i)
        h[x]+=F(1,3**m)
    return h


class Clock(unittest.TestCase):
    def test_common_table(self):
        h,s=c.check_thresholds()
        self.assertEqual((len(h),len(s)),(130,100))
        self.assertEqual(c.count_history(h),c.count_history(s))
        for y in (h,s):
            for i in range(12):
                self.assertEqual(c.restricted(y,(i,)),{(0,):F(29,40),(1,):F(1,4),(2,):F(1,40)})
        for hard,mu in ((True,h),(False,s)):
            base=Counter()
            for (w,m),p in mu.items():base[w]+=p
            self.assertEqual(base,c.ro.base(hard))
            tags=c.late_tags(hard)
            for k,p in tags.items():
                for v in permutations(k):self.assertEqual(tags[v],p)
            for i in range(3):
                pair=sum(p for (w,m),p in mu.items()if all(c.final(w,m)[4*i+2:4*i+4]))
                self.assertEqual(pair,F(1,20)+F(1,30))

    def test_support_separation(self):
        D,n=c.support()
        self.assertEqual((len(D),n),(80,384))
        old=set()
        for T in combinations(range(12),3):
            w=tuple(int(i in T)for i in range(12))
            a,b=c.pr.grade3(w)
            if a!=b or c.groups(w)==(0,2,10):old.add(T)
        self.assertEqual(old,D)
        for ge,k in ((False,5055740),(True,6348693)):
            d=c.rm.visible_list(ge,D)[0]
            self.assertGreater(d[0],k*k)
            self.assertEqual(d[1],(5,6,7))
        d=c.rm.lengths(396,changed=D)
        self.assertEqual(len(d),80)
        self.assertEqual(tuple(map(min,zip(*d.values()))),(6,9))
        self.assertEqual(sum(len(g) for g in c.pr.cs.geometry().composition(396))+250,396)

    def test_exact_threshold(self):
        for z,r in product((F(0),F(1,3),F(2,3),F(1)),repeat=2):
            x,j,T=c.stage(z,r)
            self.assertEqual(396*x-79,F(3,10)*r)
            self.assertEqual((79+F(3,10)*z)/396,x-18*(r/40-T)/396)
            self.assertEqual(j[0],max(0,z-r)/F(10))
            self.assertEqual(j[2],max(0,r-z)/F(10))
            self.assertEqual(j[3],0)
            self.assertEqual(c.pr.hard_test(j),z<r)
            self.assertEqual(c.pr.soft_test(j),z>r)
        for z,T,nu in ((F(0),F(1,180),857),(F(2,3),F(1,60),857),(F(1),F(1,45),859)):
            x,j,t=c.stage(z,F(2,3))
            self.assertEqual(x,F(1,5))
            self.assertEqual(T,t)
            self.assertEqual(76+18*(F(11,20)-F(2,180))+6*j[0],F(nu,10))
            self.assertEqual(c.modes(z,F(2,3)),F(nu,10))

    def test_three_way_classifier(self):
        c.triple_audit()
        for exact in (False,True):
            h,m,s=c.sampling_risks(exact)
            self.assertTrue(0<h<F(5,10**6))
            self.assertTrue(F(47,1000)<m<F(49,1000))
            self.assertTrue(F(47,1000)<s<F(49,1000))

    def test_second_exit(self):
        for hard in (True,False):
            joint=Counter()
            for (w,m),p in c.table(hard).items():
                def mask(w):
                    return tuple(k for k,y in enumerate(c.pr.directions(w))if c.pr.cs.through(y))
                u,v=mask(w),mask(c.final(w,m))
                joint[u,v]+=p
            if hard:
                self.assertEqual(len(joint),9)
                for (u,v),p in joint.items():
                    self.assertEqual(len(u),1)
                    self.assertTrue(set(u)<=set(v))
                    self.assertEqual(p,F(3,10)if u==v else F(1,60))
            else:
                self.assertEqual(len(joint),6)
                for (u,v),p in joint.items():
                    self.assertEqual(len(v),1)
                    self.assertTrue(set(u)<=set(v))
                    self.assertEqual(p,F(3,10)if u==v else F(1,30))

    def test_return_generating_coefficients(self):
        # For two independent walks at equal height the sum over all
        # separations of first-meeting probabilities has generating
        # function 1 / ((1-v) G(v)). Verify by direct killed walk counts.
        zero=(0,0,0)
        G=[]
        first=[]
        # The range of a symmetric walk grows iff its latest step
        # visited a new site, with probability equal to no return yet.
        alive={zero:F(1)}
        for m in range(7):
            G.append(sum(p*p for p in walk(m).values()))
            first.append(sum(alive.values()))
            self.assertEqual(sum(G[k]*first[m-k] for k in range(m+1)),1)
            alive2=Counter()
            for x,p in alive.items():
                for i,j in product(range(3),repeat=2):
                    y=tuple(a+int(k==i)-int(k==j)for k,a in enumerate(x))
                    if y!=zero:alive2[y]+=p/9
            alive=alive2
            expected=sum(F(factorial(m)**2,9**m*(factorial(i)*factorial(j)*factorial(m-i-j))**2)
                         for i in range(m+1) for j in range(m+1-i))
            self.assertEqual(expected,G[-1])
            self.assertEqual(expected,c.return_coeff(m))


if __name__=='__main__':
    unittest.main()
