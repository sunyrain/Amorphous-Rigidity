"""Chemical, direction, support and composition tests for theorem R4."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import pair_routing_onset as o


class RoutingOnset(unittest.TestCase):
    def test_integer_laws(self):
        g=o.check_base()
        self.assertEqual({int(720*v):n for v,n in g.items()},
                         {3:8,6:14,9:8,12:6,20:6,26:6,32:6})
        kinds=((0,0,21),(0,0,12),(0,1,2),(0,1,20),(1,1,10),(1,1,1))
        for hard,target in ((True,(192,0,108,276,144,0)),(False,(120,72,36,348,72,72))):
            z=Counter()
            d=o.base(hard)
            self.assertEqual(len(d),54)
            for w,p in d.items():
                z[tuple(sorted(o.pr.tags(w)))]+=720*p
            self.assertEqual(tuple(z[k]for k in kinds),target)
            for i in range(3):
                self.assertEqual(sum(p for w,p in d.items() if w[4*i+2] and w[4*i+3]),F(1,20))

    def test_mask_polynomials(self):
        o.rational_tests()
        for t in (F(1,10**10),F(1,99),F(1,2),F(1)):
            j=o.closed_counts(True,t)
            self.assertEqual(j[0],0)
            self.assertGreaterEqual((j[2]+2*j[3])/2,t)
        for hard in (True,False):
            for t in (F(-1),F(-1,10),F(-1,10**10)):
                self.assertTrue(o.pr.soft_test(o.closed_counts(hard,t)))

    def test_planar_boundary(self):
        lo,hi=o.cycle_constants()
        self.assertGreater(lo,F(1,12))
        self.assertLess(hi,30)
        coords=tuple(product(range(3),repeat=2))
        for bits in product((0,1),repeat=len(coords)):
            A={p for p,b in zip(coords,bits)if b}
            h,M=o.predecessor_counts(A)
            self.assertEqual(sum(h.values()),1)
            self.assertEqual(sum(i*v for i,v in h.items()),len(A))
            self.assertEqual(sum((i-len(A))**2*v for i,v in h.items()),F(2*M,9))
            self.assertGreaterEqual(M*M,len(A))

    def test_cut_generating_functions(self):
        # Reconstruct the law of the two originally closed directions
        # conditional on the primary one, retaining their axis order.
        c=Counter()
        for w,p in o.base(True).items():
            dirs=o.pr.directions(w)
            primary,=(i for i,x in enumerate(dirs)if o.pr.cs.through(x))
            rest=tuple(sum(x[2:])for i,x in enumerate(dirs)if i!=primary)
            c[primary,rest]+=3*p
        for i in range(3):
            self.assertEqual([c[i,g]for g in product((0,1),repeat=2)],
                             [F(x,15)for x in (4,4,4,3)])
        for t in (F(0),F(1,1000),F(1,3),F(1)):
            j=o.closed_counts(True,t)
            for z in (F(0),F(1,7),F(1,2),F(1)):
                a,b=o.primary_choices(t,z)
                self.assertEqual(a,j[1]+(1+z)*j[2]/2+z*j[3])
                self.assertEqual(b,j[1]+z*j[2]+z*z*j[3])
                lo,hi=o.cycle_pgf(t,z)
                self.assertTrue(0<=lo<=hi<=b<=1)
        for n,lo,hi in ((10**6,5429,5432),(10**4,53346,53503),
                        (1000,161658,163035),(100,446177,455140)):
            a,b=o.cycle_fraction(F(1,n))
            self.assertLess(F(lo,10**6),a)
            self.assertLess(b,F(hi,10**6))
        self.assertEqual([o.dilute_mass(k)for k in range(1,5)],
                         [F(1,2),F(1,8),F(1,16),F(5,128)])
        self.assertEqual(o.cycle_fraction(F(0)),(0,0))
        self.assertEqual(o.cycle_fraction(F(1)),(1,1))

    def test_directed_survival(self):
        p,q,a,b,c,m,g=o.directed_data(F(1,1000))
        self.assertTrue(F(14670,10**6)<b<=c<F(14677,10**6))
        self.assertTrue(F(1234,10**6)<g<F(1235,10**6))
        self.assertTrue(270<m<271)
        for t in (F(1,10**7),F(1,1000),F(1,10),F(3,4),F(1)):
            h=o.closed_counts(True,t)
            p,q,a,b,c,m,g=o.directed_data(t)
            self.assertTrue(0<g<=c<=1 and 0<b<=c)
            self.assertEqual(p,(1+h[2]+2*h[3])/3)
            self.assertEqual(q,(2+h[2]+h[3])/3)
            self.assertEqual((1-a)*m/6,F(1,9))
            self.assertEqual(g*m*a,F(1,3))
        self.assertEqual(o.directed_data(F(1))[3:],(1,1,1,1))

    def test_path_second_moment(self):
        # Brute force backward pairs of directed path words. The paths
        # finish at 0, and have the same origin at step k iff the reversed
        # partial displacement AFTER appending those arrows coincides.
        t=F(1,10)
        a=o.directed_data(t)[2]
        moments=o.two_walkers(t,4)
        for m,(ret,theory)in enumerate(moments):
            observed=F()
            for u in product(range(3),repeat=m):
                for v in product(range(3),repeat=m):
                    w=[0,0,0]
                    x=F(1)
                    for i,j in zip(u,v):
                        w[i]+=1
                        w[j]-=1
                        if any(w):x*=F(1,9)
                        elif i==j:x*=a/3
                        else:x*=(1-a)/6
                    observed+=x
            self.assertEqual(theory,observed)

    def test_thinning_filling(self):
        # Independent audit by literal enumeration of all flip subsets.
        for t in (F(-1,3),F(1,5)):
            a,b=(o.full_counts(h,t)for h in (True,False))
            x,y=(o.pr.statistics(d)for d in (a,b))
            self.assertEqual(x[:4],y[:4])
            self.assertEqual(set(x[0]),{(395*o.composition(t)-76)/12})
            for hard,d,r in ((True,a,x),(False,b,y)):
                self.assertEqual(sum(d.values()),1)
                p=o.closed_counts(hard,t)
                self.assertEqual(tuple(p[k] for k in range(4)),tuple(r[-1][k]for k in range(4)))
                iso=sum(v for w,v in d.items()if not any(w[2:4]))
                self.assertEqual(395-320+18*iso+6*max(0,1-sum(k*v for k,v in p.items())),
                                 o.nullity(hard,t))
            # An explicit measured Ge triple, not labels inferred from a pair.
            def triple(d):
                return sum(v for w,v in d.items()if all(w[5:8]))
            self.assertEqual(triple(b)-triple(a),(1-abs(t))**3/60)

    def test_endpoints(self):
        t0,t1=F(147,100000),F(9302,100000)
        self.assertTrue(o.pr.soft_test(o.closed_counts(False,t0)))
        self.assertTrue(o.bernoulli_bound(o.closed_counts(False,t1)))
        self.assertTrue(all(v>F(q,10**6) for v,q in zip(o.mass_tails(False,t1),
                            (958468,358560,42146))))
        self.assertLess(F(20003349,10**8),o.composition(t0))
        self.assertLess(o.composition(t1),F(20211945,10**8))
        self.assertEqual(o.composition(0),F(1,5))
        self.assertEqual(o.nullity(True,0),F(849,10))
        self.assertEqual(o.nullity(False,0),F(171,2))
        for a in (F(0),F(1,20),F(3,4),F(1)):
            self.assertEqual(o.nullity(False,-a)-o.nullity(True,-a),F(3,5)*(1-a)**3)


if __name__=='__main__':
    unittest.main()
