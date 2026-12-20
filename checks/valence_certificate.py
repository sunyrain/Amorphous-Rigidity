"""Independent checks on the capacity reduction, incidence and inverse bounds."""
from pathlib import Path
from itertools import combinations,product
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import valence_certificate as v


class ValenceTests(unittest.TestCase):
    def test_tiny_barriers_by_exhaustion(self):
        # A triangle under capacity 1 needs a parity correction.
        cap=(1,1,1)
        pairs=[(0,0,1),(0,1,2),(0,0,2)]
        self.assertEqual(v.barrier_limit(pairs,[],cap),(1,0,1))
        for count in range(4):
            for short in combinations(pairs,count):
                best=0
                for choice in product(range(2),repeat=count):
                    used=[0]*3
                    for (_,i,j),y in zip(short,choice):
                        used[i]+=y
                        used[j]+=y
                    if max(used)<=1:
                        best=max(best,sum(choice))
                size=3+2*count
                ub=min(v.barrier_limit(short,[j for j,b in enumerate(mask) if b],cap)[0]
                       for mask in product(range(2),repeat=size))
                self.assertEqual(ub,best)

    def test_profile_against_definition(self):
        limits={0:0,4:1,9:2,17:4}
        self.assertEqual(v.lower_profile(21,limits),
                         [max([abs(j-v.M)]+[v.M+i-2*t-abs(j-i)
                                           for i,t in limits.items()]) for j in range(22)])

    def test_periodic_images_direct(self):
        x=v.centres()
        for a,box in enumerate(v.BOXES):
            ps=v.candidates(a)
            for r,i,j in ps[::97]:
                self.assertEqual(r,min(sum((s-t+h*b)**2 for s,t,h,b in zip(x[i],x[j],d,box))
                                  for d in product(range(-1,2),repeat=3)))
            for i,t in [(202,3),(1321,2)]:
                r=sorted(v.length_gain(i,j,box)[0] for j in range(v.N)
                         if i!=j and max(i,j)>=600)
                self.assertEqual(r[t],16597140870957 if i==202 else 4795856822369)

    def test_complete_witnesses(self):
        for a in range(2):
            opt,upper,triangle,R=v.check(a)
            self.assertEqual([(k,p) for k,p,*_ in opt],[(3675,2831),(3679,2833),(3681,2834)])
            self.assertTrue(all(3600+k-2*p==1613 for k,p,*_ in opt))
            self.assertEqual(upper[3042],(2424,3494,5846))
            self.assertEqual([p[0] for j,p in triangle],[2423]*3)
            self.assertEqual(R,16597140870957)

    def test_displacement_bounds(self):
        for a in range(2):
            for c,b,target in ((2430000,250982,323),(2750000,162520,194)):
                first,R,cost,rms,counts=v.deformation(a,c)
                self.assertEqual(first,(4795856822369,1321))
                # R^0.5 - first^0.5 > 1.8840 million micro-A.
                self.assertGreater(v.isqrt(R)-v.isqrt(first[0])-1,1884000)
                self.assertGreaterEqual(counts[100000],target)
                val,lower=v.displacement_dual(a,c)
                self.assertGreaterEqual(lower,b)
                self.assertGreater(lower,rms)
                self.assertGreaterEqual(val,12*v.N*b*b)


if __name__=='__main__':
    unittest.main()
