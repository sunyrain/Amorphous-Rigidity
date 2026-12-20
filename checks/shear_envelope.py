"""Independent checks on the energy-slope enclosures and continuum comparisons."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import shear_envelope as e
from research import periodic_bounds as pb
s=e.a.p


class Shear(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.X=e.read()

    def test_agreement(self):
        G=pb.readfile(verbose=False)
        cnt=0
        for (code,k),(energy,_) in G.items():
            if code not in e.a.pg.DUO:continue
            a,b,l,r=self.X[0,code][F(1,10**k)]
            self.assertLessEqual(max(energy[0],a),min(energy[1],b))
            cnt+=1
        self.assertEqual(cnt,8)

    def test_monotone_concave(self):
        self.assertEqual(sum(map(len,self.X.values())),88)
        for d in self.X.values():
            prev=F(0)
            for t in sorted(x for x in d if x):
                a,b,l,r=d[t]
                c,g,L,R=d[prev]
                self.assertLess(g,a)
                self.assertGreater((a-g)/(t-prev),r/t)
                if prev:self.assertGreater(L/prev,(b-c)/(t-prev))
                prev=t

    def test_cover(self):
        self.assertEqual(e.compare(self.X,0,False),([14,15,44,38],19))
        self.assertEqual(e.compare(self.X,1,False),([17,44,29],11))

    def test_scalar_elimination(self):
        # Cost (2u+3)^2 + x (u-1)^2. The five probe values are doubled.
        x=F(3,7)
        h=s.assemble(1,[([(0,2)],[6]*5,1,False),([(0,1)],[-2]*5,1,True)],x)
        energy,w=s.solve(h,1,True)
        f=100*x/(4+x)
        z=2*(x-6)/(4+x)
        for (a,r),vec in zip(energy,w):
            self.assertLessEqual(abs(a-f*s.UNIT),r)
            u,b=vec[0]
            self.assertLessEqual(abs(u-z*s.UNIT),b)

    def test_primal_dual(self):
        # Two scalar relaxation channels plus a fixed residual.
        def f(x):
            return x/(2+x)+4*x/(9+x)+F(1,33)
        def slope(x):
            return 2/(2+x)**2+36/(9+x)**2
        db={x:(f(x),f(x),x*slope(x),x*slope(x)) for x in map(F,[1,2,4,8,16])}
        G=e.Envelope(db)
        for t in [F(3,8),F(13,3),F(31,2)]:
            # Use three anchors: the residual span in this toy example has
            # dimension at most three, so four would be linearly dependent.
            X=e.nearby(db,t,3)
            gr=e.gram(X,db)
            A,B=e.coefficients(gr,X,t,False)
            C,D=e.coefficients(gr,X,t,True)
            self.assertGreaterEqual(D,0)
            for x in [t/2,t,2*t]:
                self.assertLessEqual(C-D/x,f(x))
                self.assertLessEqual(f(x),A+B*x)
            self.assertLess(A+B*t-C+D/t,F(1,10**20))

    def test_ball_bounds(self):
        rng=Random(9951)
        D=s.UNIT
        for _ in range(120):
            x,y,z=[(rng.randint(-2*D,2*D),rng.randrange(D//3)) for k in range(3)]
            z=(abs(z[0])+D,z[1])
            a,b=s.ratio(x,z)
            p,q=s.minus(y,x,z)
            for j in (-1,1):
                for k in (-1,1):
                    X=x[0]+x[1]*j
                    Z=z[0]+z[1]*k
                    self.assertLessEqual(abs(a*Z-X*D),b*Z)
                    self.assertLessEqual(abs((p-y[0])*D+X*Z)+D*y[1],q*D)


if __name__=='__main__':
    unittest.main()
