"""Exact and numerical cross-checks for the worked torsion example."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import periodic_bounds as pb


class Energy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out=pb.readfile(verbose=False)
        with (pb.c.DATA/'energy.csv').open() as fp:
            cls.rows=list(csv.DictReader(fp))

    def test_crossing(self):
        self.assertEqual(len(self.out),14)
        self.assertEqual(sum(len(v[1]) for v in self.out.values()),70)
        for n,sign,target in [(6,1,"0.000184680"),(5,-1,"0.0000106690"),
                               (4,1,"0.000151546"),(1,-1,"0.000184423")]:
            a,b=self.out['000100',n][0]
            x,y=self.out['000000',n][0]
            for diff in (a-y,b-x):
                self.assertGreater(sign*diff,0)
                self.assertLess(abs(sign*diff-F(target)),F(1,10**9))

    def test_trials_and_finite_precision(self):
        self.assertEqual(len(self.rows),121)
        seen=set()
        for r in self.rows:
            key=(r['code'],float(r['torsion']))
            self.assertNotIn(key,seen)
            seen.add(key)
            self.assertLess(float(r['force_norm']),1e-7)
            self.assertGreater(float(r['eig1']),-1e-13)
            self.assertEqual(float(r['angular']),1.)
            for code,n in pb.CASES:
                if key!=(code,10.**(-n)):continue
                interval,items=self.out[code,n]
                for name,(x,y) in zip(['Gmean','Gxy','Gyz','Gzx'],[interval,*items[:3]]):
                    self.assertLess(y-x,F(1,10**18))
                    self.assertLess(abs(float(r[name])-float(y)),1e-12)
        self.assertTrue(all((code,10.**(-n)) in seen for code,n in pb.CASES))

    def test_ratios(self):
        for n,x in [(6,'2.845'),(4,'1.725'),(2,'1.127')]:
            a,b=self.out['222000',n][0]
            l,r=self.out['111000',n][0]
            self.assertGreater(a/r,F(x)-F(1,2000))
            self.assertLess(b/l,F(x)+F(1,2000))

    def test_torsion_derivative(self):
        # Differentiate atan2(sqrt(H) h.(x cross y), H x.y-(h.x)(h.y)).
        # Compare every component without computing square roots.
        dp,cp=pb.dot,pb.cross
        count=0
        for code in {c for c,n in pb.CASES}:
            g,b=pb.c.atom_graph(*pb.pg.getrules(code))
            for parts,den,weak in pb.terms(g,b,pb.pg.coordinates(code)):
                if not weak:continue
                (_,_,x,a),(_,_,h,d),(_,_,y,r)=parts
                H=dp(h,h)
                L=dp(h,cp(x,y))
                W=H*dp(x,y)-dp(h,x)*dp(h,y)
                prod=W*W+H*L*L
                self.assertEqual(den,H*prod**2)
                for axis in range(3):
                    for k in range(3):
                        u,v,w=[tuple(int(j==k and axis==i) for j in range(3)) for i in range(3)]
                        h1=2*dp(h,v)
                        l1=dp(v,cp(x,y))+dp(h,cp(u,y))+dp(h,cp(x,w))
                        w1=h1*dp(x,y)+H*(dp(u,y)+dp(x,w))
                        w1-=(dp(v,x)+dp(h,u))*dp(h,y)+dp(h,x)*(dp(v,y)+dp(h,w))
                        self.assertEqual((a,d,r)[axis][k],
                                   W*(H*l1+h1*L//2)-H*L*w1)
                count+=1
        self.assertEqual(count,4310)


if __name__=="__main__":
    unittest.main()
