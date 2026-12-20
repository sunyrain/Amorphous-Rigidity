"""Recheck the Ge-Se observations with interval and combinatorial tests."""
import csv
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import random
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese_evidence as g
from research import gese_evidence_atoms as atoms


class UltrasonicSeries(unittest.TestCase):
    def test_units_and_tabulated_velocities(self):
        for t,(vl,vt,rho,m,h,g0,e) in g.YUN.items():
            for v,value,dv in ((vl,m,Q('.05')),(vt,g0,Q('.005'))):
                # Check consistency allowing velocity rounding at 0.01 km/s,
                # independently of the much larger nominal ±0.02.
                self.assertLessEqual(rho*(v-Q(".005"))**2,value/10+dv)
                self.assertGreaterEqual(rho*(v+Q(".005"))**2,value/10-dv)

    def test_composition_differences(self):
        a,b,c=map(g.yun,[18,20,22])
        d=g.diffbox(b,c)
        self.assertEqual((d.lo,d.hi),(Q(".31"),Q("1.17")))
        self.assertEqual(d.m/b.m,Q(37,260))
        q=g.second(a,b,c)
        self.assertEqual((q.lo,q.hi),(Q("-.30"),Q("1.34")))
        self.assertEqual(q.m/q.h,Q(26,41))
        self.assertEqual(g.line_window([a,b,c])[0],q.m/q.h)

    def test_sharp_three_sample_detection_boundary(self):
        # At the separation limit construct identical observations from
        # a smooth model and a kink. A free affine term aligns the triples.
        h,d=Q(2),Q(".26")
        for delta in [Q(0),Q(1)]:
            for curvature in [Q(0),Q(".01")]:
                e=(d*(h-delta)/2-curvature*h*h)/4
                self.assertGreater(e,0)
                if not curvature:
                    self.assertEqual(e,Q(".065") if not delta else Q(".0325"))
                xs=(-h,0,h)
                smooth=[curvature*x*x/2+(e if x else -e) for x in xs]
                kink=[-curvature*x*x/2+d*g.step(x-delta)-(e if x else -e) for x in xs]
                a=smooth[1]-kink[1]
                b=(smooth[-1]-kink[-1]-a)/h
                self.assertEqual(smooth,[a+b*x+y for x,y in zip(xs,kink)])

    def test_two_models_same_data(self):
        rows=list(map(g.yun,[15,18,20,22,26]))
        g.witnesses(rows)
        self.assertEqual(g.line_window(rows),(Q(84,97),Q(".155"),Q(".194")))
        for j in range(81):
            tau=18+Q(j,20)
            self.assertTrue(g.compatible(rows,lambda t:Q("5.39")+Q(".16")*(t-20)
                     +Q(".035")*(g.step(t-tau)-g.step(20-tau))))

    def test_exact_kink_share(self):
        rows=list(map(g.yun,[15,18,20,22,26]))
        self.assertEqual(g.local_share(rows),(Q("5.275"),Q(".097"),Q(".2175"),
                                               Q(".1205"),Q(241,435)))
        self.assertEqual(g.hinge_window(rows,20),(0,Q(241,2000)))
        self.assertEqual(g.hinge_window(rows[1:4],20),(0,Q(117,200)))
        expanded=[g.yun(z.x,extra=Q(".01")) for z in rows]
        self.assertEqual(g.local_share(expanded)[-1],Q(263,445))

    def test_window_sensitivity(self):
        a,b,c,d,e,f,h=map(g.yun,[10,15,18,20,22,26,28])
        self.assertIsNone(g.hinge_window([a,b,c,d,e,f],20))
        self.assertIsNone(g.hinge_window([b,c,d,e,f,h],20))
        self.assertGreater(e.lo,(3*d.hi+h.hi)/4)
        self.assertGreater(g.line_window([a,b,c,d,e,f])[0],1)
        self.assertGreater(g.line_window([b,c,d,e,f,h])[0],1)

    def test_bridge_sign_robustness(self):
        for v in (Q(".02"),Q(".025")):
            for t in (10,15,18,20,30):
                c,p,(part,lb)=g.contrast(t,v)
                self.assertGreater(c.lo,0)
                self.assertGreater(p[0],0)
                self.assertEqual(part,"K")
                self.assertGreater(lb,0)
            c,p,(part,lb)=g.contrast(26,v)
            self.assertLess(c.hi,0)
            self.assertLess(p[1],0)
            self.assertEqual(part,"G")
            self.assertGreater(lb,0)
        self.assertEqual(g.contrast(22)[2][0],"-")
        self.assertEqual(g.contrast(28)[2][0],"-")

    def test_yang_digits(self):
        self.assertEqual(len(g.yang()),9)
        self.assertAlmostEqual(float(g.yang()[2].m),5.4896,4)
        for px in range(3):
            z=g.yang(px)
            self.assertLess(g.line_window(z[:5])[0],1)
            self.assertGreater(g.slope(z[5],z[8])[0],g.slope(z[2],z[4])[1])
            self.assertIsNone(g.hinge_window(z,20))
            a,b=g.hinge_window(z,Q(100,3))
            self.assertTrue(0<a<Q(".284")<b)
        self.assertIsNotNone(g.hinge_window(g.yang(3),20))


class CutoffTests(unittest.TestCase):
    def test_interval_algorithm_against_brute_force_including_ties(self):
        rng=random.Random(20261219)
        for _ in range(40):
            stars=[]
            for i in range(13):
                s=rng.randrange(2)
                z=2+2*s
                hom,het=[sorted(rng.choices(range(1,7),k=z+1)) for _ in range(2)]
                stars.append((s,z,hom,het))
            one,tri=atoms.optimize(stars)
            self.assertEqual(one[0],max(atoms.valence(stars,a,a,a) for a in range(7)))
            self.assertEqual(tri[0],max(atoms.valence(stars,*abc)
                               for abc in product(range(7),repeat=3)))
            self.assertEqual(tri[0],atoms.valence(stars,*tri[1:]))

    def test_trajectory_summary(self):
        self.assertEqual(sha256(atoms.DATA.read_bytes()).hexdigest(),
                         "cbc4a3ab0d243ba5e295b7154c3779f8ca58d74a15b4b7504992ce3776b05951")
        with atoms.DATA.open() as f:
            data=list(csv.DictReader(f))
        self.assertEqual(len(data),72)
        ref={"Ge40Se60":(19,4608,1836,2730),"Ge50Se50":(15,4032,2016,2573),
             "Ge60Se40":(38,4608,2772,2870)}
        for name,(count,n,ge,least) in ref.items():
            rows=[{k:int(v) for k,v in r.items() if k!="label"} for r in data if r["label"]==name]
            self.assertEqual([r['frame'] for r in rows],list(range(1,count+1)))
            self.assertEqual(min(r['wrong3'] for r in rows),least)
            for r in rows:
                self.assertEqual((r["n"],r["Ge"]),(n,ge))
                self.assertLessEqual(r['wrong3'],r['wrong1'])
                self.assertLessEqual(r['wrong1'],min(r['w2900'],r['w3000'],r['w3100']))
                self.assertLessEqual(r['n0']+r['n1'],r['w3000'])
                self.assertTrue(r['m2900']<r['m3000']<r['m3100'])


if __name__=="__main__":
    unittest.main()
