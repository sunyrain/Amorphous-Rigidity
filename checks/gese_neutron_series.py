"""Independent checks for the Bath 00426 composition projections."""
from collections import Counter
from math import cos, dist, fsum, pi, sin, sqrt
from pathlib import Path
from random import Random
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese_neutron_series as ns
from research import gese_neutron_diagnostics as diag


def sinc(t):
    return sin(t)/t if t else 1.


def radial(r):
    def core():
        return (1-(r/1.9)**2)*sinc(1.5*r)**10
    def arm(d):
        return sum(sinc(14*(r-b))**2*sinc(.5*(r-b))**4 for b in (d,-d))
    def gap(d):
        return sum(sinc(3.75*(r-b))**8 for b in (d,-d))
    def smear():
        return sum(sinc(6*(r-b))**2*sinc(3*(r-b))**6 for b in (2.90,-2.90))
    def polynomial(a,b):
        return 4*(r*r-a*a)*(b*b-r*r)/(b*b-a*a)**2
    return (core(),polynomial(2.75,3.35)*gap(3.05),polynomial(2.57,3.175)*smear(),
            (r*r-2.36**2)**2*gap(2.555),arm(2.37),arm(3.87),arm(5.50))


def independent():
    # Frequency support <= 30. Sample integrands in r at a frequency > 60.
    # The finite truncation of this independent estimate is not used as a proof.
    dr = pi/40
    r = [n*dr for n in range(1,14001)]
    cols = list(zip(*(radial(x) for x in r)))
    mass = [4*pi*dr*fsum(x*x*f for x,f in zip(r,col)) for col in cols]
    coeff = [0,0,0]+[1.05*m/mass[0] for m in mass[3:]]
    for m in [0,1,9,10,20,51,141,257,379,566,600]:
        if m:
            q = m/20
            z = [q*.05*2/pi*dr*x*sin(q*x) for x in r]
            w = [fsum(a*f for a,f in zip(z,col)) for col in cols]
        else:
            w = mass
        yield m,[y-c*w[0] for y,c in zip(w[1:],coeff[1:])]


class TestSeries(unittest.TestCase):
    def test_origin_and_assignments(self):
        raw = ns.read(6)
        s = ns.samples()
        self.assertEqual(len(s),19)
        self.assertEqual(len(ns.HOLDOUT),7)
        self.assertEqual(sum(z.instrument=='GEM' for z in s),12)
        self.assertAlmostEqual(s[4].rho,.0335899,7)
        self.assertAlmostEqual(s[4].x,.20016)
        self.assertEqual(s[4].label,'J')
        self.assertEqual(s[5].x,s[15].x)
        self.assertAlmostEqual(s[5].cn-s[15].cn,-.044)
        self.assertEqual(sum(z.first==6 for z in s),7)
        for z in s:
            ix = sorted({a.x for a in s}).index(z.x)
            for m in range(z.first,601):
                y = raw['Book21_'+z.label][m-6]
                self.assertAlmostEqual(y-ix/2-1,z.signal[m]/ns.S,11)

    def test_space_and_waveform(self):
        c = ns.Chords()
        kernels = [ns.signed_kernel(k) for k in ('gap','smear','long')]
        kernels.extend(c.kernel(i) for i in (474,774,1100))
        for m,row in independent():
            for j,(k,v) in enumerate(zip(kernels,row)):
                if m:
                    self.assertAlmostEqual(k.coeff[m]/ns.S,v,delta=2e-7)
                    self.assertAlmostEqual(diag.spectra(m/20)[j]/20,v,delta=2e-7)
                else:
                    self.assertAlmostEqual(k.mass,v,delta=2.e-6)
        for g in (0,475,774,1100):
            for m,(co,si) in enumerate(ns.phase(g)):
                self.assertAlmostEqual(co/ns.Z,cos(g*m/4000),delta=3e-14)
                self.assertAlmostEqual(si/ns.Z,sin(g*m/4000),delta=3e-14)

    def test_thermal_bounds(self):
        y = ns.smear_certificate()
        for i,(a,b) in enumerate([(2.18,2.615),(3.11,3.525)]):
            h = (b-a)/1000
            direct = h*fsum(x*radial(x)[2] for x in
                           (a+h*(j+.5) for j in range(1000)))
            self.assertAlmostEqual(direct,y[i],delta=5.e-7)
        for b in (2.35,2.375,3.35,3.36,3.39):
            for t in (.001,.11,.19,.22,.24):
                if b+t<=2.57 or b-t>=3.175:
                    continue
                n=501
                val = sum(radial(sqrt(b*b+t*t+2*b*t*(2*(j+.5)/n-1)))[2]
                          for j in range(n))/n
                self.assertLess(val,0.)

    def test_quad_and_projection(self):
        z = ns.samples()[4]
        self.assertLess(max(map(abs,diag.sample_projection(z,4))),3.e-5)
        for i in ns.HOLDOUT:
            a,b,r,n = ns.gap_result(ns.samples()[i])
            self.assertGreater(r,.0065)
            self.assertLess(n,r)
        self.assertGreater(ns.gap_result(z)[3],.06506)
        self.assertGreater(ns.gap_result(z,t=2)[2],.024)
        self.assertGreater(ns.gap_result(z,'smear')[2],.013)
        self.assertLess(ns.gap_result(z,'smear',t=2)[2],0)
        self.assertLess(ns.gap_result(ns.samples()[15],'smear')[2],0)
        lo,hi = ns.common_outer('gap')
        self.assertLess(lo,.075)
        self.assertGreater(hi,.232)
        lo,hi = ns.common_outer('smear')
        self.assertLess(lo,.029)
        self.assertGreater(hi,.157)

    def test_continuous_envelope(self):
        a,b=ns.pointwise_checks()
        self.assertGreater(a,.9855)
        self.assertGreater(b,1.15)
        for j in ns.CENTRAL:
            upper,need = ns.center_screen(j,2)
            self.assertGreater(need-upper,.022)
        self.assertGreater(ns.no_cut_bound(4,1)[0],.06346)
        self.assertGreater(ns.no_cut_bound(4,2)[0],.05646)
        self.assertGreater(ns.arm_limits(4,1,97/1500)[2],.06515)
        self.assertEqual(ns.phi_interval(4,1,.058),())
        self.assertEqual(ns.phi_interval(4,1,.065),(.068,.1454))
        self.assertEqual(ns.phi_interval(4,2,.065),(0.,.5037))
        self.assertEqual(ns.phi_interval(4,1,.065,.0015),(.0657,.1475))
        for dx,lo1,lo2 in [(.001,.06517,.05989),(.0015,.06507,.05978)]:
            xl,xh=.20016-dx,.20016+dx
            self.assertLess(388*xh/(1500*(1-xh)),ns.phi_interval(4,1,.065,dx)[0])
            A=2+10*xl
            for t,cut in enumerate((lo1,lo2),1):
                u=ns.arm_limits(4,t)[0]*((7.961+.244*xh)/(7.961+.244*.20116))**2
                self.assertGreater((A-(776/1500)*xl-u)/(65.5*A),cut*cut)

    def test_geometric_elimination(self):
        # Independent randomized check of the four-cycle identity and of
        # the concave penalty upper bound by V/a. Analytic proof in the note.
        rng = Random(6235)
        for _ in range(1000):
            pts = [[rng.uniform(-2,2) for _ in range(3)] for _ in range(4)]
            sides = sum(dist(pts[i],pts[(i+1)%4])**2 for i in range(4))
            diags = dist(pts[0],pts[2])**2+dist(pts[1],pts[3])**2
            self.assertLessEqual(diags,sides+1.e-12)
            d = rng.uniform(3.57,5.)
            V = rng.uniform(.1,.75)
            z = rng.uniform(0,.45)
            c = 2*2.43**2
            a = d*d-c-1/ns.KAPPA
            a = .5*(a+sqrt(a*a-4*c/ns.KAPPA))
            val = 2*z-2*ns.KAPPA*max(0,d*sqrt(z)-sqrt(c*z+.5*V))**2
            self.assertLessEqual(val,V/a+1.e-12)

    def test_walk_multiplicity(self):
        # Five Ge vertices, four arms each. Ge 0 and 1 share a pair.
        # Two links removed from a K5, with 01 and 23 doubled instead.
        edges = [(i,j) for i in range(5) for j in range(i+1,5)
                 if (i,j) not in [(0,2),(1,3)]]+[(0,1),(2,3)]
        neigh = {i:set() for i in range(5)}
        L = 5
        for a,b in edges:
            lo,hi = sorted((a,b))
            length = 1 if (lo,hi) in [(0,1),(2,3)] else 2
            for _ in range(length):
                neigh[L]={a}
                neigh[a].add(L)
                a,L=L,L+1
            neigh[a].add(b)
            neigh[b].add(a)
        paths = Counter((i,j) for neighbors in neigh.values()
                        for i in neighbors for j in neighbors if i!=j)
        self.assertEqual(Counter(map(len,neigh.values())),{4:5,2:16})
        self.assertEqual(sum(paths.values()),2*len(neigh)+10*5)
        self.assertEqual(sum(paths.values())-len(paths),4*2)
        self.assertEqual(max(paths.values()),2)
        self.assertTrue(all(j not in neigh[i] for (i,j) in paths))


if __name__ == '__main__':
    unittest.main()
