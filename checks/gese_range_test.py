"""Offline checks for the GeSe4 intermediate-range diagnostics."""
import sys
import unittest
from math import exp, fsum, pi, sin
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese_range_test as t


def quadrature(f,a,b,n=4096):
    d=(b-a)/n
    return d/3*fsum(f(a+d*i)*(1 if i in (0,n) else 4 if i%2 else 2)
                    for i in range(n+1))


class RangeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cells=[t.near(k,t.pg.PAIR) for k in t.pg.DUO]
        cls.recip=[t.harmonics(k,t.pg.PAIR) for k in t.pg.DUO]

    def test_archive_and_change_of_basis(self):
        self.assertEqual(len(t.measurements()),464)
        self.assertEqual(len(t.raw_fz()),464)
        self.assertLess(max(t.validate_fz()),9.e-8)
        for q in t.FREQ+t.HELD:
            obs=t.estimate("band",q,t.BAND)
            split=t.split([x[0] for x in obs])
            fz=t.split_measured(q,t.BAND)
            for a,(b,e) in zip(split,fz):
                self.assertLess(abs(a-b),1.e-8)
                self.assertGreater(e,0)
            self.assertEqual(obs[0][-1],0.)
        self.assertGreater(min(t.HELD)-max(t.FREQ),2*t.BAND)

    def test_compact_window_transforms(self):
        for c,h,m in [(1.,.6,2),(2.,.6,2),(7.625,1.125,3)]:
            w=lambda x:t.taper(x-c,h,m)
            d=quadrature(lambda x:x*x*w(x),c-h,c+h)
            self.assertAlmostEqual(d,t.second(c,h,m),places=10)
            for k in (.35,pi/h,2*pi/h,3*pi/h,23.5,29.,41.15):
                y=quadrature(lambda x:x*w(x)*sin(k*x),c-h,c+h)
                self.assertAlmostEqual(y,t.sine_moment(k,c,h,m),places=10)

    def test_small_core_and_omitted_frequencies(self):
        for k in (.35,.55,10.,23.5,23.55,30.,67.):
            z=quadrature(lambda r:r*(1-r/.3)**3*sin(k*r),0,.30)
            self.assertAlmostEqual(2*t.STEP*k*z/pi,t.core_weight(k),places=11)
        for c,h in t.SHELL:
            self.assertLess(t.high_threshold(c,h),.04)
            for n in list(range(1,7))+list(range(471,4000,7)):
                k=n*t.STEP
                self.assertGreater(t.shell_weight(k,c,h)+.04*t.core_weight(k),0.)

    def test_integer_enclosures(self):
        nominal,e,a=t.dual_certificate()
        self.assertLess(max(z.hi-z.lo for z in (nominal,e,a)),t.SCALE//10**11)
        for box,x in zip((nominal,e,a),t.dual(*t.SHELL[1])):
            self.assertAlmostEqual(box.midpoint(),x,11)
        bound=nominal-5*e-a/50
        for code,cell in zip(t.pg.DUO,self.cells):
            y=t.cell_certificate(code)
            self.assertLess(y.hi,bound.lo)
            self.assertAlmostEqual(t.shell_cell(cell,*t.SHELL[1])[0],y.midpoint(),11)

    def test_discrete_sampling_alias(self):
        period=2*pi/t.STEP
        for q in t.FREQ+t.HELD:
            c0,c1=t.alias_band(q,t.BAND)
            self.assertLess(c0,8.24e-6)
            self.assertLess(c1,.411)
            for r in (.42,3.01,8.42,40.,period-.3,period+5.):
                discrete=fsum(t.band_weight(k,q,t.BAND)*sin(k*r)/k
                              for k,v,e in t.measurements())
                periodic=fsum((r+j*period)*t.band_pair(abs(r+j*period),q,t.BAND)
                              for j in range(-40,41))
                self.assertAlmostEqual(discrete,periodic,places=10)

    def test_all_reciprocal_shells_and_fixed_ge(self):
        a,b=self.recip
        self.assertEqual(a[0],b[0])
        self.assertEqual(len(a[1]),len(b[1]))
        for (k,m,x),(l,n,y) in zip(a[1],b[1]):
            self.assertEqual((k,m),(l,n))
            self.assertAlmostEqual(t.split(x)[0],t.split(y)[0],places=12)
            for v in (x,y):
                self.assertGreaterEqual(v[0]*v[1]-v[2]*v[2],-1.e-14)
        for q,num in zip(t.FREQ,(25,52)):
            for s in self.recip:
                v,n,z=t.reciprocal_cell(s,q,.6)
                self.assertEqual(z,num)
                self.assertLess(abs(n-1),.00011)

    def test_band_and_half_box(self):
        for q,want in zip(t.FREQ,((.34657533,.35148525),(1.14505984,1.13502167))):
            for s,p,x in zip(self.recip,self.cells,want):
                v,m,n=t.reciprocal_cell(s,q,.60)
                self.assertAlmostEqual(v[0],x,7)
                half=t.local_band(p,q,.60,11.22435)
                self.assertLess(abs(v[0]-half[0]),.0043)
        for h in (.4,.5,.6,.65):
            y=t.estimate("band",1.,h)[0][0]
            self.assertTrue(all(t.reciprocal_cell(s,1.,h)[0][0]<y-.06 for s in self.recip))

    def test_monotone_damping_bound(self):
        for q in t.FREQ:
            h=t.BAND
            a=q-h
            for b in [q-.314,q,q+.101,q+h]:
                p=quadrature(lambda k:k*k*t.taper(k-q,h,2),a,b)/t.second(q,h,2)
                self.assertAlmostEqual(t.radial_probability(b,q,h),p,places=11)
            for spectrum in self.recip:
                lo,hi=t.damping_bounds(spectrum,q,h)
                los,his=t.damping_bounds(spectrum,q,h,True)
                self.assertLessEqual(los,lo)
                self.assertGreaterEqual(his,hi)
                dk,shells=spectrum
                for g,s in [(0,0),(.17,.17),(.05,.125),(.45,.13),(.30,.60)]:
                    f=lambda k,r: exp(-.5*(k*r)**2)
                    ans=0.
                    for k,m,v in shells:
                        G,P,E=t.split(v)
                        amp=G*f(k,g)**2+2*P*f(k,g)*f(k,s)+E*f(k,s)**2
                        ans+=m*dk**3*t.taper(k-q,h,2)*amp/(4*pi*t.second(q,h,2))
                    ans+=quadrature(lambda k:k*k*t.taper(k-q,h,2)*(
                           1-.2*f(k,g)**2-.8*f(k,s)**2),a,q+h)/t.second(q,h,2)
                    if g==s:
                        self.assertTrue(lo-1.e-8<=ans<=hi+1.e-8)
                    self.assertTrue(los-1.e-8<=ans<=his+1.e-8)

    def test_reserved_bands_after_joint_fit(self):
        self.assertEqual(t.sha256(t.pg.MATCH.read_bytes()).hexdigest(),t.MATCH_SHA)
        answers=[(1.13359637,.75937124),(1.14082080,.76104478)]
        for code,targets in zip(t.pg.DUO,answers):
            spectrum=t.harmonics(code,t.pg.MATCH,limit=5.11)
            for q,expected,margin in zip(t.HELD,targets,(.0350,.0582)):
                v,n,m=t.reciprocal_cell(spectrum,q,t.BAND)
                self.assertAlmostEqual(v[0],expected,7)
                self.assertLess(t.coordinate_budget(spectrum,q,t.BAND),.00023)
                self.assertGreater(t.separation(spectrum,q,t.BAND),margin)
            for q in t.FREQ:
                v,n,m=t.reciprocal_cell(spectrum,q,t.BAND)
                desired=t.estimate("band",q,t.BAND)
                self.assertLess(max(abs(x-round(y[0],8)) for x,y in zip(v,desired)),2.e-8)
            pairs=t.near(code,t.pg.MATCH)
            for c,h in t.SHELL:
                desired=t.processed(lambda x:t.taper(x-c,h,3),c-h,c+h)
                values=t.shell_cell(pairs,c,h)
                self.assertLess(max(abs(x-round(y,8)) for x,y in zip(values,desired)),6.e-7)
        with self.assertRaises(ValueError):
            t.reciprocal_cell(self.recip[0],t.HELD[0],t.BAND)

    def test_se_second_shell(self):
        number,avg,width,short=t.ss_observed()
        self.assertAlmostEqual(number,8.27151282)
        self.assertAlmostEqual(avg,3.81008547)
        self.assertAlmostEqual(width,.24968918)
        self.assertAlmostEqual(short,.53943774)
        for code,raw in zip(t.pg.DUO,[(128,74,8),(123,71,8)]):
            (n,m,d,v),counts=t.ss_summary(t.pg.MATCH,code)
            self.assertEqual(counts,raw)
            self.assertGreater(avg-m,.065)
            self.assertGreater(d-width,.03)

    def test_radial_windows(self):
        for (c,h),obs,first,second in zip(t.SHELL,(8.04353,17.84202,29.16416),
                           (8.03119,17.57955,29.34756),(8.09119,17.42093,29.38073)):
            w=lambda x:t.taper(x-c,h,3)
            actual=t.processed(w,c-h,c+h)[0]
            self.assertAlmostEqual(actual,obs,5)
            for p,z in zip(self.cells,(first,second)):
                self.assertAlmostEqual(t.shell_cell(p,c,h)[0],z,5)


if __name__=="__main__":
    unittest.main()
