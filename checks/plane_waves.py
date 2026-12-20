"""Frequency scaling, weakly coupled masses and structural bounds."""
import math
import unittest
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import ixs_chains as data

def two_mass(c,m,M,eta):
    """Symmetric 2-by-2 mass normalized square speeds, coupling eta^2."""
    trace=(c+eta**2)/m+eta**2/M
    det=c*eta**2/(m*M)
    high=.5*(trace+math.sqrt(trace**2-4*det))
    low=det/high
    weight_high=(c/(m+M)-low)/(high-low)
    return low,high,1-weight_high,weight_high


class PlaneTests(unittest.TestCase):
    def test_exact_weak_and_fast_limits(self):
        for m,M,c in [(2,3,5),(72.63,78.971,82),(5,2,37)]:
            low,high,wl,wh = two_mass(c,m,M,0)
            self.assertEqual(low,0)
            self.assertAlmostEqual(high,c/m)
            self.assertAlmostEqual(wl,M/(m+M))
            self.assertAlmostEqual(wh,m/(m+M))
            self.assertAlmostEqual(wl,1-c/(m+M)/high)
            low,high,wl,wh = two_mass(c,m,M,1.e5)
            self.assertAlmostEqual(low,c/(m+M),places=7)
            self.assertAlmostEqual(wl,1,places=8)

    def test_wave_resolvent(self):
        # Direct inverse in a 1D two-component chain at finite wave vector.
        r=1.e-4
        f=5.
        c=f*(2*math.sin(r/2)/r)**2
        m,M=2.,3.
        for eta in (0,.01,1,30):
            a=(c+eta**2)/m; b=-eta**2/math.sqrt(m*M); d=eta**2/M
            low,high,u,v=two_mass(f,m,M,eta)
            for t in (.01,1.,80.):
                val=(m*(d+t)-2*math.sqrt(m*M)*b+M*(a+t))/((m+M)*((a+t)*(d+t)-b*b))
                self.assertAlmostEqual(val,u/(low+t)+v/(high+t),delta=5.e-8)

    def test_lost_high_frequency_moment(self):
        # Alternating springs within and across cells. The low moment at
        # fixed q includes the optical mode, absent in the weak limit.
        A,B=4.,9.
        x=.37
        c0=A*B/(A+B)
        caff=A*x**2+B*(1-x)**2
        self.assertGreater(caff,c0)
        for q in (.05,.01,.002):
            lo=4*A*B*math.sin(q/2)**2/(A+B+math.sqrt((A+B)**2-4*A*B*math.sin(q/2)**2))
            hi=2*(A+B)-lo
            actual=2*A*math.sin(q*x/2)**2+2*B*math.sin(q*(1-x)/2)**2
            wh=(actual-lo)/(hi-lo)
            self.assertGreater(wh,0)
            self.assertLess(wh,q*q)
            self.assertAlmostEqual(2*lo/q**2,c0,delta=q*q)
            self.assertAlmostEqual(2*actual/q**2,caff,delta=q*q)
            self.assertAlmostEqual(2*wh*hi/q**2,caff-c0,delta=q*q)

    def test_chemical_quotas(self):
        self.assertEqual([s for s,x in data.samples if x],[5])
        for pct,positive in data.samples:
            x=Q(pct,100)
            a=data.estimate(x)
            self.assertEqual(a['mean'],(1-x)/(2*x))
            self.assertGreaterEqual(a['chain'],a['n6min'])
            self.assertEqual(a['other_min']+a['chain']+5*x-1,a['stress_min'])
            self.assertEqual(a['compatible'],pct>=20)
            self.assertEqual(a['max_relative_speed'] is None,pct<20)
        self.assertEqual(data.estimate(Q(1,20))['n6min'],Q(9,20))
        self.assertEqual(data.estimate(Q(3,20))['fmin'],Q(1,4))

    def test_independent_mass_sum(self):
        for pct,_ in data.samples:
            x=pct/100
            p=2*x/(1-x)
            e=data.estimate(Q(pct,100))
            m=sum(2*x*p*(1-p)**(l-1)*min(4*(l-5)/3,l-4) for l in range(6,1500))
            self.assertAlmostEqual(m,float(e['mass_se']),13)
            self.assertLessEqual(e['mass_se'],Q(4,3)*e['chain'])
            self.assertLessEqual(e['mass_se'],e['active_se'])
            if e['compatible']:
                self.assertLessEqual(float(data.minimum_chain_density(x,1+e['max_relative_speed'])),
                                     float(e['chain'])+1e-12)
        self.assertEqual(data.estimate(Q(1,5))['mass_se'],Q(31,960))
        self.assertAlmostEqual(float(data.minimum_chain_density(Q(1,5),Q(11,10))),.12807496,7)

    def test_contrast_amplitudes(self):
        slow,fast,soft=data.coherent(Q(11),Q(1),Q(11),Q(3))
        self.assertEqual((slow,fast,soft),(11,8,3))
        self.assertEqual(1-fast/slow,soft/slow)
        a,b,c=data.coherent(Q(13),Q(2),Q(11),Q(3))
        self.assertEqual((a,b,c),(Q(169,11),Q(49,8),12))
        self.assertNotEqual(a,b+c)

    def test_finite_frequency_floor(self):
        for eta in (0,0.1,0.5,1,3):
            # The second mass carries the strong zero mode.
            lo,hi,u,v=two_mass(4.,1.,2.,eta)
            for omega in (.1,.5,1,3,10):
                below=u*(lo<=omega**2)+v*(hi<=omega**2)
                lb=max(0,math.sqrt(2/3)-eta*math.sqrt(1.5)/omega)**2
                self.assertGreaterEqual(below+1.e-12,lb)

if __name__=='__main__':
    unittest.main()
