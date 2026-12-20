"""Independent checks of GeSe4 neutron first-shell constraints."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import sin,pi
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import chemical_shell as s


def direct_pair(radius,sign,kind):
    """Simpson quadrature in the actual displacement projection."""
    R=float(radius)
    a=float(s.A)
    c=float(s.C)
    t=float(s.RATES[sign])
    b=c+sign*pi/a
    def sinc4(x):
        return (sin(x)/x)**4 if x else 1.
    def f(r):
        return (sinc4(a*(r-c))+sinc4(a*(r+c))-
                t*(sinc4(a*(r-b))+sinc4(a*(r+b))))
    N=400
    out=0.
    for d,w in s.BONDS:
        for j in range(2*N+1):
            u=j*2/N-2
            q=abs(u)
            h=(.6-.75*q**2+.375*q**3-.01875*q**5) if kind=='ball' else .5-.25*q
            factor=1 if j==0 or j==2*N else 2+2*(j%2)
            r=float(d)+u*R
            out+=2*factor/(3*N)*float(w)*h*(r/float(d))*f(r)
    return out


class Shell(unittest.TestCase):
    def test_angular_and_packing(self):
        s.tail_checks()
        self.assertLess(s.core_check(),0)
        self.assertEqual([s.c4(j) for j in range(4)],
                         [1,F(-2,3),F(1,5),F(-34,945)])
        for kind,moment in (('ball',F(2,5)),('shell',F(2,3))):
            self.assertEqual(s.raw_moment(0,s.C,kind),1)
            self.assertEqual(s.raw_moment(1,s.C,kind),moment/s.C)
            self.assertEqual(s.raw_moment(2,s.C,kind),moment)

    def test_observation(self):
        for sign,center,example,lower in [
            (-1,2.19064613178,217000,25820),(1,2.20740971324,129000,16450),
            (0,2.23441658476,97000,15730)]:
            got=s.observed(sign)
            self.assertAlmostEqual(float(got[0]),center,10)
            self.assertLess(s.cubic_M(sign),example)
            self.assertGreater(s.alias_M(sign),lower)
        self.assertGreater(s.rms2(),F('.05612')**2)
        self.assertGreater(s.rms2(2,2000000),F('.05087')**2)
        self.assertGreater(s.rms2(1,10700000),F('.01')**2)

    def test_uniform_broadening(self):
        s.bond_check()
        for kind in ('ball','shell'):
            for r in (0,75,94,120):
                R=F(r,1000)
                for sign in (-1,0,1):
                    exact=direct_pair(R,sign,kind)
                    self.assertLess(abs(float(s.bond(sign,kind,R))-exact),.000024)
            lo=8881 if kind=='ball' else 6861
            for y in (s.observed(0)[0]+F('1e-10'),s.observed(0)[0]-F('.000006')):
                self.assertEqual(s.bracket(0,kind,y),(lo,lo+1))

    def test_radii(self):
        for tau,M,a,b in [(1,10**6,(9081,11043),(7017,8521)),
                          (2,2*10**6,(8143,11724),(6295,9043))]:
            self.assertEqual(s.interval('ball',tau,M),a)
            self.assertEqual(s.interval('shell',tau,M),b)


if __name__=='__main__':
    unittest.main()
