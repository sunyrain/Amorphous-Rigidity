"""Finite algebra and quantitative checks for theorem 73."""
from cmath import sqrt, exp, phase
from fractions import Fraction as F
from math import atan, isqrt, log, pi, sin, cos, tanh, cosh, acosh
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research.shear_envelope import read,a


def crossing_bounds(h):
    tab=read()
    soft,hard=a.pg.DUO
    brackets=a.BRACKETS[h]
    s=10**12
    total=sum(F(isqrt(s*s//F(right)),s) for left,right in brackets)
    for left,right in brackets:
        lo,hi=F(left),F(right)
        d=F(isqrt(s*s//hi),s)
        assert d*d*hi<=1<(d+F(1,s))**2*hi
        A,B=tab[h,soft],tab[h,hard]
        assert ((A[lo][1]<B[lo][0] and A[hi][0]>B[hi][1]) or
                (B[lo][1]<A[lo][0] and B[hi][0]>A[hi][1]))
    p=tab[h,hard][0][0]
    return total,p*total**2,tab[h,soft][F("1e-8")][0]*10**8


def response(mass,z):
    return sum(m*z/(r+(1-r)*z) for r,m in mass)


class PredictionLimit(unittest.TestCase):
    def test_rank_one_projection(self):
        # Minimize (b+a*u)^2 + z*(d+c*u)^2. One spectral atom.
        for p,q,b,d in [(3,2,1,1),(2,5,7,1),(0,5,4,3),(4,0,0,7)]:
            r=F(p*p,p*p+q*q)
            m=F((p*d-q*b)**2,p*p+q*q)
            for t in (F(1,10**8),F(1,3),F(1),F(177,7)):
                u=-(p*b+t*q*d)/(p*p+t*q*q)
                w=(b+p*u)**2+t*(d+q*u)**2
                self.assertEqual(w,response([(r,m)],t))

    def test_sector_and_contrast(self):
        first=[(0.,1.2),(.2,1.1),(.99,.5)]
        second=[(.01,3.),(.13,.9),(1.,.1)]
        for j in range(1,40):
            for r in [1.e-8,1.e-4,1.,4.]:
                z=r*exp(1j*j*pi/40)
                p,q=response(first,z),response(second,z)
                for w in (p,q):
                    self.assertTrue(-1.e-12<=phase(w)<=phase(z)+1.e-12)
                v=abs((sqrt(p)-sqrt(q))/(sqrt(p)+sqrt(q)))
                D=abs(p-q)/(abs(p)+abs(q))
                self.assertLess(v,1.)
                self.assertAlmostEqual(D,1/cosh(log(v)),places=12)
                self.assertAlmostEqual(D,2*v/(1+v*v),places=12)

    def test_harmonic_measure(self):
        for j in range(1,1001):
            x=j*pi/2000
            theta=atan((2-cos(x))/sin(x))-atan((.5-cos(x))/sin(x))
            self.assertGreaterEqual(theta+1.e-12,atan(.75))
            self.assertAlmostEqual(cos(theta)/sin(theta),
                       (2-2.5*cos(x))/(1.5*sin(x)),places=9)

    def test_green_kernel(self):
        for a0 in (1.e-3,1.,4.):
            for psi in (1.,sqrt(2),sqrt(1j),sqrt(2j/(1+1j))):
                z=a0*psi
                reflection=-z.conjugate()
                for y in (0.,.03,2.,11.):
                    self.assertAlmostEqual(abs(1j*y-z),abs(1j*y-reflection))
                x=1.e-5*a0
                value=log(abs((x-reflection)/(x-z)))
                self.assertAlmostEqual(value*a0/x,2*(1/psi).real,places=8)

    def test_single_crossing_saturates_sum(self):
        # W_P=1, W_Q=z/c. Equality at z=c, right derivative 1/c.
        for c in (F(3,4),F(9,100),F(7,10**9)):
            self.assertEqual(response([(F(1),1/c)],c),1)
            for x in (0.1,0.2,0.7):
                t=float(c)*x*x
                p=1.;q=response([(1.,1/float(c))],t)
                self.assertAlmostEqual((1-sqrt(q))/(1+sqrt(q)),(1-x)/(1+x))

    def test_original_envelopes(self):
        vals=[crossing_bounds(h) for h in range(2)]
        for (total,bound,direct),target in zip(vals,[(617,18610,12849),(439,1273,2730)]):
            x,y,z=target
            self.assertTrue(x<total<x+1)
            self.assertTrue(y<bound*100<y+1)
            self.assertTrue(z<direct<z+1)
            self.assertLess(bound,direct)

if __name__=='__main__':unittest.main()
