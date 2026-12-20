"""Finite checks for RELAXATION_BAND.md (theorem 74); standard library."""
import cmath
from fractions import Fraction as F
from math import atan, cosh, exp, log, pi, sqrt
import unittest


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def inverse(a,b,c,z,y):
    # Symmetric 2x2 matrix [[a,b],[b,c]].
    return ((c*z-b*y)/(a*c-b*b),(a*y-b*z)/(a*c-b*b))


def condensed(s,d,e):
    # One internal displacement. Joint row changes (1,2,-3).
    # Affine changes (1,4,5). Last two are Maxwell elements.
    t=d*s/(1+d*s)
    v=e*s/(1+e*s)
    u=-(1+8*t-15*v)/(1+4*t+9*v)
    return (1+u)**2+t*(4+2*u)**2+v*(5-3*u)**2


def aux(s,d,e):
    A=(1,2,-3)
    y=[b-F(a,14)*(-6) for a,b in zip(A,(1,4,5))]
    r,h=inverse(F(10,14)+s*d,F(6,14),F(5,14)+s*e,y[1],y[2])
    return dot(y,y)-r*y[1]-h*y[2]


def fi(mass,s):
    return sum(m*s/(s+r) for r,m in mass)


class RelaxationBand(unittest.TestCase):
    def test_schur(self):
        for d,e in [(F(1,4),F(3)),(F(10,7),F(5,4)),(F(1),F(1))]:
            for s in (F(1,10**9),F(1,7),F(2),F(4*10**6)):
                self.assertEqual(condensed(s,d,e),aux(s,d,e))
            for v in (.00001,.01,.4,3.,10.,1.e9):
                self.assertAlmostEqual(abs(condensed(1j*v,d,e)-aux(1j*v,d,e)),0,places=11)

    def test_spectrum(self):
        # d=e=1 => T = I - P e1 e1^T P on the 2D stress space.
        # Residues / weights verified independently by the two limits.
        w=F(42)-F(36,14)
        slope=F(4-2)**2+F(5+3)**2
        m=(slope-w)/13
        mass=[(F(1,14),m),(F(1),w-m)]
        self.assertTrue(0<m<w)
        for q in (F(1,7),F(2),F(4*10**6)):
            self.assertEqual(fi(mass,q),condensed(q,F(1),F(1)))
        for q in (.0001,.01,.1,1.,10.,1.e5):
            x=fi(mass,1j*q)
            self.assertLess(abs(x),sqrt(2)*fi(mass,q)+1.e-10)
            self.assertGreater(abs(x)+1.e-10,fi(mass,q)/sqrt(2))
            self.assertGreater(x.real,0)
            self.assertGreater(x.imag,0)

    def test_sector_inequalities(self):
        for z in (.05,.3,2.,1.e3):
            for r in (0.,1.e-6,.1,1.,3.):
                for a in range(1,30):
                    s=cmath.rect(z,a*pi/30)
                    b=s/(s+r)
                    self.assertLessEqual(cmath.phase(b),cmath.phase(s)+1.e-12)
                    self.assertGreaterEqual(cmath.phase(b),-1.e-12)
        for u in (.001,.01,.1,1.,21.):
            for r in (.01,.7,1.,5.):
                t=1j*u/(1j*u+r)
                self.assertAlmostEqual(t.imag,1/(2*cosh(log(u)-log(r))))
                self.assertLessEqual(t.imag,u/r)
                self.assertLessEqual(t.imag,r/u)

    def test_geometric_grid(self):
        # Evaluate exact finite-band loss by integrating each mode and
        # compare with logarithmic midpoint quadrature (R12).
        for a,b in [(1.e-5,10.),(.2,2.),(.02,.023)]:
            L=log(b/a)
            mass=[(.03,1.),(.1,-.2),(.4,-.5),(2.,.3)]
            M=sum(abs(m) for r,m in mass)
            val=2/pi*sum(m*(atan(b/r)-atan(a/r)) for r,m in mass)
            for n in (1,2,4,10,128):
                s=sum(fi(mass,1j*a*exp((j+.5)*L/n)).imag for j in range(n))
                self.assertLessEqual(abs(2/pi*L*s/n-val),M*L**2/(8*pi*n)+1.e-14)

    def test_moving_gap(self):
        # Explicit elastic strong spring 1 in series with Maxwell
        # stiffness D: Phi_Q = Du/(1+(D+1)u), Phi_P=1.
        for D in (32.,256.,1024.,16384.):
            rate=1/(1+D)
            w=D/(1+D)
            a,b=.125/D,8/D
            self.assertTrue(a<=rate<=b)
            self.assertAlmostEqual(w/rate,D)
            self.assertGreater(w*2/pi*(atan(b/rate)-atan(a/rate)),.80)
            for y in (.05,.5,4.,32.):
                s=1j*y/D
                self.assertAlmostEqual(w*s/(s+rate),1/(1+(1+s)/(D*s)))
            # This example tests (R8),(R9), not the structure estimate.

    def test_green_estimate(self):
        for j in range(1,100):
            y=.01*j
            for x in (1.,1.1,1.5,2.):
                v=cmath.sqrt(1j*x)
                g=log(abs((y+v.conjugate())/(y-v)))
                self.assertAlmostEqual(g,.5*log(1+4*y*v.real/abs(y-v)**2))
                self.assertGreater(g,.35*y)


if __name__=='__main__':
    unittest.main()
