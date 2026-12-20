"""Algebra of stress covariance, axial Green function and direct Fourier check."""
import itertools as it
from fractions import Fraction as Q
from math import pi,sqrt,sin,cos
import unittest
try:
    from .chain_energy import add,mul,trans,mv,mm
    from .chain_observables import dot
    from .intermediate import directions
    from .inclusion import isotropic,residual,eye,sym,solve_float3,W
    from .acoustic import I,proj
except ImportError:
    from chain_energy import add,mul,trans,mv,mm
    from chain_observables import dot
    from intermediate import directions
    from inclusion import isotropic,residual,eye,sym,solve_float3,W
    from acoustic import I,proj
from research.periodic_balls import predictions,axial_green,records,tail_bound


def symbol(k):
    # Explicit nine directions, independent of the diagonal formula in two_balls.
    D,g,h = [],[],[]
    for d in directions:
        l2 = dot(d,d)
        q = dot(d,k)*.5
        D.append(mul(2*sin(q)/sqrt(l2),d))
        g.append(sqrt(l2)*cos(q))
        h.append((d[0]**2-l2/3)*cos(q)/sqrt(l2))
    if any(k):
        u = solve_float3(mm(trans(D),D),mv(trans(D),g))
        gmin = add(g,mul(-1,mv(D,u)))
    else:
        gmin = g
    return dot(gmin,g),dot(gmin,h)


def direct_fourier_check(n,r,d):
    S = [x for x in it.product(range(-r,r+1),repeat=3) if dot(x,x)<=r*r]
    energy = dil = ax = 0
    for j in it.product(range(n//2+1),repeat=3):
        k = mul(2*pi/n,j)
        multiplicity = 2**sum(x not in (0,n//2) for x in j)
        w = multiplicity*sum(cos(dot(x,k)) for x in S)**2/n**3
        a,b = symbol(k)
        energy += w*a
        dil += w*a*cos(d*r*k[0])
        ax += w*b*cos(d*r*k[0])
    return energy/len(S),dil/energy,ax/energy


class FarStressTests(unittest.TestCase):
    def test_pressure_covariance_exact(self):
        for K,G,Ka,Ga in [(1,2,1,2),(2,3,1,0),(5,2,0,11),(5,9,1,1)]:
            C,A = isotropic(K,G),isotropic(Ka,Ga)
            q = Q(72*Ka*G**2+54*Ga*K**2,(3*K+4*G)**2)
            if (K,G)==(Ka,Ga):
                self.assertEqual(q,Q(18*K*G,3*K+4*G))
            for n in directions+[(1,2,-3),(4,5,-1),(4,2,3)]:
                R = residual(C,eye,n)
                self.assertEqual(W(A,R),2*q)
                for H in I(6):
                    stress = dot(mv(A,R),residual(C,H,n))
                    projection = dot(eye,H)-Q(dot(sym(n,n)[:3],H[:3])+
                                                dot(sym(n,n)[3:],H[3:])//2,dot(n,n))
                    self.assertEqual(stress,q*projection)

    def test_far_field_angular_normalization(self):
        for d in (3,4,5):
            for x in [(1,0,0),(0,1,0),(1,1,1)]:
                angle = Q(3*x[0]**2,dot(x,x))-1
                val = angle/(6*d**3)
                self.assertEqual(val,{(1,0,0):Q(1,3*d**3),
                                      (0,1,0):-Q(1,6*d**3),
                                      (1,1,1):0}[x])
        self.assertEqual(Q(2*6*4,18*16*3),Q(1,18))

    def test_projected_white_noise(self):
        # Exact covariance of three probes under a projected Rademacher input.
        basis = [(1,2,1,-2),(0,3,1,1)]
        loads = [(3,-1,-1,2),(-1,1,1,4),(0,2,2,-3)]
        Y = [proj(basis,h) for h in loads]
        for i,j in it.product(range(3),repeat=2):
            cov = sum(dot(Y[i],x)*dot(Y[j],x)
                      for x in it.product((-1,1),repeat=4))/16
            self.assertEqual(cov,dot(loads[i],Y[j]))
            total = sum(dot(w,w)*s for w,s in [(add(Y[i],Y[j]),1),
                                      (add(Y[i],mul(-1,Y[j])),-1)])
            self.assertEqual(cov,total/4)

    def test_small_wave_angular_limit(self):
        for n in directions+[(2,3,1)]:
            a,b = symbol(mul(1.e-5,n))
            self.assertAlmostEqual(a,20/3,places=7)
            self.assertAlmostEqual(b,(10/3)*(1/3-n[0]**2/dot(n,n)),places=7)
        self.assertAlmostEqual(symbol((0,0,0))[0],15)

    def test_direct_lattice_recalculation(self):
        # All nine gradients and an explicit signed sum over grid points.
        vals = list(records())
        L,R,d,N,ax,dil,*_ = vals[0]
        self.assertEqual((L,R,d,N),(48,2,3,33))
        e,p,q = direct_fourier_check(L,R,d)
        self.assertAlmostEqual(e,6.43108380248684,places=10)
        self.assertAlmostEqual(dil,p,places=11)
        self.assertAlmostEqual(ax,q,places=11)
        self.assertEqual(len(vals),84)
        for L,R,d,N,ax,dil,err,periodic,balanced in vals:
            if R>=24 and L==8*R:
                self.assertLess(abs(periodic),.001)
                self.assertLess(abs(balanced),.001)
                self.assertGreater(abs(err),.14 if d==3 else .84)

    def test_periodic_green(self):
        for h in (.061,.183,.375,.5,.62):
            x,n,eps = axial_green(h)
            y,m,delta = axial_green(1-h,1.e-16)
            self.assertAlmostEqual(x,y,delta=eps+delta+2.e-13*x)
            self.assertLessEqual(eps,5.e-14/(2*pi*min(h,1-h)**3))
            q = min(h,1-h)
            self.assertGreater(tail_bound(h,0),x-2/3)
            self.assertGreaterEqual(n,1)
        h = .025
        self.assertAlmostEqual(2*pi*h**3*axial_green(h)[0],1,delta=3.e-7)

    def test_zero_mode_subtraction(self):
        for d,L in it.product([3,4,5],[8,10,12,17]):
            a = predictions(L,1,d)
            for K,G in ((1,1),(10,1),(5,7)):
                y = predictions(L,1,d,K,G)
                self.assertAlmostEqual(y['axial']/(1-y['dilation']),a['difference'])
                self.assertAlmostEqual(y['energy']*(1-y['dilation']),36*K*G/(3*K+4*G))


if __name__ == '__main__':
    unittest.main()
