"""Checks for fixed-end modes, kernel subtraction, and stable comparison."""
import random
from fractions import Fraction as Q
from math import log
import unittest
try:
    from .helix import helix,norm2
    from .chain_energy import dot,add,rank,mv,mm,mul,solve,diff,trans,chain_matrix_blocks
except ImportError:
    from helix import helix,norm2
    from chain_energy import dot,add,rank,mv,mm,mul,solve,diff,trans,chain_matrix_blocks

def fixed(t,x):
    ps,V,q,A,B,c,J = helix(t)
    for i in (2,3,4):
        ps[i]=add(ps[i],mul(x,V[3*(i-2):3*(i-1)]))
    return chain_matrix_blocks(ps)

class HelixSpectrum(unittest.TestCase):
    def test_moving_only_three_internal_atoms(self):
        # Row rescalings are rational and do not affect ranks or elimination.
        for t in [Q(0),Q(1,20),Q(1,10)]:
            ps,V,q,A,B,c,J=helix(t)
            fold=(2+3*c)/((1-c)*(1+2*c))
            l1=norm2(q)
            for x in [Q(1,100),Q(-1,300),Q(1,500000)]:
                At,Bt=fixed(t,x)
                self.assertEqual(rank(At),9)
                g=(0,)*6+tuple(ps[3])*2
                y=solve(At,mul(-1,mv(Bt,g)))
                self.assertEqual(norm2(add(mv(At,y),mv(Bt,g))),0)
                # Leading pole of the inverse with fixed endpoints.
                y0=mul(-dot(q,mv(B,g))/(2*fold),V)
                self.assertLess(norm2(diff(mul(x,y),y0)),500*x*x)
                self.assertLess(abs(dot(q,mv(At,V))/x-2*fold),80*abs(x))

    def test_physical_change_of_variables(self):
        rng=random.Random(17731)
        for t in [Q(1,40),Q(1,10)]:
            for x in [Q(1,10000),Q(-1,20)]:
                A,B=fixed(t,x)
                # v is all four boundary positions.  The reference extension
                # repeats the left Ge velocity, so L annihilates translations.
                L=[list(row) for row in B]
                for k,row in enumerate(A):
                    for j,y in enumerate(row):
                        L[k][j%3]+=y
                for e in ((1,0,0),(0,1,0),(0,0,1)):
                    self.assertEqual(norm2(mv(L,4*e)),0)
                bound=1+2*sum(norm2(r) for r in L)
                for i in range(6):
                    v=tuple(rng.randint(-4,4) for _ in range(12))
                    w=tuple(rng.randint(-4,4) for _ in range(9))
                    dv=diff(v,4*v[:3])
                    u=add(w,3*v[:3])
                    elastic=norm2(dv)
                    coupled=elastic+norm2(add(mv(A,u),mv(B,v)))
                    diag=elastic+norm2(mv(A,w))
                    self.assertEqual(coupled,elastic+norm2(add(mv(A,w),mv(L,v))))
                    self.assertLessEqual(coupled,max(2,bound)*diag)
                    self.assertLessEqual(diag,max(2,bound)*coupled)

    def test_kernel_subtraction_cannot_be_skipped(self):
        # Strong row (1,s) on an unconstrained endpoint and a pinned mode.
        # It has an arbitrarily small pinned value but no small *positive*
        # full frequency.  Pure chain directions are in disjoint coordinates.
        s=Q(1,500)
        kernel=(-s,1,0)
        pinned=(0,1,0)
        pure=(0,0,1)
        self.assertEqual(dot(kernel,(1,s,0)),0)
        self.assertEqual(dot(pure,pinned),0)
        self.assertEqual(rank([pure,pinned]),2)
        self.assertEqual(3-rank([(1,s,0)]),2)
        overlap=dot(kernel,pinned)**2/norm2(kernel)
        self.assertGreater(norm2((1,s)),4*s*s)
        self.assertLessEqual(1-Q(1,4)-overlap,0)

    def test_cores_and_tail(self):
        for j in [0,1,3,15,1000]:
            d=7+j
            g=2*d+3*2
            nSe=3*d+6+3*12+5*(1+j)
            self.assertEqual(2*d*4,2*(3*d)+12+2*(1+j))
            self.assertEqual((g,nSe),(20+2*j,68+8*j))
            self.assertEqual(5*g-(g+nSe),12)
        for alpha in [Q(1,2),1,2,3,4,7]:
            def model(r):
                return 3*r**3+2*r**float(alpha)
            self.assertAlmostEqual(log(model(2e-10)/model(1e-10),2),min(3,alpha),places=7)
            if alpha>3:
                r=Q(1,10**8)
                self.assertLess((r*10)**alpha,r**3*Q(1,1000))

if __name__=='__main__':
    unittest.main()
