"""Rational checks on a six-bond threefold helix and its fold."""
import itertools as it
from fractions import Fraction as Q
import unittest
from math import acos,cos,sin,sqrt,degrees,radians
try:
    from .chain_energy import add,mul,rank,mv,mm,trans,chain_matrix_blocks,solve
    from .chain_observables import cross,dot
    from .selenium import diff
    from .acoustic import proj
except ImportError:
    from chain_energy import add,mul,rank,mv,mm,trans,chain_matrix_blocks,solve
    from chain_observables import cross,dot
    from selenium import diff
    from acoustic import proj


def triad(t):
    a,b = (1-2*t*t)/(1+2*t*t),2*t/(1+2*t*t)
    return (a,b,b),(b,a,b),(b,b,a)


def helix(t,twist=Q(0),r=1,z=1):
    u,v,w = triad(t)
    c = dot(u,v)
    s = 2*twist/(1+twist**2)
    p = (1-twist**2)/(1+twist**2)
    wr = add(add(mul(p,w),mul(s,cross(v,w))),mul(c*(1-p),v))
    ps=[(0,0,0)]
    for b in (mul(r,u),v,w,u,v,mul(z,wr)):
        ps.append(add(ps[-1],b))
    J = dot(u,cross(v,w))
    U,W1,W2 = [mul(1/J,a) for a in [cross(v,w),cross(w,u),cross(u,v)]]
    V = W2+add(diff(U,W1),W2)+U
    q = (1+2*c,)*4 + (-1,)*5
    A,B = chain_matrix_blocks(ps)
    for j,y in [(4,r),(8,z)]:
        A[j] = mul(Q(1,y),A[j])
        B[j] = mul(Q(1,y),B[j])
    return ps,V,q,A,B,c,J


def norm2(v):
    return dot(v,v)


class Helix(unittest.TestCase):
    def test_left_and_right_kernels(self):
        for t in [Q(0),Q(1,80),Q(1,20),Q(1,10),Q(7,60)]:
            for r,z in [(1,1),(Q(19,20),Q(21,20))]:
                p,V,q,A,B,c,J = helix(t,Q(0),r,z)
                self.assertTrue(0<=c<=Q(1,2))
                self.assertEqual(rank(A),8)
                self.assertEqual(rank(A[:8]),8)
                self.assertFalse(any(mv(A,V)))
                self.assertFalse(any(mv(trans(A),q)))
                self.assertEqual(norm2(V),(5+7*c)/((1-c)*(1+2*c)))
                J2 = (1-c)**2*(1+2*c)
                self.assertEqual(J*J,J2)
                self.assertEqual(norm2(q),4*(1+2*c)**2+5)
                direct = diff(p[4],p[1])
                for w in [(1,0,0),(0,0,1),(1,2,-3),direct]:
                    g = mv(B,(0,)*6+w+w)
                    self.assertEqual(dot(q,g),dot(direct,w))
                    self.assertEqual(norm2(proj([q],g)),dot(direct,w)**2/norm2(q))
                for i,j in it.combinations(range(7),2):
                    if i+1<j:
                        self.assertGreaterEqual(norm2(diff(p[i],p[j])),min(r*r,z*z)+1)

    def test_twist_lifts_one_mode(self):
        for t in [Q(0),Q(1,20),Q(1,10)]:
            base,V,q,A,B,c,J = helix(t)
            for z in [Q(-1,100),Q(1,12),Q(1,2)]:
                ps,v,w,C,D,x,I = helix(t,z)
                self.assertEqual(A[:8],C[:8])
                self.assertEqual(rank(C),9)
                self.assertEqual(dot(q,mv(C,V)),-(1-c*c)/J*(2*z/(1+z*z)))
                self.assertEqual(base[:6],ps[:6])
                dirs = [diff(ps[i+1],ps[i]) for i in range(6)]
                self.assertTrue(all(norm2(d)==1 for d in dirs))
                self.assertTrue(all(dot(d,e)==c for d,e in zip(dirs,dirs[1:])))

    def test_quartic_obstruction(self):
        for t in [Q(0),Q(1,20),Q(1,10)]:
            ps,V,q,A,B,c,J = helix(t)
            u = [(0,0,0)]*2+[V[i:i+3] for i in (0,3,6)]+[(0,0,0)]*2
            du = [diff(y,x) for x,y in zip(u,u[1:])]
            l2 = [norm2(x) for x in du]
            # Actual second derivatives of cos(-d_i,d_{i+1}).
            a2 = [-2*dot(du[j],du[j+1])+c*(l2[j]+l2[j+1]) for j in range(5)]
            hess = l2[1:5]+a2
            fold = (2+3*c)/((1-c)*(1+2*c))
            self.assertEqual(dot(q,hess),2*fold)
            self.assertEqual(norm2(proj([q],hess))/8,fold**2/(2*norm2(q)))
            # Pinned pure torsion rates at the four internal axes.
            d = [diff(ps[i+1],ps[i]) for i in range(6)]
            rates = [1/J]*3+[-1/J]*3
            omega = (0,0,0)
            for axis,rate,displacement in zip(d,rates,du):
                omega = add(omega,mul(rate,axis))
                self.assertEqual(cross(omega,axis),displacement)
            self.assertFalse(any(omega))

    def test_crystalline_reference(self):
        c = -cos(radians(103.1))
        self.assertAlmostEqual(degrees(acos(-c/(1+c))),100.647863,places=6)
        B = sqrt(3+6*c)
        self.assertAlmostEqual(B*2.373,4.954917,places=6)
        N = (5+7*c)/((1-c)*(1+2*c))
        a = (2+3*c)/((1-c)*(1+2*c))
        b = (1+c)/sqrt(1+2*c)
        gamma2 = 4*(1+2*c)**2+5
        self.assertAlmostEqual(b/sqrt(N*gamma2),.114615919,places=8)
        self.assertAlmostEqual(b*b/(4*a*B),.051986626,places=8)


if __name__=='__main__':
    unittest.main()
