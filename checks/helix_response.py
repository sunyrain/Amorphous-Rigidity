"""Exact weak torsion checks and scalar integrals for HELIX_RESPONSE.md."""
from fractions import Fraction as Q
from math import atan,pi,sqrt,sinh,exp,cosh
import unittest
try:
    from .helix import helix,norm2
    from .chain_energy import dot,cross,add,rank,mv,mm,mul,solve,diff,trans
except ImportError:
    from helix import helix,norm2
    from chain_energy import dot,cross,add,rank,mv,mm,mul,solve,diff,trans


def dihedral_blocks(ps):
    d=[diff(y,x) for x,y in zip(ps,ps[1:])]
    assert all(norm2(x)==1 for x in d)
    n=[cross(x,y) for x,y in zip(d,d[1:])]
    def rates(v):
        dv=[diff(y,x) for x,y in zip(v,v[1:])]
        ndot=[add(cross(dx,y),cross(x,dy)) for x,y,dx,dy in zip(d,d[1:],dv,dv[1:])]
        rot=[mul(Q(1,norm2(x)),cross(x,y)) for x,y in zip(n,ndot)]
        return [dot(d[j],diff(rot[j],rot[j-1])) for j in range(1,5)]
    cols=[rates([tuple(int(3*i+j==k) for j in range(3)) for i in range(7)]) for k in range(21)]
    return trans(cols[6:15]),trans(cols[:6]+cols[-6:])


def weak_min(A,B,C,D,eps,z):
    def gram(m): return mm(trans(m),m)
    H=[add(x,mul(eps,y)) for x,y in zip(gram(A),gram(C))]
    g=mv(B,z)
    h=mv(D,z)
    a=mv(trans(A),g)
    c=mv(trans(C),h)
    y=solve(H,mul(-1,add(a,mul(eps,c))))
    return norm2(add(mv(A,y),g))+eps*norm2(add(mv(C,y),h))


def midpoint(fn,n,a,b):
    return sum(fn(a+(j+.5)*(b-a)/n) for j in range(n))*(b-a)/n


class HelixResponse(unittest.TestCase):
    def test_exact_signed_dihedrals(self):
        for t in [Q(0),Q(1,20),Q(1,10)]:
            ps,V,q,A,B,c,J=helix(t)
            C,D=dihedral_blocks(ps)
            self.assertEqual(mv(C,V),[1/J,1/J,-1/J,-1/J])
            self.assertEqual(norm2(mv(C,V)),4/(J*J))
            self.assertEqual(rank(A+C),9)
            for n in [(1,0,0),(0,1,0),(0,0,1)]:
                for v in [[n]*7,[cross(x,n) for x in ps]]:
                    x=sum(v[2:5],())
                    z=sum(v[:2]+v[-2:],())
                    self.assertEqual(norm2(add(mv(C,x),mv(D,z))),0)

    def test_weak_torsion_schur_limit(self):
        a=Q(1,20)
        ps,V,q,A,B,c,J=helix(a)
        z=(0,)*6+tuple(ps[3])*2
        aw=4/(J*J)
        b=(1-c*c)/J
        for r in [0,1,-2,5]:
            target=aw*dot(q,mv(B,z))**2/(b*b*r*r+norm2(q)*aw)
            errs=[]
            for u in [Q(1,50),Q(1,500),Q(1,5000)]:
                ps1,V1,q1,A1,B1,c1,J1=helix(a,r*u/2)
                C,D=dihedral_blocks(ps1)
                y=weak_min(A1,B1,C,D,u*u,z)
                errs.append(abs(y/target-1))
            self.assertLess(errs[-1],Q(1,100))
            self.assertLess(errs[-1],errs[0]/20)

    def test_tension_and_compression_integrals(self):
        for B,beta,A,g2 in [(2,1,3,11),(1.9,1.2,2.3,7)]:
            d=beta**2/(4*A)
            R=sqrt(B/d)
            tension=midpoint(lambda v:(B-d*v*v)**2/g2,1000,-R,R)
            self.assertAlmostEqual(tension,16*B**2.5/(15*g2*sqrt(d)),places=9)
            compression=midpoint(lambda u:4*sqrt(A*B)/beta*(B/A)*exp(-2*u)*cosh(u),80000,0,30)
            self.assertAlmostEqual(compression,8*B**1.5/(3*beta*sqrt(A)),places=6)

    def test_smooth_density_crossover(self):
        B,beta,A,g2,aw=1.9,1.2,2.3,7,4
        # Uniform t in [-1,1].  The integral at finite epsilon is elementary.
        def coeff(eps):
            return B*B*sqrt(aw)/(beta*sqrt(g2))*atan(beta/sqrt(eps*g2*aw))
        target=pi*.5*B*B*sqrt(aw)/(beta*sqrt(g2))
        self.assertAlmostEqual(coeff(1e-18),target,places=7)
        for eps in [1e-2,1e-4]:
            val=midpoint(lambda t:eps*aw*B*B/(beta*beta*t*t+eps*g2*aw),5000,0,1)
            self.assertAlmostEqual(val,coeff(eps)*sqrt(eps),places=8)

if __name__=='__main__':
    unittest.main()
