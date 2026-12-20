"""Checks for exact equal-angle six-Se motions and their coherent overlap."""
import sys
from pathlib import Path
from fractions import Fraction as Q
import random
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research.silent_chain import I,S,chain,iv,certificate,linearization,solve,acceleration_sum,dot,diff
try:
    from .chain_observables import solve_sextet, axes, det
    from .chain_energy import chain_matrix_blocks, nullspace, mul
    from .acoustic import proj
except ImportError:
    from chain_observables import solve_sextet, axes, det
    from chain_energy import chain_matrix_blocks, nullspace, mul
    from acoustic import proj


def point(x):
    return I((S*x.numerator)//x.denominator,-((-S*x.numerator)//x.denominator))

def intersects(a,b):
    return a.lo<=b.hi and b.lo<=a.hi

def acc_q(u,z):
    # Square roots eliminated, z=u*sqrt(L/(1-u^2))/sqrt(q) as formal variable.
    q=5+4*u-u*u
    k=3+3*u-u*u
    A=4*(1-2*u*u)/q
    B=1+2*u-u*u
    D=2+u
    l=(1+2*u)/k
    t2=A*l*l*q/4
    s=D*l
    L=l*l*q+A
    M=1+t2+A
    r=(1-s)**2+4*t2+4*A
    x=A*(L/2+z*D)
    y=-L*D/q+z*A/2
    v=z*q*l
    Y=(4*s-2-4*u-v)/(2*B)
    X=-2*(M+k*Y+2*u)
    W=X-x+B*(Y-y)+u*(2-v)+r
    linear=x+X+W*(s-k/B)/(k/B+s/2)
    P=3*u**4-8*u**3-4*u*u+36*u+25
    H=20+45*u+16*u*u-13*u**3
    return linear,P*L*k/H*(z-2*D/q)


class SilentChainChecks(unittest.TestCase):
    def test_certificate(self):
        rows=certificate()
        self.assertTrue(rows)
        self.assertEqual(rows[0][0],0)
        self.assertEqual(rows[-1][1],S//2)
        self.assertLess(max(row[-1] for row in rows),-6*S)
        self.assertGreater(min(row[-2] for row in rows)*5,8*S)
        for x,y in zip(rows,rows[1:]):
            self.assertEqual(x[1],y[0])

    def test_interval_arithmetic(self):
        rnd=random.Random(549)
        for j in range(150):
            u=Q(rnd.randrange(-50,50),rnd.randrange(1,27))
            v=Q(rnd.randrange(1,30)*(-1)**j,rnd.randrange(1,30))
            x,y=point(u),point(v)
            self.assertTrue((x+y).contains(u+v))
            self.assertTrue((x-y).contains(u-v))
            self.assertTrue((x*y).contains(u*v))
            self.assertTrue((x/y).contains(u/v))
            self.assertTrue((y*y).sqrt().contains(abs(v)))

    def test_bonds_modes_and_second_derivatives(self):
        for u in [Q(i,16) for i in range(9)]+[Q(1,3),Q(1,5),Q(2,7)]:
            X,V,D=chain(point(u))
            for d in D:
                self.assertTrue(dot(d,d).contains(1))
            for d,e in zip(D,D[1:]):
                self.assertTrue(dot(d,e).contains(u))
            for j in range(3):
                self.assertTrue(sum(v[j] for v in V).contains(0))
            for gap in (1,2):
                for i in range(8-gap):
                    j=i+gap
                    self.assertTrue(dot(diff(X[j],X[i]),diff(V[j],V[i])).contains(0))
            a=solve(linearization(X,V))
            signed=sum(a[::3])
            other=acceleration_sum(point(u),V,D)
            self.assertTrue(intersects(signed,other))
            self.assertLess(signed.hi,-6*S)
            for j in (1,2):
                self.assertTrue(sum(a[j::3]).contains(0))
            # The diagonal direction has a leading dipole coefficient;
            # the x direction alone has no linear term.
            T=sum((p[0]+p[1])*(v[0]+v[1]) for p,v in zip(X,V))/2
            self.assertTrue(intersects(T,-D[2][1]*V[2][0]-D[2][0]*V[2][1]))
            self.assertLess(T.hi,0)
            self.assertTrue(sum(p[0]*v[0] for p,v in zip(X,V)).contains(0))

    def test_rational_factorization(self):
        for i in range(65):
            for z in (0,1):
                lhs,rhs=acc_q(Q(i,128),z)
                self.assertEqual(lhs,rhs)

    def test_bright_endpoint(self):
        # Rational Pythagorean triples span the angle interval densely.
        for m,n in [(1,1),(4,3),(5,3),(6,5),(7,6),(9,7)]:
            a,b,c=(m*m-n*n),2*m*n,m*m+n*n
            assert 0<=2*a<=c and a*a+b*b==c*c
            A=(c,0,0)
            B=(a,b,0)
            C=(a,0,b)
            p=[(0,0,0)]
            for e in (A,B,A,C,A,B,A):
                p.append(tuple(x+y for x,y in zip(p[-1],e)))
            v=solve_sextet(p)
            self.assertTrue(all(z==v[2] for z in v[2:6]))
            self.assertTrue(v[2][2] and not any(v[2][:2]))
            total=list(map(sum,zip(*v)))
            self.assertEqual(dot(total,total),4*sum(dot(x,x) for x in v))
            self.assertNotEqual(det(axes(p)[:6])*det(axes(p)[1:]),0)

    def test_straight_integer_example(self):
        p=[(0,3,0),(0,0,1),(0,1,2),(-1,0,3),(0,-1,4),(1,0,5),(0,0,6),(-4,0,7)]
        w=solve_sextet(p)
        self.assertEqual([sum(c) for c in zip(*w)],[0,0,0])
        self.assertGreater(sum(dot(x,x) for x in w),0)

    def test_sliding_projection_bound(self):
        rnd=random.Random(1951)
        for n in (6,7,8,9,11):
            p=[tuple(rnd.randrange(-35,36) for _ in range(3)) for i in range(n+2)]
            A,_=chain_matrix_blocks(p)
            basis=nullspace(A)
            self.assertEqual(len(basis),n-5)
            for t in [(1,0,0),(1,-2,3)]:
                v=proj(basis,t*(n-2))
                total=dot(v,v)
                sub=Q(0)
                for j in range(n-5):
                    w=sum(solve_sextet(p[j:j+8])[2:6],())
                    sub+=Q(dot(w,t*4)**2,dot(w,w))
                self.assertLessEqual(sub/4,total)
                self.assertLessEqual(total,(n-2)*dot(t,t))
                if n==6:self.assertEqual(sub,total)
            tr=Q(0)
            for b in ((1,0,0),(0,1,0),(0,0,1)):
                v=proj(basis,b*(n-2))
                tr+=dot(v,v)
            self.assertLessEqual(tr,min(4*(n-5),3*(n-4)))

if __name__=='__main__':
    unittest.main()
