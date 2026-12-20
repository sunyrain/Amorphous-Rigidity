"""Cartesian chain, exact dihedral derivatives and axis tests for CHAIN_TORSION."""
import itertools as it
from fractions import Fraction as Q
from math import comb
import random
import unittest
try:
    from .chain_energy import (chain_matrix_blocks, chain_rows, add, mul, dot, cross,
                              diff, mv, mm, trans, rank, solve, nullspace)
except ImportError:
    from chain_energy import (chain_matrix_blocks, chain_rows, add, mul, dot, cross,
                              diff, mv, mm, trans, rank, solve, nullspace)


def norm2(x):
    return dot(x,x)


def dihedral(p,j):
    # Derivative of the angle between adjacent normals, multiplied by
    # the unnormalised central arm length. No trigonometric evaluation.
    xs=p[j-1:j+3]
    u,a,w=[diff(y,x) for x,y in zip(xs,xs[1:])]
    n,m=cross(u,a),cross(a,w)
    out=[0]*(3*len(p))
    for k in range(12):
        v=[tuple(int(3*i+b==k) for b in range(3)) for i in range(4)]
        du,da,dw=[diff(y,x) for x,y in zip(v,v[1:])]
        dn,dm=add(cross(du,a),cross(u,da)),add(cross(da,w),cross(a,dw))
        out[3*(j-1)+k]=dot(a,diff(mul(Q(1,norm2(m)),cross(m,dm)),
                                  mul(Q(1,norm2(n)),cross(n,dn))))
    return out


def screws(p):
    return [tuple(diff(y,x))+tuple(cross(x,y)) for x,y in zip(p,p[1:])]


def frame(n):
    rng=random.Random(43458+n)
    return [tuple(rng.randint(-11,11) for _ in range(3)) for j in range(n+2)]


def hinge_motion(p,alpha):
    vs=[]
    for j,q in enumerate(p):
        v=(0,0,0)
        for i in range(j):
            v=add(v,mul(alpha[i],cross(diff(p[i+1],p[i]),diff(q,p[i]))))
        vs.extend(v)
    return vs


def det(M):
    A=[list(map(Q,r)) for r in M]
    ans=Q(1)
    for i in range(len(A)):
        if not A[i][i]:
            j=next((j for j in range(i+1,len(A)) if A[j][i]),None)
            if j is None:return 0
            A[i],A[j]=A[j],A[i]
            ans=-ans
        ans*=A[i][i]
        for l in range(i+1,len(A)):
            A[l]=diff(A[l],mul(A[l][i]/A[i][i],A[i]))
    return ans


class ChainTorsion(unittest.TestCase):
    def test_witness_and_exception(self):
        p=[(2,-1,1),(0,1,-3),(3,3,-3),(3,-3,2),
           (4,-3,2),(1,-2,1),(5,-3,-2),(-1,0,-2)]
        H=screws(p)
        self.assertEqual(det(H[:3]+H[-3:]),-51768)
        # Both terminal triples are horizontal. The central axis is not.
        p=[(0,0,0),(1,0,0),(1,1,0),(2,3,0),
           (3,1,1),(4,2,1),(3,3,1),(0,3,1)]
        H=screws(p)
        self.assertEqual((rank(H),rank(H[:3]+H[-3:])),(6,5))
        a,b=chain_matrix_blocks(p)
        c=dihedral(p,3)[6:-6]
        self.assertEqual(rank(a+[c]),rank(a))
        rows=chain_rows(p)
        self.assertEqual(rank(rows+[dihedral(p,3)]),rank(rows)+1)

    def test_axis_rate_equals_cartesian_derivative(self):
        for l in range(5,11):
            p=frame(l)
            alpha=[2*i-3 for i in range(l+1)]
            v=hinge_motion(p,alpha)
            self.assertFalse(any(mv(chain_rows(p),v)))
            for j in range(1,l):
                self.assertEqual(dot(dihedral(p,j),v),
                                 alpha[j]*norm2(diff(p[j+1],p[j])))

    def test_all_masks_by_internal_nullspace(self):
        for l in range(5,10):
            p=frame(l)
            A,B=chain_matrix_blocks(p)
            Z=nullspace(A)
            self.assertEqual(len(Z),l-5)
            D=[dihedral(p,j) for j in range(1,l)]
            self.assertEqual(rank(chain_rows(p)+D),3*l-2)
            C=[[dot(row[6:-6],v) for v in Z] for row in D]
            for r in range(l):
                for ids in it.combinations(range(l-1),r):
                    self.assertEqual(rank([C[j] for j in ids]),min(r,l-5))
                    left=[row for j,row in enumerate(screws(p)) if j-1 not in ids]
                    self.assertEqual(6-rank(left),max(0,r-l+5))

    def test_removing_every_new_extension_without_altering_a_strong_row(self):
        rng=random.Random(20261219)
        for l in (6,7,8,9,11):
            p=frame(l)
            H=screws(p)
            J=range(3,l-2)
            free=[0,1,2,l-2,l-1,l]
            D=[dihedral(p,j) for j in J]
            A=chain_rows(p)
            # Arbitrary displacement, allowing both end stars to strain.
            v=[rng.randint(-3,3) for _ in range(3*len(p))]
            alpha=[0]*(l+1)
            for j,row in zip(J,D):
                alpha[j]=-dot(row,v)/norm2(diff(p[j+1],p[j]))
            rhs=mul(-1,mv(trans(H),alpha))
            x=solve(trans([H[i] for i in free]),rhs)
            for i,w in zip(free,x):alpha[i]=w
            u=hinge_motion(p,alpha)
            self.assertFalse(any(u[:6]+u[-6:]))
            self.assertEqual(mv(A,v),mv(A,add(u,v)))
            self.assertFalse(any(mv(D,add(u,v))))
            self.assertEqual(rank([row[6:-6] for row in A+D]),3*l-6)

    def test_effective_compliance_all_axes(self):
        for l in (5,6,7,9):
            p=frame(l)
            H=screws(p)
            K=[(i+3)*norm2(diff(p[i+1],p[i])) for i in range(l+1)]
            S=mm(trans(H),[mul(Q(1,k),a) for k,a in zip(K,H)])
            rhs=[1,-1,3,5,-2,1]
            z=solve(S,rhs)
            a=[dot(h,z)/k for h,k in zip(H,K)]
            self.assertEqual(mv(trans(H),a),rhs)
            self.assertEqual(sum(k*i*i for k,i in zip(K,a)),dot(rhs,z))
            for v in nullspace(trans(H)):
                self.assertFalse(dot(v,[k*x for k,x in zip(K,a)]))
                self.assertGreater(sum(k*i*i for k,i in zip(K,add(v,a))),dot(rhs,z))

    def test_binomial_response(self):
        p=Q(1,10)
        expected=[('0.3439','0.4'),('0.08146','0.09049'),
                  ('0.01585','0.017176'),('0.002728','0.002911')]
        for l,(p0,e0) in enumerate(expected,5):
            x=y=Q(0)
            for mask in it.product((0,1),repeat=l-1):
                m=sum(mask)
                c=max(0,m-l+5)
                prob=p**m*(1-p)**(l-1-m)
                x+=int(c>0)*prob
                y+=c*prob
            self.assertEqual((x,y),(Q(p0),Q(e0)))
            self.assertEqual(x,sum(comb(l-1,r)*p**r*(1-p)**(l-1-r)
                                   for r in range(l-4,l)))


if __name__=='__main__':
    unittest.main()
