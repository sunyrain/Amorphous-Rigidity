"""Rational finite tests for RIGIDITY.md: equilibrium, contact updates, moments."""
from fractions import Fraction as Q
import random
import unittest
try:
    from .chain_energy import dot,trans,mv,mm,rref,nullspace,rank,solve
except ImportError:
    from chain_energy import dot,trans,mv,mm,rref,nullspace,rank,solve


def plus(u,v):
    return [i+j for i,j in zip(u,v)]


def sub(u,v):
    return [i-j for i,j in zip(u,v)]


def unit(m):
    return [[Q(i==j) for j in range(m)] for i in range(m)]


def minus_projection(basis,n):
    # basis vectors are rows; dependent inputs are allowed
    P=unit(n)
    if not basis:return P
    B,piv=rref(basis)
    B=B[:len(piv)]
    if not B:return P
    G=mm(B,trans(B))
    return [sub(v,mv(trans(B),solve(G,mv(B,v)))) for v in P]


def clamp(A,b):
    # Independent route, projecting off the range by a basis of free reactions.
    z=mv(minus_projection(trans(A),len(A)),b)
    return dot(z,z),z


def invert_on_range(A,v):
    # Solve A^T A u = v on (ker A)^perp by adding the orthogonal null projector.
    r=len(A[0])
    P=minus_projection(nullspace(A),r)
    B=mm(trans(A),A)
    return solve([plus(b,sub(i,p)) for b,i,p in zip(B,unit(r),P)],v)


def update(A,b,C,d):
    u=invert_on_range(A,[-z for z in mv(trans(A),b)])
    free=[mv(C,v) for v in nullspace(A)]
    P=minus_projection(free,len(C))
    B=mm(P,C)
    q=mv(P,plus(d,mv(C,u)))
    H=[invert_on_range(A,v) for v in B]
    L=mm(B,trans(H))
    val=dot(q,solve([plus(a,b) for a,b in zip(unit(len(C)),L)],q))
    return val,rank(free) if free else 0


class ClampTests(unittest.TestCase):
    def test_general_update(self):
        rng=random.Random(2345)
        for i in range(120):
            n=rng.randint(1,5)
            m=rng.randint(1,7)
            l=rng.randint(1,4)
            def v(s):
                return [rng.randint(-2,2) for a in range(s)]
            A=[v(n) for a in range(m)]
            if i%3==0:
                for row in A:row[-1]=0
            C=[v(n) for a in range(l)]
            b=v(m)
            d=v(l)
            old,z=clamp(A,b)
            new,_=clamp(A+C,b+d)
            delta,gain=update(A,b,C,d)
            self.assertEqual(delta,new-old)
            self.assertEqual(gain,rank(A+C)-rank(A))
            self.assertEqual(mv(trans(A),z),[0]*n)
            self.assertEqual(dot(z,b),old)
            self.assertEqual(old>0,rank([r+[x] for r,x in zip(A,b)])>rank(A))
            if gain==l:
                self.assertEqual(delta,0)

    def test_exact_small_mechanism(self):
        A=[[1,0]]
        b=[1]
        C=[[0,1]]
        d=[1]
        self.assertEqual(update(A,b,C,d),(0,1))
        # The third extension closes the remaining escape route.
        self.assertEqual(update(A+C,b+d,[[1,1]],[0]),(Q(4,3),0))
        self.assertEqual(update(A+C,b+d,[[1,1]],[2]),(0,0))

    def test_loaded_filter(self):
        A=[[1,0],[0,1],[1,1]]
        b=[1,1,0]
        G,z=clamp(A,b)
        self.assertEqual(G,Q(4,3))
        D=mm(A,trans(A))
        R=[[Q(int(i==j))-Q(D[i][j],4) for j in range(3)] for i in range(3)]
        v=b
        for n in range(10):
            self.assertEqual(dot(b,v),G+Q(2,3)*Q(1,4)**n)
            self.assertEqual(mv(R,z),z)
            v=mv(R,v)

    def test_boundary_reactions_vs_internal_self_stress(self):
        # Endpoints are clamped. Two repeated left constraints supply a
        # strictly internal linear dependence carrying no net boundary work.
        R=[[-1,1,0],[-1,1,0],[0,-1,1]]
        A=[[r[1]] for r in R]
        b=mv(R,[0,1,2])
        val,t=clamp(A,b)
        w=[1,-1,0]
        self.assertEqual(mv(trans(R),w),[0,0,0])
        self.assertEqual(dot(w,b),0)
        self.assertEqual(mv(trans(A),t),[0])
        self.assertEqual(dot(t,b),val)
        self.assertGreater(val,0)


if __name__=='__main__':
    unittest.main()
