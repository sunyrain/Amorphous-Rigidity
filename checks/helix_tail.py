"""Signed inertia, mass coupling and the rare-chain count coefficient."""
import unittest
from fractions import Fraction as Q
from math import sqrt,pi
from itertools import product
try:
    from .chain_energy import mm,mv,trans,dot
except ImportError:
    from chain_energy import mm,mv,trans,dot


def eye(n,s=Q(1)):
    return [[s*int(i==j) for j in range(n)] for i in range(n)]


def diff(A,B):
    return [[a-b for a,b in zip(u,v)] for u,v in zip(A,B)]


def plus(A):
    """Positive inertia via exact symmetric operations, including zero pivots."""
    n=len(A)
    if n==0:
        return 0
    i=next((i for i in range(n) if A[i][i]),None)
    if i is None:
        pair=next(((i,j) for i in range(n) for j in range(i) if A[i][j]),None)
        if pair is None:
            return 0
        V=eye(n)
        V[pair[0]][pair[1]]=Q(1)
        return plus(mm(mm(V,A),trans(V)))
    others=[k for k in range(n) if k!=i]
    return int(A[i][i]>0)+plus([[A[k][j]-A[k][i]*A[i][j]/Q(A[i][i]) for j in others] for k in others])


class HelixTail(unittest.TestCase):
    def test_signed_gram_inertia(self):
        for mat in [[[2,0],[2,3],[1,4]],[[0,1,2],[-1,1,0]],[[1,1],[1,1]]]:
            n,m=len(mat[0]),len(mat)
            for signs,b in product(product([-1,1],repeat=m),[Q(1,3),1,2,3]):
                S=[[Q(x)*int(i==j) for j in range(m)] for i,x in enumerate(signs)]
                H=mm(mm(trans(mat),S),mat)
                K=mm(mat,trans(mat))
                self.assertEqual(plus(diff(H,eye(n,b))),
                                 plus(diff(K,[[b*y for y in x] for x in S]))-signs.count(-1))

    def test_physical_and_energy_coordinates(self):
        # Scalar spring g = h v, z = t w + l v.  Second atom has displacement
        # v + w.  Check inertia for both signs of the weak correction.
        for h,t,l in [(2,Q(1,9),1),(1,Q(-1,11),4),(Q(1,8),2,-3)]:
            C=[[h,0],[l,t]]
            R=[[1,0],[1,1]]
            W=[[2,3]]
            V=[[Q(1,h),0],[Q(-l,h*t),Q(1,t)]]
            self.assertEqual(mm(C,V),eye(2))
            def gram(A,s):
                return [[s*a for a in row] for row in mm(trans(A),A)]
            J=mm(R,V)
            Y=mm(W,V)
            for freq,eps in product([Q(1,20),Q(1,5),1,3],[0,Q(1,100),Q(1,5)]):
                A=diff(diff(gram(R,freq**2),gram(W,eps)),gram(C,1))
                B=diff(diff(gram(J,freq**2),gram(Y,eps)),eye(2))
                self.assertEqual(mm(mm(trans(V),A),V),B)
                self.assertEqual(plus(A),plus(B))

    def test_shifted_frequency(self):
        # One nearly singular resonator on a finite pinned substrate.
        # K = h^2 v^2 + (t w + l v)^2 + eps*a*w^2, M = v^2 + (v+w)^2.
        for h,l,a,epsrho in [(2,3,7,0),(3,-2,1,2),(2,1,4,.2)]:
            t=1.e-7
            eps=epsrho*t*t
            A=h*h+l*l
            B=l*t
            C=t*t+eps*a
            d=h*h*t*t+A*eps*a
            tr=A+2*C-2*B
            lam=2*d/(tr+sqrt(tr*tr-4*d))
            self.assertAlmostEqual(lam/t**2,1/(1+(l/h)**2)+epsrho*a,places=6)

    def test_rare_diagonal_hs_error(self):
        # E ||P Koff P||_HS^2 = p^2 ||Koff||_HS^2 under independent marks.
        L=[[1,2,3],[3,2,1],[1,-2,-3],[2,1,-3]]
        K=mm(L,trans(L))
        p=Q(1,41)
        off=sum(x*x for i,row in enumerate(K) for j,x in enumerate(row) if i!=j)
        tot=0
        for v in product([0,1],repeat=4):
            pr=p**sum(v)*(1-p)**(4-sum(v))
            tot+=pr*sum(x*x*v[i]*v[j] for i,row in enumerate(K) for j,x in enumerate(row) if i!=j)
        self.assertEqual(tot,off*p*p)

    def test_dual_coefficient_bound(self):
        for coeff in [[(2,2),(1,1),(3,-3)],[(1,3),(3,-2),(4,2)]]:
            j=sum(x for x,y in coeff)
            k=sum(Q(y*y,x) for x,y in coeff)
            r=sum(abs(y) for x,y in coeff)
            self.assertGreaterEqual(j*k,r*r)
            self.assertEqual(j*k==r*r,len(set(Q(abs(y),x) for x,y in coeff))==1)

if __name__=='__main__':
    unittest.main()
