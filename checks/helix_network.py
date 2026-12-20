"""Finite background, independent marks and balanced endpoint reactions."""
import unittest
from fractions import Fraction as Q
from itertools import product,combinations
try:
    from .helix import helix,norm2
    from .chain_energy import dot,cross,add,rank,mv,mm,mul,solve,diff,trans
except ImportError:
    from helix import helix,norm2
    from chain_energy import dot,cross,add,rank,mv,mm,mul,solve,diff,trans


def sub(m,S):
    return [[m[i][j] for j in S] for i in S]


def gain(K,S,h):
    if not S:
        return Q(0)
    z=[h[j] for j in S]
    mat=[[Q(x)+int(i==j) for j,x in enumerate(row)] for i,row in enumerate(sub(K,S))]
    return dot(z,solve(mat,z))


class HelixNetwork(unittest.TestCase):
    def test_rare_marks_coefficients(self):
        T=[[1,2,-1],[2,-1,0],[1,0,3],[2,3,4]]
        K=mm(T,trans(T))
        h=[3,-1,4,7]
        n=len(h)
        # Exactly expand E[Delta] in p, each mark is independently 0 or 1.
        from math import comb
        coeff=[0]*(n+1)
        for k in range(n+1):
            for S in combinations(range(n),k):
                val=gain(K,S,h)
                for j in range(n-k+1):
                    coeff[k+j]+=(-1)**j*comb(n-k,j)*val
                H=[[int(i==j)+sum(T[a][i]*T[a][j] for a in S)
                    for j in range(3)] for i in range(3)]
                u=solve(H,[-sum(h[a]*T[a][i] for a in S) for i in range(3)])
                self.assertEqual(val,norm2(u)+sum((h[a]+dot(T[a],u))**2 for a in S))
        self.assertEqual(coeff[0],0)
        self.assertEqual(coeff[1],sum(Q(h[i]**2,1+K[i][i]) for i in range(n)))
        self.assertNotEqual(coeff[2],0)
        self.assertTrue(0<coeff[1]<norm2(h))

    def test_block_compliance_formula(self):
        T=[[Q(1,2),1,3],[-1,-3,0],[4,6,-5]]
        K=mm(T,trans(T))
        h=(1,3,-4)
        l=(1,-2,4)
        mu=dot(l,mv(K,l))
        f=mv(trans(T),l)
        for eps,t in product([Q(1,100),Q(1,3)],[0,Q(1,7),3]):
            gamma2=11
            aw=7
            beta=3
            g=eps*aw/(beta**2*t*t+eps*gamma2*aw)
            H=[[int(i==j)+g*x*y for j,y in enumerate(f)] for i,x in enumerate(f)]
            u=solve(H,mul(-g*dot(h,l),f))
            val=norm2(u)+g*dot(l,add(h,mv(T,u)))**2
            self.assertEqual(val,eps*aw*dot(l,h)**2/(beta**2*t*t+eps*(gamma2+mu)*aw))

    def test_force_torque_and_telescope(self):
        ps,V,q,A,B,c,J=helix(Q(1,20))
        g=mv(trans(B),q)
        f=[tuple(g[3*i:3*i+3]) for i in range(4)]
        P=ps[3]
        self.assertEqual(add(f[2],f[3]),P)
        self.assertEqual(add(f[0],f[1]),mul(-1,P))
        M=cross(diff(ps[5],ps[6]),f[2])
        self.assertEqual(add(M,cross(ps[1],f[1])),(0,0,0))
        self.assertNotEqual(dot(M,P),0)
        n=7
        w=[(i*i,3*i,i-2) for i in range(n)]
        om=[(2*i,i*i,-i) for i in range(n)]
        a=(1,3,-1)
        resp=0
        for i in range(n):
            left=lambda x:add(w[i],cross(om[i],x))
            right=lambda x:add(add(a,w[(i+1)%n]),cross(om[(i+1)%n],diff(x,mul(10+i,P))))
            v=left(ps[0])+left(ps[1])+right(ps[5])+right(ps[6])
            resp+=dot(g,v)
        self.assertEqual(resp,n*dot(a,P))

    def test_mesh_composition(self):
        for j in [0,12,144]:
            g,b=20+2*j,68+8*j
            self.assertEqual(Q(2*g+2*b+2*g,g+b),2+2*Q(g,g+b))
            self.assertEqual(5*g-(g+b),12)
            self.assertGreater(Q(g,g+b),Q(1,5))
            self.assertEqual(2*(j+7),12+2*j+1+1)

if __name__=='__main__':
    unittest.main()
