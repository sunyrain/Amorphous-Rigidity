"""Exact local, grid interpolation and moment checks for STRUCTURAL_PREDICTION.md."""
from fractions import Fraction as Q
import itertools as it
import random
import unittest
try:
    from .chain_energy import dot, trans, mm, mv, solve, rank
except ImportError:
    from chain_energy import dot, trans, mm, mv, solve, rank


def vdiff(a,b):
    return [x-y for x,y in zip(a,b)]


def add_spring(M,v,w=1):
    for i,a in enumerate(v):
        for j,b in enumerate(v):
            M[i][j]+=a*w*b


def anchor_graph(occupied, ghosts=True):
    # A scalar component of displacement per candidate. Two fixed anchors
    # plus optional sites, affine extension at unit loading. Vacant sites
    # are auxiliary variables. The entire set lies in the averaging ball.
    n=len(occupied)
    present=[0]+[i+1 for i,b in enumerate(occupied) if b]+[n+1]
    A=[[0]*(n+1) for i in range(n+1)]
    for i,j in it.combinations(present,2):
        v=[0]*(n+1)
        v[0]=j-i
        if i>0: v[i]=-1
        if j<=n: v[j]=1
        add_spring(A,v,1+(i+j)%5)
    if ghosts:
        for i,o in enumerate(occupied,1):
            if not o:
                v=[0]*(n+1)
                v[i]=len(present)
                for j in present[1:-1]: v[j]=-1
                add_spring(A,v)
    return A


def compliance(A):
    return solve(A,[1]+[0]*(len(A)-1))[0]


def minor(A,ix):
    return [[A[i][j] for j in ix] for i in ix]


def rigidity_rows(ps,edges):
    out=[]
    for i,j in edges:
        v=[0]*(3*len(ps))
        d=vdiff(ps[j],ps[i])
        v[3*i:3*i+3]=d
        v[3*j:3*j+3]=[-x for x in d]
        out.append(v)
    return out


class Prediction(unittest.TestCase):
    def test_ghost_schur_complement(self):
        for bits in it.product((0,1),repeat=5):
            A=anchor_graph(bits)
            B=anchor_graph(bits,False)
            ix=[0]+[j+1 for j,x in enumerate(bits) if x]
            self.assertEqual(compliance(A),compliance(minor(B,ix)))
            self.assertEqual(rank(A),6)

    def test_ghost_cubic_degree(self):
        occ=list(it.product((0,1),repeat=5))
        A=[anchor_graph(bits) for bits in occ]
        # Binary Fourier coefficients of every matrix entry.
        nonzero=[]
        for s in occ:
            signs=[(-1)**dot(b,s) for b in occ]
            if any(dot(signs,[M[i][j] for M in A])
                   for i in range(6) for j in range(6)):
                nonzero.append(sum(s))
        self.assertEqual(max(nonzero),3)

    def test_distant_products_and_reference_inverse(self):
        # B^(-1) is the full inverse of a clamped 1D grid Laplacian,
        # times an integer to keep all comparisons in Z.
        n=7
        H=[[min(i,j)*(n+1-max(i,j)) for j in range(n+1)] for i in range(n+1)]
        H[0][0]=n+1
        vals=[[0]*4 for _ in range(2)]
        for bits in it.product((0,1),repeat=n):
            D=mm(H,anchor_graph(bits))
            v=[1]+[0]*n
            for j in range(4):
                vals[sum(bits)%2][j]+=v[0]
                v=mv(D,v)
        self.assertEqual(vals[0][:3],vals[1][:3])
        self.assertNotEqual(vals[0][3],vals[1][3])

    def test_inner_ball_relaxation(self):
        points=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,2,1),(1,1,2)]
        outer=[(0,4),(1,4),(3,5)]
        pairs=list(it.combinations(range(4),2))
        for remove in (0,1):
            R=rigidity_rows(points,pairs[remove:]+outer)
            self.assertEqual(rank(R)-rank([r[12:] for r in R]),6-remove)
        # The omitted bar can instead be controlled by an exterior point,
        # provided it has enough attachments. Test a noncoplanar five-set.
        R=rigidity_rows(points,pairs[1:]+[(i,4) for i in range(4)])
        self.assertEqual(rank(R)-rank([r[12:] for r in R]),6)

    def test_grid_korn_boundary_exactly(self):
        # The Freudenthal simplex changes one coordinate at each step.
        # Its affine gradient has the three successive differences as columns.
        rng=random.Random(603)
        for R in (2,3,5):
            p=list(it.product(range(R+1),repeat=3))
            u={z:([0]*3 if 0 in z or R in z else [rng.randint(-5,6) for _ in range(3)])
               for z in p}
            E=[[2,3,-1],[3,1,0],[-1,0,-1]]
            sym4=norm=div2=affine4=total=0
            for q in it.product(range(R),repeat=3):
                for order in it.permutations(range(3)):
                    x=q
                    G=[None]*3
                    for j in order:
                        y=list(x)
                        y[j]+=1
                        y=tuple(y)
                        G[j]=vdiff(u[y],u[x])
                        x=y
                    for i,j in it.product(range(3),repeat=2):
                        norm+=G[i][j]**2
                        sym4+=(G[i][j]+G[j][i])**2
                        affine4+=(G[i][j]+G[j][i]+2*E[i][j])**2
                        total+=(G[i][j]+E[i][j])**2
                    div2+=sum(G[i][i] for i in range(3))**2
            self.assertEqual(sym4,2*norm+2*div2)
            self.assertEqual(total,norm+6*R**3*sum(dot(a,a) for a in E))
            self.assertGreaterEqual(affine4,2*total)

    def test_harmonic_minimax(self):
        for delta in (Q(1,999),Q(1,5),Q(999,1000)):
            for j in range(6):
                jm=Q(2)
                jp=jm*(1+2*delta*j/(5*(1-delta)))
                L,U=(1-delta)/jm,(1+delta)/jp
                self.assertLessEqual(L,U)
                z=2*L*U/(L+U)
                self.assertEqual(z/L-1,1-z/U)
                self.assertLessEqual(z/L-1,delta)
                for jx in [jm,jp,(jm+jp)/2]:
                    q=(1-delta**2)/jx
                    for u in (L,U):
                        self.assertLessEqual(abs(q/u-1),delta)


if __name__=='__main__':
    unittest.main()
