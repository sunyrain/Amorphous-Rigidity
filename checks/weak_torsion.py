"""Exact checks of weak-torsion comparison estimates and the two-rail example."""
import itertools
import math
import random
import unittest
from fractions import Fraction as Q
try:
    from .chain_energy import dot, trans, mm, mv, solve, rank, chain_rows
    from .helix import helix
    from .helix_response import dihedral_blocks
except ImportError:
    from chain_energy import dot, trans, mm, mv, solve, rank, chain_rows
    from helix import helix
    from helix_response import dihedral_blocks


def cheb(n, x):
    v,w=1,x
    for _ in range(n):
        v,w=w,2*x*w-v
    return v


def zero(n):
    return [[Q(0)]*n for _ in range(n)]


def bond(A,i,j,k=1,s=1):
    A[i][i]+=k
    A[j][j]+=k
    A[i][j]-=k*s
    A[j][i]-=k*s


def energy(A,x):
    return dot(x,mv(A,x))


def compliance(A,z):
    return dot(solve(A,z),z)


def signed(signs,t):
    n=len(signs)
    A=zero(n)
    for i,s in enumerate(signs):
        bond(A,i,(i+1)%n,s=s)
        A[i][i]+=t
    return A


def two_rails(signs,t):
    # Displacements a_i +/- u_i. Each longitudinal spring has coefficient 1/2,
    # each rung coefficient t/4. Pin the last node and load the pair at station 0.
    n=len(signs)
    A=zero(2*n)
    for i,s in enumerate(signs):
        bond(A,2*i,2*i+1,t/4)
        for j in range(2):
            bond(A,2*i+j,2*((i+1)%n)+(j^(s<0)),Q(1,2))
    z=[Q(1,2),Q(-1,2)]+[0]*(2*n-3)
    return 1/compliance([r[:-1] for r in A[:-1]],z)


def random_rows(rng,n,m):
    return [[rng.randint(-3,3) for _ in range(n)] for _ in range(m)]


class TorsionTests(unittest.TestCase):

    def test_physical_rails_and_signed_reduction(self):
        rng=random.Random(59)
        for n in (3,4,7,9):
            for t in (Q(1,500),Q(1,2),Q(1),Q(7)):
                for parity in (1,-1):
                    x=[rng.choice([-1,1]) for _ in range(n-1)]
                    x.append(parity*math.prod(x))
                    w=1/compliance(signed(x,t),[1]+[0]*(n-1))
                    self.assertEqual(two_rails(x,t),w)

    def test_sharp_chebyshev_gap(self):
        for n in range(3,14):
            for t in (Q(1,10000),Q(1,29),Q(1,2),Q(1),Q(7)):
                w=[1/compliance(signed([1]*(n-1)+[s],t),[1]+[0]*(n-1))
                   for s in (1,-1)]
                a,b=w
                T=cheb(n,1+t/2)
                self.assertEqual((b-a)/(b+a),1/T)
                self.assertEqual(b/a,(T+1)/(T-1))

    def test_exact_word_matching_and_first_distinguishable_moment(self):
        for n in range(3,9):
            moments={s:[0]*(n+1) for s in (1,-1)}
            values={s:set() for s in (1,-1)}
            for word in itertools.product((1,-1),repeat=n):
                s=math.prod(word)
                A=signed(word,Q(1,4))
                v=[1]+[0]*(n-1)
                values[s].add(compliance(A,v))
                for j in range(n+1):
                    moments[s][j]+=v[0]
                    v=mv(A,v)
            self.assertEqual(moments[1][:n],moments[-1][:n])
            self.assertNotEqual(moments[1][n],moments[-1][n])
            self.assertEqual([len(w) for w in values.values()],[1,1])

    def test_four_slot_matching_after_preconditioning(self):
        # Dense fixed preconditioner. A row may be selected by four word bits.
        n=9
        G=[[2,1,1],[1,3,0],[1,0,2]]
        vals={s:[0]*4 for s in (1,-1)}
        for word in itertools.product((1,-1),repeat=n):
            rows=[[1,0,0],[0,1,0],[0,0,1]]
            for j in range(n):
                if math.prod(word[(j+h)%n] for h in range(4))>0:
                    rows.append([1,1,j+1])
            if word[-1]>0:
                rows.append([1,1,1])
            A=mm(G,mm(mm(trans(rows),rows),G))
            v=[1,2,1]
            u=v
            for j in range(4):
                vals[math.prod(word)][j]+=dot(v,u)
                u=mv(A,u)
        self.assertEqual(vals[1][:3],vals[-1][:3])
        self.assertNotEqual(vals[1][3],vals[-1][3])

    def test_each_dihedral_supplies_the_missing_spin(self):
        for a in (Q(0),Q(1,20),Q(7,60)):
            for b in (Q(0),Q(1,45)):
                ps=helix(a,b)[0]
                C,D=dihedral_blocks(ps)
                tors=[d[:6]+c+d[6:] for c,d in zip(C,D)]
                rows=chain_rows(ps)
                # Restore two terminal bond lengths omitted by chain elimination.
                for i in (0,5):
                    u=[q-p for p,q in zip(ps[i],ps[i+1])]
                    rows.append([0]*(3*i)+[-x for x in u]+u+[0]*(15-3*i))
                for j in range(5):
                    self.assertEqual(rank(rows+tors[:j]),11+j)

    def test_finite_edits_and_bound(self):
        rng=random.Random(60)
        for _ in range(60):
            n=4
            t=Q(1,rng.randint(1,29))
            X=random_rows(rng,n,3)
            Y=random_rows(rng,n,3)
            Z=random_rows(rng,n,2)
            def form(R):
                a=mm(trans(R),R)
                return [[v+t*(i==j) for j,v in enumerate(r)] for i,r in enumerate(a)]
            F,H=form(X),form(Y)
            base=mm(trans(Z),Z)
            A,B=([[e+d for e,d in zip(p,q)] for p,q in zip(M,base)] for M in (F,H))
            def minimizer(A):
                p=solve(A,[1,0,0,0])
                return [v/p[0] for v in p]
            u,v=minimizer(A),minimizer(B)
            h=[q-p for q,p in zip(v,u)]
            change=energy(B,v)-energy(A,u)
            self.assertEqual(change,energy(H,u)-energy(F,u)-energy(B,h))
            L=1+max(sum(dot(r,r) for r in M) for M in (X,Y))/t
            self.assertLessEqual(abs(change),5*L*energy(F,u))

    def test_ghost_elimination_and_coupled_anchor(self):
        # Two mutually exclusive coordinate slots share an affine anchor.
        rng=random.Random(20261219)
        for _ in range(20):
            base=random_rows(rng,5,10)
            gram=mm(trans(base),base)
            if rank(gram)<5:
                continue
            v=[Q(1)]+[Q(rng.randint(-2,4)) for _ in range(3)]
            x=-dot(v,gram[-1][:-1])/gram[-1][-1]
            w=energy(gram,v+[x])
            for a in ([1,0,0,0],[1,-1,3,-2],[0,0,0,1]):
                G=[r+[0] for r in base]+[a+[0,-1]]
                A=mm(trans(G),G)
                y=solve([r[4:] for r in A[4:]],[-dot(v,r[:4]) for r in A[4:]])
                self.assertEqual(y,[x,dot(v,a)])
                self.assertEqual(energy(A,v+y),w)

    def test_product_rule_at_zero_probability(self):
        # Finite derivative at probabilities 0 and 1 is a one-sided derivative.
        n=4
        def val(w):
            return 1/compliance(signed(w,Q(1,5)),[1]+[0]*(n-1))
        words=list(itertools.product((1,-1),repeat=n))
        values={w:val(w) for w in words}
        for x in (Q(0),Q(1,3),Q(1)):
            def p(s): return x if s==1 else 1-x
            direct=0
            replacement=0
            for w in words:
                mass=math.prod(map(p,w))
                for i in range(n):
                    direct+=values[w]*w[i]*math.prod(p(s) for j,s in enumerate(w) if j!=i)
                    for a in (1,-1):
                        new=w[:i]+(a,)+w[i+1:]
                        replacement+=mass*a*(values[new]-values[w])
            self.assertEqual(direct,replacement)


if __name__ == '__main__':
    unittest.main()
