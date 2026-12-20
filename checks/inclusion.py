"""Rational response, sphere averages, Schur complements and inverse tests."""
from fractions import Fraction as Q
import itertools as it
import random
import unittest

try:
    from .selenium import diff
    from .chain_observables import dot
    from .chain_energy import add, mul, trans, mv, mm, rank, nullspace, solve
    from .acoustic import I, proj, bloch
    from .intermediate import axes, directions
except ImportError:
    from selenium import diff
    from chain_observables import dot
    from chain_energy import add, mul, trans, mv, mm, rank, nullspace, solve
    from acoustic import I, proj, bloch
    from intermediate import axes, directions

# Engineering shear coordinates, with no square roots.
eye = (1,1,1,0,0,0)
pairs = ((0,1),(0,2),(1,2))
def sym(b,n):
    return tuple(b[i]*n[i] for i in range(3))+tuple(
        b[i]*n[j]+b[j]*n[i] for i,j in pairs)

def isotropic(K,G):
    return [[((K-2*Q(G,3) if max(i,j)<3 else 0)
              + (G*(2 if i<3 else 1) if i==j else 0))
             for j in range(6)] for i in range(6)]

def residual(C,F,n):
    B = [sym(v,n) for v in axes]
    BC = mm(B,C)
    p = solve(mm(BC,trans(B)),mv(BC,F))
    return diff(F,mv(trans(B),p))

def W(C,x):
    return dot(x,mv(C,x))

def sphere_average(function):
    # Axes plus cube vertices integrate all even terms through degree four.
    axis_weight = Q(2,5)
    return (axis_weight*sum(function(n) for n in axes)/3
            + (1-axis_weight)*sum(function(n) for n in it.product((-1,1),repeat=3))/8)

def add_diagonal(A,y):
    return [[v+(i==j)*y for j,v in enumerate(row)] for i,row in enumerate(A)]

def add_matrix(A,B):
    return [add(x,y) for x,y in zip(A,B)]

def solve_float3(A,g):
    a,b,c = A[0]
    _,d,e = A[1]
    _,_,f = A[2]
    r,s,t = g
    z = a*d*f+2*b*c*e-a*e*e-b*b*f-c*c*d
    return [((d*f-e*e)*r+(c*e-b*f)*s+(b*e-c*d)*t)/z,
            ((c*e-b*f)*r+(a*f-c*c)*s+(b*c-a*e)*t)/z,
            ((b*e-c*d)*r+(b*c-a*e)*s+(a*d-b*b)*t)/z]


class InclusionTests(unittest.TestCase):
    def test_primal_dual(self):
        D = [[1,2,3],[3,-1,2],[4,1,5],[1,1,2],[1,6,7]]
        self.assertEqual(rank(D),2)
        h = [4,2,3,-1,8]
        H,G = mm(D,trans(D)),mm(trans(D),D)
        p = proj(nullspace(trans(D)),h)
        prev = dot(h,h)
        for t in (Q(1),Q(1,3),Q(1,100),Q(1,10000)):
            u = solve(add_diagonal(G,t*t),mv(trans(D),h))
            y = diff(h,mv(D,u))
            w = mul(t*t,solve(add_diagonal(H,t*t),h))
            self.assertEqual(y,w)
            g = mv(trans(D),w)
            loss = dot(y,y)+t*t*dot(u,u)
            self.assertEqual(loss,2*dot(w,h)-dot(w,w)-dot(g,g)/t**2)
            self.assertEqual(loss,dot(w,h))
            self.assertGreater(loss,dot(p,p))
            self.assertLess(loss,prev)
            prev = loss
        self.assertLess(prev-dot(p,p),Q(1,10**6))

    def test_isotropic_elastic_energy(self):
        for K,G in [(Q(5,3),1),(2,5),(26,1),(1,39)]:
            C = isotropic(K,G)
            B = Q(36*K*G,3*K+4*G)
            for n in directions+[(1,-1,3)]:
                R = residual(C,eye,n)
                self.assertEqual(W(C,R),B)
            d = B/(9*K)
            for F in [(0,0,0,1,0,0),(1,0,-1,0,0,0),(1,2,-3,2,3,4)]:
                s = sphere_average(lambda n: W(C,residual(C,F,n)))/W(C,F)
                self.assertEqual(s, Q(9*K+8*G,5*(3*K+4*G)))
                self.assertEqual(d+5*s,3)

    def test_six_response_trace(self):
        rnd = random.Random(2471)
        for _ in range(4):
            A = [[rnd.randint(-3,3) for i in range(6)] for j in range(7)]
            C = add_diagonal(mm(trans(A),A),1)
            for n in directions+[(1,-1,3)]:
                R = trans([residual(C,F,n) for F in I(6)])
                self.assertEqual(rank(R),3)
                self.assertEqual(R,list(map(tuple,mm(R,R))))
                self.assertEqual(mm(C,R),mm(trans(R),C))
                self.assertEqual(sum(R[i][i] for i in range(6)),3)

    def test_missing_directions(self):
        # Linear maps H:n -> Sym^2 sending n into sym(n tensor R^3).
        # The 3-dimensional solution space is already forced by nine n.
        constraints = []
        for n in directions:
            for t in nullspace([sym(b,n) for b in axes]):
                constraints.append([x*y for x in n for y in t])
        self.assertEqual(rank(constraints),15)
        for b in axes:
            h = sum((sym(b,e) for e in axes),())
            self.assertFalse(any(mv(constraints,h)))

    def test_residual_spans_6d(self):
        # Manufacture C with C F=positive definite diagonal F^{-1}.
        rnd = random.Random(477)
        F = (1,2,4,0,0,0)
        base = [[(Q(1,t*t) if t else 1)*(j==i) for j in range(6)]
                for i,t in enumerate(F)]
        for _ in range(5):
            A = [[rnd.randint(-3,3) for i in range(6)] for j in range(7)]
            for row in A:
                row[0]-=dot(row,F)
            C = add_matrix(base,mm(trans(A),A))
            self.assertEqual(mv(C,F),[1,Q(1,2),Q(1,4),0,0,0])
            self.assertEqual(rank([residual(C,F,n) for n in directions]),6)
            for n in directions:
                R = residual(C,F,n)
                self.assertGreaterEqual(W(C,R)-W(base,residual(base,F,n)),
                                        dot(mv(A,R),mv(A,R)))

    def test_retained_bounds(self):
        for K,G,Ki,Gi in [(3,2,1,2),(7,3,5,1),(11,15,9,14),(4,2,4,2)]:
            full,B = Q(36*K*G,3*K+4*G),Q(36*Ki*Gi,3*Ki+4*Gi)
            d = full/(9*K)
            self.assertLessEqual(d*(1-Q(Ki,K))+(1-d)*(1-Q(Gi,G)), 1-B/full)
            self.assertLessEqual(4*G*B/(36*G-3*B),Ki)
            self.assertLessEqual(3*K*B/(36*K-4*B),Gi)

    def test_atomistic_regularized_dispersion(self):
        # Simple cubic axes and face diagonals. Actual Bloch Hessian at k/T.
        for k in [(1,0,0),(1,2,0),(1,2,-3)]:
            T = 10000.
            rows, y = bloch(mul(1/T,k),I(3))
            a = mv(trans(rows),y)
            for l in (0.,.25,5.,90.):
                G = add_diagonal(mm(trans(rows),rows),(l/T)**2)
                v = solve_float3(G,a)
                J = dot(y,y)-dot(a,v)
                self.assertAlmostEqual(J,15-25*dot(k,k)/(3*dot(k,k)+l*l),7)

    def test_low_frequency_budget(self):
        # Diagonal frequencies whose low spectral projector is known.
        freq = [0,0,Q(1,32),Q(1,9),Q(3,8),1,2,3]
        for y in [(0,1,-1,2,3,4,5,6),(1,1,0,0,0,0,0,0)]:
            for b,l in it.product((Q(1,64),Q(1,32),Q(1,4),1),repeat=2):
                extra = sum(Q(l*l*v*v,l*l+w*w) for w,v in zip(freq,y) if w)
                rank_low = sum(0<w<=b for w in freq)
                self.assertLessEqual(extra,dot(y,y)*(rank_low+Q(l*l,b*b+l*l)))

if __name__ == '__main__':
    unittest.main()
