"""Checks of static weak locking and the role of lifted floppy modes."""
from fractions import Fraction as Q
import random
import itertools as it
import unittest
try:
    from .selenium import diff
    from .chain_observables import dot
    from .chain_energy import add, mul, mv, mm, trans, solve
    from .acoustic import I
    from .inclusion import add_matrix, add_diagonal, W
except ImportError:
    from selenium import diff
    from chain_observables import dot
    from chain_energy import add, mul, mv, mm, trans, solve
    from acoustic import I
    from inclusion import add_matrix, add_diagonal, W


def gram(A):
    return mm(trans(A),A)


def sq(x):
    return dot(x,x)


def test_energy(A,B,h,t,l=0):
    # min |A v-h|^2 + t |B v|^2 + l |v|^2
    mat = add_diagonal(add_matrix(gram(A),[mul(t,x) for x in gram(B)]),l)
    v = solve(mat,mv(trans(A),h))
    return sq(diff(mv(A,v),h))+t*sq(mv(B,v))+l*sq(v)


class LockingTests(unittest.TestCase):
    def test_interpolated_energy(self):
        for a,c,b in [(1,3,1),(9,5,4),(2,7,5)]:
            A,B = [[a,0],[0,c]],[[b,-b]]
            for k,s,t in [(1,-2,3),(5,8,1),(10,2,2)]:
                y = [a*s,c*t]
                ch = Q(a*a*c*c,a*a+c*c)
                for l in (Q(0),Q(1,64),1,7,Q(99)):
                    E = test_energy(A,B,y,Q(l*l,k*k))
                    self.assertEqual(E,ch*(s-t)**2*Q(l*l*b*b,ch*k*k+l*l*b*b))

    def test_concavity(self):
        rng = random.Random(154233)
        for _ in range(11):
            A = I(4)+[tuple(rng.randint(-5,4) for _ in range(4)) for j in range(5)]
            B = [[1,-1,0,0],[0,1,-1,0],[0,0,1,-1]]
            y = tuple(rng.randint(-6,5) for _ in A)
            E = [test_energy(A,B,y,d) for d in range(8)]
            self.assertTrue(all(a<=b for a,b in zip(E,E[1:])))
            self.assertTrue(all(a-2*b+c<=0 for a,b,c in zip(E,E[1:],E[2:])))
            locked = test_energy([[sum(r)] for r in A],[[0]],y,0)
            self.assertLessEqual(E[-1],locked)

    def test_weak_operator_dual(self):
        A = [[1,4],[3,-5],[5,-7]]
        B = [[2,-2],[1,-1]]
        h = (2,4,-3)
        for eta,l in it.product([0,1,7],[Q(1,30),2,50]):
            v = test_energy(A,B,h,eta**2,l**2)
            mat = A+[mul(eta,r) for r in B]
            R = add_diagonal(mm(mat,trans(mat)),l*l)
            z = mul(l*l,solve(R,h+(0,0)))
            dual = 2*dot(z,h+(0,0))-sq(z)-Q(sq(mv(trans(mat),z)),l*l)
            self.assertEqual(v,dual)

    def test_zero_sector_must_not_be_deleted(self):
        # The second variable is invisible to all strong rows.
        A,B,h = [[1,0]],[[1,-2]],[1]
        for l in (1,2,9):
            self.assertEqual(test_energy(A,B,h,l),0)
            self.assertGreater(test_energy([[1]],[[1]],h,l),0)
        # Additional weak row controls the zero motion and the strong one.
        B = [[1,-2],[0,1]]
        for t in range(1,9):
            self.assertEqual(test_energy(A,B,h,t),Q(t,5+t))

    def test_lifted_kernel_threshold(self):
        # If weakly lifting a zero mass mode, an upper bound by the old
        # positive spectrum can fail once the threshold is crossed.
        for eps in (Q(1,4),Q(1,100),Q(1,1000)):
            Hs = [0,0,1,4,9]
            H = [eps,4*eps,1,4,9]
            for w2 in (eps/100,eps/4,eps,3*eps):
                s = sum(0<a<=w2 for a in Hs)
                j = sum(0<a<=w2 for a in H)
                self.assertEqual(j-s,int(w2>=eps))

    def test_orthogonal_modes(self):
        # A has different acoustic coefficients. The weak term is diagonal.
        I3 = I(3)
        for k in (1,5,20):
            A = [mul(k*j,x) for j,x in enumerate(I3,1)]+[(0,0,0)]
            B = [[0,0,0],[0,3,0],[0,0,4]]
            y = [2,3,8,-6]
            for t in (0,Q(1,5),4,19):
                e = test_energy(A,B,y,t)
                self.assertEqual(e,36+9*Q(t*9,k*k*4+t*9)+64*Q(t*16,k*k*9+t*16))

if __name__ == '__main__':
    unittest.main()
