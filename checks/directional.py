"""Finite tests of the controlled-response construction. No external libraries."""
from collections import deque
from fractions import Fraction as Q
import itertools as it
from math import floor
import unittest
try:
    from .chain_observables import dot
    from .chain_energy import add,mul,mv,rank
    from .intermediate import axes
    from .inclusion import isotropic,eye,residual,add_matrix,W
except ImportError:
    from chain_observables import dot
    from chain_energy import add,mul,mv,rank
    from intermediate import axes
    from inclusion import isotropic,eye,residual,add_matrix,W


def edge(z,b,R,on):
    if b:
        return z[0] % R == 0
    return z[0] % R != R-1 or z[1] % R == z[2] % R == 0 or on


def shift(z,b,d):
    return add(z,mul(d,axes[b]))


def toy(j,axial,R):
    d = (1,j,0)
    h = Q(1,1+j*j)
    k = [h,h*j*j,0,h*j,0,0]  # E expressed in engineering shear.
    soft = isotropic(Q(1,R),Q(1,R))
    return add_matrix(soft, [[axial*x*y for y in k] for x in k])


class DirectionTests(unittest.TestCase):
    def test_species_ledger(self):
        for N,w in it.product([22,23,87],[0,100,3000]):
            h,e,a = 13*N,64*N-1+w,Q(87*N,2)
            g,se = 6*e,24*e+6*h-6*a
            n1,n2,n3 = 6*(e-h),6*(h+a),6*(e-a)
            self.assertEqual(n1+n2+n3,2*g)
            self.assertEqual(n1+2*n2+3*n3,se)
            self.assertGreater(min(n1,n2,n3),0)
            x = Q(g,g+se)
            self.assertEqual(5*x-1,Q(6*(a-h),g+se))
            self.assertGreater(x,Q(1,5))
            if N==22 and not w:
                self.assertEqual(x,Q(1407,6364))
        self.assertEqual(3*(2+18-4),24-4+18+2*5)

    def test_terminal_switch(self):
        for n in (2,4,6,8):
            for bits in it.product(range(2),repeat=n):
                # Track which sheet at the left, late left and right.
                end = sum(bits)%2
                contacts = [{0},set()]
                contacts[1^end].add(0)
                contacts[end].add(1)
                self.assertTrue(all(contacts))
                self.assertEqual(sum(len(x)==2 for x in contacts),1-end)
            for parity in (0,1):
                for missing in range(n):
                    seen = set()
                    for bits in it.product(range(2),repeat=n):
                        if sum(bits)%2==parity:
                            seen.add(bits[:missing]+bits[missing+1:])
                    self.assertEqual(len(seen),2**(n-1))

    def test_short_detours(self):
        # BFS on the infinite graph, not a torus which shortens detours.
        for R in range(2,6):
            for z in it.product(range(R),repeat=3):
                wanted = {shift(z,b,1) for b in range(3)}
                queue = deque([(z,0)])
                visited = {z}
                while queue and wanted:
                    v,l = queue.popleft()
                    if v in wanted:
                        wanted.remove(v)
                        self.assertLessEqual(l,7*R)
                    if l>=7*R:
                        continue
                    for b,r in it.product(range(3),(-1,1)):
                        u = shift(v,b,r)
                        if u in visited or not edge(u if r<0 else v,b,R,False):
                            continue
                        visited.add(u)
                        queue.append((u,l+1))
                self.assertFalse(wanted)

    def test_block_translation_cost(self):
        for R in (2,3,7,11):
            costs = [0,0,0]
            for z in it.product(range(R),repeat=3):
                for b in range(3):
                    if edge(z,b,R,False):
                        w = shift(z,b,1)
                        dx = (w[0]//R-z[0]//R)*R
                        costs[b] += dx*dx+(w[1]-z[1])**2+(w[2]-z[2])**2
            self.assertEqual(costs,[R*R]*3)

    def test_directional_dilation(self):
        N = 22
        # Toy central symbol + strictly positive common small modulus.
        # The resulting response matrix is strictly diagonally dominant.
        R = 10**12
        C = [toy(j,1,R) for j in range(1,N+1)]
        for j in range(1,N+1):
            n = (-j,1,0)
            Wn = [W(c,residual(c,eye,n)) for c in C]
            self.assertGreaterEqual(Wn[j-1],1)
            self.assertLess(sum(Wn)-Wn[j-1],Q(1,100))
            off = toy(j,0,R)
            self.assertLess(W(off,residual(off,eye,n)),Q(1,100))

    def test_exact_toy_pair(self):
        # Sixth sample of a polynomial of degree four: finite difference.
        # Fold (1+j^2)^2 into the coefficients of the directional tensors.
        weights = [1,-5,10,-10,5,-1]
        coeff = [w*(1+j*j)**2 for j,w in enumerate(weights,1)]
        left = [toy(j,max(0,t),10**7) for j,t in enumerate(coeff,1)]
        right = [toy(j,max(0,-t),10**7) for j,t in enumerate(coeff,1)]
        def total(group):
            return [[sum(C[i][j] for C in group) for j in range(6)] for i in range(6)]
        self.assertEqual(total(left),total(right))
        def local(group):
            return sum(W(c,residual(c,eye,(-1,1,0))) for c in group)
        self.assertGreater(local(left)-local(right),Q(39,10))

    def test_antipodal_box(self):
        for n in [22,25,37]:
            x = [((i*i*13+14)%101)-50 for i in range(n)]
            def p(v):
                return [Q(1,2)*(1+Q(t,max(map(abs,v)))) for t in v]
            a,b = p(x),p(mul(-1,x))
            self.assertTrue(any({u,v}=={0,1} for u,v in zip(a,b)))
            self.assertEqual(add(a,b),(1,)*n)

if __name__ == '__main__':
    unittest.main()
