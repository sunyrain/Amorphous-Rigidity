"""Small independent examples for DEBYE_BOUND.md (standard library)."""
from fractions import Fraction as Q
from math import comb, pi, sin, sqrt, floor
import itertools as it
import random
import unittest
try:
    from .selenium import diff, points
    from .chain_observables import dot, solve_sextet
    from .chain_energy import add, mul, trans, mv, mm, rank, nullspace, chain_matrix_blocks
    from .acoustic import I, proj
    from .intermediate import directions
except ImportError:
    from selenium import diff, points
    from chain_observables import dot, solve_sextet
    from chain_energy import add, mul, trans, mv, mm, rank, nullspace, chain_matrix_blocks
    from acoustic import I, proj
    from intermediate import directions


def crystal_symbol(n):
    return [[sum(Q(dot(d,n)**2*d[i]*d[j], dot(d,d)) for d in directions)
             for i in range(3)] for j in range(3)]


def count_cube(radius):
    m = floor(radius)
    return sum(2*floor(sqrt(max(0, radius*radius-x*x-y*y)))+1
               for x in range(-m,m+1) for y in range(-m,m+1)
               if x*x+y*y <= radius**2)


def count(spec, cutoff):
    return sum(0 < v <= cutoff for v in spec)


class DebyeTests(unittest.TestCase):
    def test_rigid_translation_symbol(self):
        for n in it.product(range(-2,3), repeat=3):
            G = crystal_symbol(n)
            self.assertEqual(G, [[dot(n,n)*(i==j)+2*n[i]*n[j]
                                  for i in range(3)] for j in range(3)])
            self.assertEqual(mv(G,n), list(mul(3*dot(n,n),n)))

    def test_debye_weight_and_units(self):
        R = 55
        c = (sqrt(3),1,1)
        # L=2*pi at angular wave-number units. Periodic multiplicities.
        est = sum(count_cube(R/v)-1 for v in c)/(2*pi*R)**3
        exact = sum(v**-3 for v in c)/(6*pi**2)
        self.assertAlmostEqual(est/exact,1,delta=.004)

    def test_cell_corrector_symbol_vs_periodic_bloch(self):
        # Two atoms of mass 1,4 in the unit cell; two springs of stiffness 4,9.
        # In the measured-length rows choose both anchors at their own midpoint.
        D0 = [[-2,2],[3,-3]]
        recoil = nullspace(trans(D0))
        for a in (Q(1,4), Q(1,2), Q(3,5)):
            L = (2*a,3*(1-a))
            Z = proj(recoil,L)
            self.assertEqual(dot(Z,Z),Q(36,13))
            sound_sq = dot(Z,Z)/5
            # trace and determinant of the mass-normalized Bloch matrix.
            k = 1e-4
            trace = (4+9)*(1+1/4)
            det = 4*9*4*sin(k/2)**2/4
            lam = 2*det/(trace+sqrt(trace**2-4*det))
            self.assertAlmostEqual(lam/k**2,float(sound_sq),delta=1.e-8)

    def test_topological_parity(self):
        allowed = []
        for m in range(6,101):
            # Surviving monomials in (x+y)^m modulo (x^3,y^m).
            obstruction = [(i,m-i) for i in range(m+1)
                           if i<3 and m-i<m and comb(m,i) % 2]
            if not obstruction:
                allowed.append(m)
            self.assertEqual(not obstruction, m % 4 == 0)
        self.assertEqual(allowed[0],8)
        self.assertEqual(next(n for n in allowed if n >= 3+6),12)

    def test_abstract_quaternion_pencil(self):
        # A check of the algebraic bound only, no claim of a mechanical realization.
        for a,b,c in ((1,0,0), (0,-1,2), (3,-7,2)):
            mat = [[0,-a,-b,-c],[a,0,-c,b],[b,c,0,-a],[c,-b,a,0]]
            q = a*a+b*b+c*c
            self.assertEqual(mm(trans(mat),mat),[list(mul(q,r)) for r in I(4)])

    def test_modified_translation_mass_from_chain(self):
        for l in (6,7,9):
            p = points(l+2,718+l)
            A, B = chain_matrix_blocks(p)
            modes = nullspace(A)
            self.assertEqual(len(modes),l-5)
            explicit = []
            for k in range(l-5):
                vel = solve_sextet(p[k:k+8])
                u = [(0,0,0)]*k+vel+[(0,0,0)]*(l-5-k-1)
                self.assertEqual(len(u), l+2)
                explicit.append(sum(u[2:-2],()))
            self.assertEqual(rank(modes+explicit),len(modes))
            for n in ((1,0,0), (3,4,-2), (-1,5,2)):
                translate = n*(l-2)
                lost = proj(modes,translate)
                active = diff(translate,lost)
                self.assertEqual(dot(translate,translate),dot(lost,lost)+dot(active,active))
                self.assertGreaterEqual((l-2)*dot(n,n),dot(lost,lost))
                self.assertFalse(any(mv(modes, active)))
                # A local mode modulated by a scalar coordinate is an actual
                # gradient, so it pairs to zero with equilibrated reactions.
                for mode in explicit:
                    field = [v*dot(n,p[j//3+2]) for j,v in enumerate(mode)]
                    signal = mv(A,field)
                    self.assertEqual(rank(trans(A)+[signal]),rank(A))

    def test_moving_sites_vs_mode_count(self):
        x = Q(1,5)
        p = 2*x/(1-x)
        q = 1-p
        self.assertEqual(2*x*q**5*(4+q/p),Q(1,16))
        self.assertEqual((1-x)*q**5,Q(1,40))
        self.assertEqual(2*x*q**5/p,Q(1,40))

    def test_weak_band_and_zero_mass(self):
        rng = random.Random(86422)
        s = [Q(0)]*7+[Q(i*i,100) for i in range(1,24)]
        h = Q(1,10)
        addend = [Q(rng.randrange(0,7),60) for _ in s]
        addend[:2] = [0,0]
        w = sorted(t+u for t,u in zip(s,addend))
        delta = s.count(0)-w.count(0)
        self.assertGreater(delta,0)
        for i in range(11,601):
            r = Q(i,100)
            self.assertLessEqual(count(s,r-h),count(w,r)-delta)
            self.assertLessEqual(count(w,r)-delta,count(s,r))


if __name__ == "__main__":
    unittest.main()
