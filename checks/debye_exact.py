"""Small algebraic and spectral tests for the exact long wavelength count."""
from fractions import Fraction as Q
import itertools
from math import cos,sin,sqrt,pi
import unittest

try:
    from .acoustic import proj, I
    from .chain_energy import trans, mv, mm, add, mul, rank, nullspace
    from .chain_observables import dot
    from .debye import count_cube
except ImportError:
    from acoustic import proj, I
    from chain_energy import trans, mv, mm, add, mul, rank, nullspace
    from chain_observables import dot
    from debye import count_cube


class ExactDebyeTests(unittest.TestCase):
    def test_kernel_augmentation(self):
        # One scaffold variable and two movable atoms per volume element.
        # A local floppy mode produces a genuine zero eigenvalue at every q.
        D = [[-3,1,2],[0,0,0]]
        z = [0,2,-1]
        one = (1,1,1)
        Pi = [proj([z],v) for v in I(3)]
        T = add(one,mul(-1,mv(Pi,one)))
        self.assertEqual(dot(T,T),Q(14,5))
        self.assertFalse(any(mv(D+Pi,T)))
        self.assertEqual(mm(Pi,Pi),Pi)
        self.assertFalse(any(v for r in mm(D,Pi) for v in r))
        self.assertEqual(rank(D+Pi),2)
        for n in [1,2,-3]:
            loc = [n*x*y for x,y in zip([0,Q(1,5),Q(3,5)],T)]
            L = [mv(D,loc)[0],n*T[0]]+mv(Pi,loc)
            Z = proj(nullspace(trans(D+Pi)),L)
            self.assertEqual(dot(Z,Z),n*n)
        # Two positive eigenvalues on the complement at this Bloch vector.
        # Product 5*lambda, trace 14+lambda. Check the corrected velocity.
        q = 1.e-4
        lam = 4*sin(q/2)**2
        tr,det = 14+lam,5*lam
        acoustic = 2*det/(tr+sqrt(tr**2-4*det))
        self.assertAlmostEqual(acoustic/q**2,1/float(dot(T,T)),delta=1.e-8)

    def test_ims_identity_for_vector_rows(self):
        for d in [[2,-3,1],[1,1,1],[0,4,-2]]:
            for u in itertools.product(range(-2,3),repeat=3):
                a = [x*y for x,y in zip(d,u)]
                for t in [.2,.03,.01]:
                    chi = [(cos(x*t),sin(x*t)) for x in [-1,0,1]]
                    error = sum(dot(a,c)**2 for c in trans(chi))-sum(a)**2
                    rhs = -sum(a[i]*a[j]*sum((p-q)**2 for p,q in zip(chi[i],chi[j]))
                               for i in range(3) for j in range(3))/2
                    self.assertAlmostEqual(error,rhs,places=11)
                    self.assertLessEqual(abs(error),2*t*t*sum(map(abs,a))**2+1.e-12)

    def test_multifield_inertia_lattice(self):
        # Two scalar sublattices and one auxiliary mass with
        # zero-energy completion (2u+v)/3. The two speeds must use the
        # non-diagonal mass matrix, even though elastic energies add.
        T = [[1,0],[0,1],[Q(2,3),Q(1,3)]]
        M = mm(trans(T),T)
        self.assertEqual(M,[[Q(13,9),Q(2,9)],[Q(2,9),Q(10,9)]])
        D = [-2,-1,3]
        self.assertEqual(mv(trans(T),D),[0,0])
        det = M[0][0]*M[1][1]-M[0][1]**2
        a = (M[1][1]+4*M[0][0])/det
        b = 4/det
        speeds2 = [(float(a)+sign*sqrt(a*a-4*b))/2 for sign in [1,-1]]
        self.assertAlmostEqual(sum(speeds2),float(Q(31,7)))
        self.assertAlmostEqual(speeds2[0]*speeds2[1],float(Q(18,7)))
        # At z=4 sin^2(q/2), exact characteristic polynomial is
        # lambda^3-(14+5z)lambda^2+(62z+4z^2)lambda-36z^2.
        for z in [1.e-4,1.e-6]:
            for t in speeds2:
                scaled = z*t**3-(14+5*z)*t**2+(62+4*z)*t-36
                self.assertLess(abs(scaled),20*z)
        R = 45
        est = sum(count_cube(R/sqrt(c2)) for c2 in speeds2)/(2*pi*R)**3
        exact = sum(c2**(-1.5) for c2 in speeds2)/(6*pi*pi)
        self.assertAlmostEqual(est/exact,1,delta=.007)
        self.assertGreater(abs(exact-sum(c2**(-1.5) for c2 in [1.,4.])/(6*pi*pi)),.001)

    def test_dirichlet_periodic_counts(self):
        for l in [11,24,45]:
            # Exact continuum Dirichlet and periodic eigenvectors in a cube.
            for b in [1.,2.,3.]:
                m = int(b*l/pi)
                nd = sum(i*i+j*j+k*k <= (b*l/pi)**2
                         for i,j,k in itertools.product(range(1,m+1),repeat=3))
                np = count_cube(b*l/(2*pi))
                self.assertLessEqual(nd,np)
                nn = int((m+2)*2)
                freqs = [4*sin(pi*j/(2*(nn+1)))**2 for j in range(1,nn+1)]
                self.assertTrue(all(y>=4*(j/(nn+1))**2-1.e-12
                                    for j,y in enumerate(freqs,start=1)))


if __name__ == '__main__':
    unittest.main()
