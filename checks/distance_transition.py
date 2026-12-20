"""Number densities from the tetrahedral ribbon replacement."""
from fractions import Fraction as Q
import unittest
import itertools as it


def counts(R,h,e,i):
    return (512+4*R)*e-8*i,(124+R)*e+4*h-2*i


def ell(R,h,e,i,x):
    A,C=counts(R,h,e,i)
    return 1+((4/x-12)*A-32*i)/C


def composition(R,h,e,i,L):
    A,C=counts(R,h,e,i)
    return Q(4*A,12*A+(L-1)*C+32*i)


class DistanceTransition(unittest.TestCase):
    def test_admissible_cap_length(self):
        for R,h,i,x in it.product([14,50,502,10002],[Q(1,30),Q(3,2),Q(2)],
                                  (0,Q(1,5),Q(17,20),1),[Q(9,50),Q(1,5),Q(11,50)]):
            L=ell(R,h,1,i,x)
            if R>=502:
                self.assertTrue(25<L<45)
            self.assertEqual(composition(R,h,1,i,L),x)

    def test_fixed_cap_probability(self):
        for R,h,i0 in it.product([502,10002],[Q(1,1000),Q(1),Q(2)], [Q(2,5),Q(3,4)]):
            L=ell(R,h,1,i0,Q(1,5))
            self.assertTrue(25<L<45)
            self.assertLess(composition(R,h,1,1,L),Q(1,5))
            self.assertGreater(composition(R,h,1,0,L),Q(1,5))
            self.assertEqual(composition(R,h,1,i0,L),Q(1,5))
            A0,C0=counts(R,h,1,0)
            self.assertEqual(C0-Q(A0,4),4*(h-1))

    def test_short_chemical_budget(self):
        for R,h,i in it.product([14,502,10002],[Q(1,37),Q(1),Q(2)],(0,Q(1,3),1)):
            L=ell(R,h,1,i,Q(1,5))
            A,C=counts(R,h,1,i)
            n={1:8*A-C-4*i,9:4*i,25:C*(45-L)/20,45:C*(L-25)/20}
            self.assertEqual(sum(n.values()),8*A)
            self.assertEqual(sum(l*c for l,c in n.items()),16*A)
            S=sum(max(l-2,0)*c for l,c in n.items())
            self.assertEqual(S,n[1])
            self.assertGreater(S/(16*A),Q(47,100))
            f=sum(max(l-5,0)*c for l,c in n.items())
            self.assertEqual(f,8*A-4*C-16*i)
            if R>=10000:
                self.assertAlmostEqual(float(f/(20*A)),.35,places=4)
                self.assertAlmostEqual(float(S/(16*A)),31/64,places=4)

    def test_intensity_labels_and_spacing(self):
        f=lambda t: Q(9,50)+Q(1,25)*t/(t+Q(1,2))
        self.assertEqual([f(t) for t in [Q(1,6),Q(1,2),1]],[Q(19,100),Q(1,5),Q(31,150)])
        s=4*(2/3)**.5
        self.assertLess(22*(2/3)**.5+1.5*s+3**.5,30)
        self.assertGreater(64*s/1.01**.5,62)
        self.assertGreater((8/3)**.5-.1,1.25)


if __name__=='__main__':
    unittest.main()
