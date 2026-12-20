"""Independent finite checks for CHEMICAL_DIAMOND_ANGLES.md (standard library)."""
import unittest
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import sqrt


U = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
E = ((0,0,0), (1,0,0), (0,1,0), (0,0,1))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


class AngleTests(unittest.TestCase):
    def test_tetra(self):
        self.assertEqual([sum(x) for x in zip(*U)], [0]*3)
        self.assertEqual([[dot(x,y) for x in U] for y in U],
                         [[4*(i==j)-1 for i in range(4)] for j in range(4)])
        (a,b,c),(d,e,f),(g,h,i) = [sub(U[0],x) for x in U[1:]]
        self.assertEqual(abs(a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)), 16)
        accum = Counter()
        for r in range(4):
            face = {}
            for l in range(4):
                if l == r:
                    continue
                face[l] = tuple(3*a+b for a,b in zip(U[l],U[r]))
                self.assertEqual(dot(face[l],face[l]),24)
                self.assertEqual(dot(face[l],U[r]),0)
                for j,x in enumerate(face[l]):
                    accum[l,j] += x
            self.assertEqual([sum(x) for x in zip(*face.values())], [0]*3)
        self.assertEqual([[accum[i,j] for j in range(3)] for i in range(4)],
                         [[8*u for u in x] for x in U])

    def test_force(self):
        for p in (Q(1,10), Q(3,10), Q(1,2), Q(19,20)):
            masses = Counter()
            for bits in product((0,1), repeat=4):
                x = tuple(sum(a*b for a,b in zip(bits,coord)) for coord in zip(*U))
                m = sum(bits)
                masses[dot(x,x)] += p**m*(1-p)**(4-m)
            self.assertEqual(masses[3],4*p*(1-p)**3 + 4*p**3*(1-p))
            self.assertEqual(masses[4],6*p**2*(1-p)**2)
            self.assertEqual(sum(masses.values()),1)
            self.assertEqual(sum(k*v for k,v in masses.items()),12*p*(1-p))

    def test_edge_count(self):
        for i,j,k in combinations(range(4),3):
            u,v = sub(E[i],E[j]), sub(E[i],E[k])
            for n in (1,2,7,12):
                Z = {tuple(s*a+t*b for a,b in zip(u,v)) for s,t in product(range(n),repeat=2)}
                self.assertEqual(len(Z),n*n)
                for l in (j,k):
                    X = {sub(z,E[l]) for z in Z}
                    Y = {sub(z,E[i]) for z in Z}
                    self.assertEqual(len(X ^ Y),2*n)

    def test_numbers(self):
        d,b,p = 2.65,2.43,0.1
        D,a,R = sqrt(3)*d,sqrt(3)*b,2*b
        self.assertGreater((D-a)/(R-a),.5852)
        self.assertGreater((D-3.8)/(R-3.8),.7452)
        J = 4*p*(1-p)**3+4*sqrt(3)*p**2*(1-p)**2+4*p**3*(1-p)
        loss = D-a-.1*(R-a)
        self.assertGreater(loss/(1-p),.3510)
        self.assertGreater(loss*sqrt(p/(1-p)),.1053)
        self.assertGreater(loss*2*p/J,.1798)
        gap = 2*sqrt(2)*D/3-a
        self.assertTrue(.1185 < gap < .1186)
        self.assertGreater((gap-4/(3*12))/(R-a),.0114)


if __name__ == "__main__":
    unittest.main()
