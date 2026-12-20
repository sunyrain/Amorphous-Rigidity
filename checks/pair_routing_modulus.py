"""Exact checks for the two finite identities used in ROUTING_MODULUS.md."""
from fractions import Fraction as F
from itertools import product
import unittest


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]for i in range(3))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def basis(i):
    return tuple(-int(j==i)for j in range(3))


class Modulus(unittest.TestCase):
    def test_dual_signs(self):
        j=(3,-1,8)
        m=(1,-5,2)
        omega=(7,3,-4)
        for f in map(basis,range(3)):
            self.assertEqual(dot(cross(omega,f),j),dot(omega,cross(f,j)))
        for path in product(range(3),repeat=6):
            x=(0,0,0)
            u=m
            for i in path:
                f=basis(i)
                x=plus(x,f)
                u=minus(u,cross(f,j))
                self.assertEqual(plus(u,cross(x,j)),m)

    def test_block_covariance(self):
        for r in range(1,101):
            signs=[-1]*r+[1]*(2*r)+[-1]*r
            self.assertEqual(sum(signs),0)
            self.assertEqual(sum(i*z for i,z in enumerate(signs)),0)
            # The step ending at point i occurs at all later points.
            weights=[F(sum(signs[i:]),r)for i in range(4*r)]
            self.assertEqual(sum(weights),0)
            self.assertEqual(sum(x*x for x in weights)/3,F(4*r*r+2,9*r))
        for r in (1,2):
            signs=[-1]*r+[1]*(2*r)+[-1]*r
            S=[[0]*3 for _ in range(3)]
            for path in product(range(3),repeat=4*r):
                x=(0,0,0)
                w=[0]*3
                for i,s in zip(path,signs):
                    x=plus(x,basis(i))
                    for j in range(3):w[j]+=s*x[j]
                self.assertEqual(sum(w),0)
                for j,k in product(range(3),repeat=2):S[j][k]+=w[j]*w[k]
            for j,k in product(range(3),repeat=2):
                self.assertEqual(F(S[j][k],3**(4*r)*r*r),
                                 F(4*r*r+2,9*r)*(int(j==k)-F(1,3)))


if __name__=='__main__':
    unittest.main()
