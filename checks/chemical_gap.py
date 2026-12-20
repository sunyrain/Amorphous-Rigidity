"""Exact finite inputs for research/CHEMICAL_GAP.md. No outside packages."""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from random import Random
import runpy
import unittest

base = runpy.run_path(str(Path(__file__).with_name("chemical_switch.py")))


def matching_counts(k):
    n = 2*k+1
    counts = [0] + [16**j for j in range(n)]
    weights = [F(1,prod(x-y for y in counts if y != x)) for x in counts]
    out = []
    for sign in (-1,1):
        w = {x:sign*a for x,a in zip(counts,weights) if sign*a > 0}
        total = sum(w.values())
        out.append({x:a/total for x,a in w.items()})
    return counts[-1], out


def falling(x,n):
    return prod(x-j for j in range(n))


def conditional_prob(N, dist, u, v):
    return sum(w*falling(x,u)*falling(N-x,v)
               for x,w in dist.items()) / falling(N,u+v)


def beta_value(k):
    N, (a,b) = matching_counts(k)
    rho = conditional_prob(N,a,0,1)
    assert rho == conditional_prob(N,b,0,1)
    assert a[0] > F(196,211) and 0 not in b
    return a[0]/(2*rho)


def mean(vs):
    return F(sum(vs), len(vs))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


class Gap(unittest.TestCase):
    def test_counts_and_moments(self):
        for k in range(2,9):
            N,(a,b) = matching_counts(k)
            self.assertEqual(N,16**(2*k))
            for l in range(2*k+1):
                for u in range(l+1):
                    self.assertEqual(conditional_prob(N,a,u,l-u),
                                     conditional_prob(N,b,u,l-u))
            self.assertNotEqual(conditional_prob(N,a,2*k+1,0),
                                conditional_prob(N,b,2*k+1,0))
            self.assertTrue(F('0.46') < beta_value(k) <= F(1,2))

    def test_critical_brackets(self):
        # All beta in (0.46,0.5], independent of k.
        for tau in (-1,0,1):
            g = lambda j,ms: base['trigger'](50,j,F(ms,1000),tau)
            zmax = lambda p: 1-(1-p/2)**2
            zmin = lambda p: 1-(1-F('.46')*p)**2
            for j,low,high in [(6,28,1),(13,-9,-43)]:
                self.assertLess(zmax(g(j,low)),F(1,5))
                self.assertGreater(zmin(g(j,high)),F(1,2))
            self.assertGreater(zmin(g(6,0)),F('0.55'))
            self.assertLess(zmax(g(13,0)),F('0.078'))

    def test_line_reservations(self):
        for n,d,tau in product((5,7,17,41),(1000,17000),(-1,0,1)):
            K,M,G,rich,poor,T = base['recipe'](n,d,tau)
            self.assertGreater(rich,81)
            self.assertGreater(poor,11)
            self.assertTrue(0 < T < 51)
            cycles = M*G*(2*n-1)*d/1000
            self.assertEqual(cycles.denominator,1)
            self.assertLess(cycles,F(2,1000)*M)
            self.assertGreater(60*(M-cycles), M*T)
            for j in range(2*n-1):
                self.assertEqual((3+j*d)%1000,3)
            for q in (M*G,M*rich,M*poor,M*T):
                self.assertEqual(q.denominator,1)
            self.assertLess(1+T+G*n,55)
            self.assertLess(1+T+G*(n-1),55)
            self.assertEqual((37*rich+8*G/K)/256000,F('.0118515625'))

    def test_thick_covering(self):
        # Scale a large box to 128. The path leaves at least 7/128 b
        # clear in transverse directions before the local witness is added.
        for i in range(129):
            for d in product((-1,1), repeat=3):
                x,y,z = (q+t for q,t in zip((8+i,8,8),d))
                self.assertTrue(0 <= x < 256)
                self.assertTrue(7 <= y <= 9 and 7 <= z <= 9)
        # Scale N to 2. Cube half-side is 1. Test the two transverse paths.
        for side in (-1,1):
            mid = 18+8*side
            path = [(18,18+i*side,18) for i in range(9)]
            path += [(18+i,mid,18) for i in range(1,49)]
            path += [(66,mid-i*side,18) for i in range(1,9)]
            self.assertEqual(len(path),65)
            for center in path:
                for d in product(range(-1,2), repeat=3):
                    x,y,z = (q+t for q,t in zip(center,d))
                    if 36 <= x < 48:
                        self.assertTrue(mid-6 <= y < mid+6)
                        self.assertTrue(8 <= z < 28)
                    else:
                        self.assertTrue(0 <= x < 84)
                        self.assertTrue(0 <= y < 36 and 0 <= z < 36)
        self.assertEqual(2*6*10,120)
        self.assertEqual(2*18**3+3*6*120,24**3)

    def test_spectral_polynomials(self):
        # Lambda=1. Exact identities for the resolvent and the Fejer filter.
        def chebyshev(l,x):
            a,b = F(1),x
            for _ in range(l):
                a,b = b,2*x*b-a
            return a
        for m in (1,2,3,7,12,18):
            for t in range(32):
                lam = F(t,31)
                x = 1-2*lam
                u = m+1
                km = (u+2*sum((u-j)*chebyshev(j,x) for j in range(1,u)))/u**2
                self.assertTrue(0 <= km <= 1)
                self.assertEqual(lam*km,(1-chebyshev(u,x))/(2*u*u))
                self.assertLessEqual(lam*km,F(1,u*u))
                if not t:
                    self.assertEqual(km,1)
            for mu in (F(1,10),F(1,512),F(3,2)):
                denom = chebyshev(m+1,1+2*mu)
                self.assertGreater(denom,1)
                vals = []
                for j in range(m+2):
                    lam = F(j,m+1)
                    target = mu/(mu+lam)
                    pm = target*(1-chebyshev(m+1,1-2*lam)/denom)
                    self.assertLessEqual(abs(pm-target),1/denom)
                    vals.append(pm)
                # Degree <=m on these equally spaced rational arguments.
                for _ in range(m+1):
                    vals = [x-y for x,y in zip(vals[1:],vals)]
                self.assertEqual(vals,[0])

    def test_pair_identity(self):
        # Discrete counterpart of the identity preceding (G5).
        # Include fields with a large skew component and remove the best fit.
        rng = Random(21363)
        for r in (1,2):
            pts = list(product(range(-r,r+1),repeat=3))
            count = len(pts)
            var = mean([x[0]*x[0] for x in pts])
            self.assertEqual(var,F((2*r)*(2*r+2),12))
            v = [(rng.randrange(-10,11)-100*x[1],rng.randrange(-10,11)+100*x[0],
                  rng.randrange(-10,11)) for x in pts]
            V0 = [mean([a[i] for a in v]) for i in range(3)]
            cov = lambda vs,i,j: mean([a[i]*x[j] for a,x in zip(vs,pts)])
            skew = [[(cov(v,i,j)-cov(v,j,i))/(2*var) for j in range(3)]
                    for i in range(3)]
            w = [tuple(a[i]-V0[i]-dot(skew[i],x) for i in range(3))
                 for a,x in zip(v,pts)]
            for i,j in product(range(3),repeat=2):
                self.assertEqual(cov(w,i,j),cov(w,j,i))
            trace = sum(cov(w,i,j)**2 for i,j in product(range(3),repeat=2))
            # The pair functional is invariant under the subtracted rigid field.
            lhs = F(sum(dot(sub(v[i],v[j]),sub(pts[i],pts[j]))**2
                        for i,j in product(range(count),repeat=2)), count**2)
            mixed = [dot(a,x) for a,x in zip(w,pts)]
            rhs = 2*(mean([q*q for q in mixed]) + mean(mixed)**2
                     + var*mean([dot(a,a) for a in w]) + trace)
            self.assertEqual(lhs,rhs)


if __name__ == '__main__':
    unittest.main()
