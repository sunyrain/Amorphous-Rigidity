"""Finite checks for SHEAR_LIMITS.md. Python 3.12, NumPy, no network or files."""

from fractions import Fraction as F
from math import atanh, ceil, cos, cosh, factorial, pi, prod, sqrt
import unittest

import numpy as np


def alternating(nodes):
    """Interpolate using all nodes, separate the signs, and normalize."""
    weights = [1 / prod(x-y for y in nodes if x != y) for x in nodes]
    parts = []
    for parity in (0, 1):
        raw = {x: abs(w) for x, w in zip(nodes[parity::2], weights[parity::2])}
        parts.append({x: w/sum(raw.values()) for x, w in raw.items()})
    return parts


def expectation(law, f):
    return sum(p*f(x) for x, p in law.items())


def extremes(m, a):
    nodes = [0.] + [a + (1-a)*(1-cos(j*pi/m))/2 for j in range(m+1)]
    return alternating(nodes)


def tilt(law, b, h):
    p = {x: w*b for x, w in law.items()}
    p[0] = p.get(0, 0) + h
    p[1] = p.get(1, 0) + 1-h-b
    return p


def eta(m, a):
    return 1/cosh(m*atanh(sqrt(a)))**2


class Endpoints(unittest.TestCase):
    def test_exact_chebyshev_nodes(self):
        for m, scaled in [(1,[0,1]), (2,[0,F(1,2),1]), (3,[0,F(1,4),F(3,4),1])]:
            for a in [F(1,1024), F(1,20), F(1,2)]:
                plus, minus = alternating([F(0)]+[a+(1-a)*x for x in scaled])
                s = (1+a)/(1-a)
                tm = [None, s, 2*s*s-1, 4*s**3-3*s][m]
                self.assertEqual(plus[0], 2/(1+tm))
                for j in range(m+1):
                    self.assertEqual(expectation(plus, lambda x: x**j),
                                     expectation(minus, lambda x: x**j))

    def test_chebyshev_extremizers(self):
        for m in [2,3,4,7,12,26]:
            for a in [.1, .02/m**2, .0001/m**2]:
                plus, minus = extremes(m,a)
                self.assertAlmostEqual(plus[0], eta(m,a), places=11)
                self.assertNotIn(0, minus)
                for j in range(m+1):
                    self.assertAlmostEqual(expectation(plus,lambda x: x**j),
                                           expectation(minus,lambda x: x**j), places=11)

    def test_composition_windows_and_width(self):
        for m in (3,6,10,17):
            for eps in (.5,.01,.0001):
                a = eps/(32*m*m)
                D = ceil(24/(a*eps))
                self.assertGreater(D,2*ceil(4/a))
                P,Q = extremes(m,a)
                mu = expectation(P, lambda p:p)
                for g in (.001,.25,.75):
                    c = 1.09
                    B = .8/c
                    h = c*g/2
                    b = (.8-h)/(1-mu)
                    left,right = tilt(P,b,h), tilt(Q,b,h)
                    for law in (left,right):
                        self.assertGreaterEqual(min(law.values()),0)
                        self.assertAlmostEqual(sum(law.values()),1)
                        self.assertAlmostEqual(expectation(law,lambda p:p),.2)
                        self.assertGreaterEqual(2*law[0]/c+1e-14,g)
                    for u in range(m+1):
                        for v in range(m-u+1):
                            def event(p):
                                return p**u*(1-p)**v
                            self.assertAlmostEqual(expectation(left,event),
                                                   expectation(right,event),places=11)
                    gap = (left[0]-right[0])/c-12/(a*D)
                    self.assertGreater(gap,B-g/2-eps)
                    self.assertLessEqual(gap,B-g/2)

    def test_unit_spring_constants_and_taper(self):
        for m in (3,5,9,17):
            a = F(1,128*m*m)
            for t in (1,2,19):
                h = F(1,32*t)
                D = ceil(384*t/a)
                self.assertEqual(12/(a*D),h)
                self.assertGreaterEqual(F(9,5)*h,F(1,20*t))
                self.assertGreaterEqual(F(9,10)*(h+(F(4,5)-h)*F(31,32)),F('0.6975'))
        for ell in (1,3,9,14):
            D = 3*ell+3
            theta = [min(1,F(j,ell),F(D-1-j,ell)) for j in range(D)]
            self.assertEqual(sum((1-x)**2 for x in theta),F((ell+1)*(2*ell+1),3*ell))
            self.assertEqual(sum((x-y)**2 for x,y in zip(theta,theta[1:])),F(2,ell))

    def test_integer_channels(self):
        for k in (2,3,4,8,12):
            m = 2*k
            N = 64*m*m
            plus,minus = alternating([F(0),F(1)]+[F(64*j*j) for j in range(1,m+1)])
            for j in range(m+1):
                self.assertEqual(expectation(plus,lambda x:x**j),
                                 expectation(minus,lambda x:x**j))
            r = 1-expectation(plus,lambda x:x)/N
            self.assertGreaterEqual(plus[0],F(63,67))
            self.assertTrue(F(46,100)<plus[0]/(2*r)<=F(1,2))
            self.assertLessEqual(float(plus[0]),eta(m,1/N)+1e-13)
            for j in range(1,m+1,2):
                self.assertEqual(plus[64*j*j]/plus[0],
                                 F(2*factorial(m)**2,(64*j*j-1)*factorial(m+j)*factorial(m-j)))


class Mechanics(unittest.TestCase):
    def test_distances_choose_springs(self):
        X = [F(1),F(101,100)]
        Y = [F(108,100),F(111,100)]
        Z = [F(116,100),F(119,100)]
        bands = [X,Y,Z,[a+b for a in X for b in Y],
                 [a+b for a in X for b in Z],[a+b for a in Y for b in Z]]
        for first,second in zip(bands,bands[1:]):
            self.assertLess(max(first),min(second))
        self.assertLess(max(bands[-1]),F(8,5)**2)
        self.assertGreater(min(X)+min(Y)+min(Z),F(8,5)**2)
        for x in X:
            for y in Y:
                self.assertEqual(y,Y[int(x+y>F(21,10))])
                self.assertTrue(1 <= (x+y)**2/(4*x*y) <= F(101,100)**2)

    def test_random_clamped_plane(self):
        # Directly sum the two physical diagonals; arbitrary non-affine interior.
        rng = np.random.default_rng(138)
        u = np.sqrt(rng.uniform(1,1.01,8))
        v = np.sqrt(rng.choice([1.08,1.11],size=7))
        x,y = np.r_[0,u.cumsum()], np.r_[0,v.cumsum()]
        for scale in (0, .1, 3):
            w = np.zeros((len(x),len(y),2))
            w[:,:,1] = x[:,None]
            w[1:-1,1:-1] += scale*rng.normal(size=w[1:-1,1:-1].shape)
            integral = energy = 0.
            for i,a in enumerate(u):
                for j,b in enumerate(v):
                    norm = sqrt(a*a+b*b)
                    d1 = (w[i+1,j+1]-w[i,j]) @ [a,b] / norm
                    d2 = (w[i+1,j]-w[i,j+1]) @ [a,-b] / norm
                    integral += (d1-d2)*norm/2
                    energy += (a*a+b*b)/(2*a*b)*(d1*d1+d2*d2)
            area = x[-1]*y[-1]
            self.assertAlmostEqual(integral,area,places=10)
            self.assertGreaterEqual(energy+1e-11,area)
            if not scale:
                self.assertAlmostEqual(energy,area,places=10)

    def test_reset_on_zero_columns(self):
        rng = np.random.default_rng(81)
        x = np.r_[0,np.cumsum(np.sqrt(rng.uniform(1,1.01,14)))]
        for mask in range(64):
            zero = {1,13} | {3+2*j for j in range(5) if mask>>j & 1}
            u = {i:x[max(j for j in zero if j<=i)]-x[i] for i in range(1,14)}
            for i in range(1,13):
                if i in zero or i+1 in zero:
                    continue
                for t in (0,.37,1):
                    dx = x[i+1]-x[i]
                    self.assertAlmostEqual(dx+t*(u[i+1]-u[i]),(1-t)*dx)

    def test_projection_moments_and_time(self):
        rng = np.random.default_rng(2026)
        A = rng.normal(size=(11,6))
        b = rng.normal(size=11)
        lam,vec = np.linalg.eigh(A @ A.T)
        weights = (vec.T @ b)**2
        zero = lam < 1e-11
        G = weights[zero].sum()
        residual = b-A @ np.linalg.lstsq(A,b,rcond=None)[0]
        self.assertAlmostEqual(G,residual @ residual)
        upper = lam.max()*1.01
        scale = lam[~zero].min()/upper
        lam[zero] = 0
        for m in (1,2,4,9):
            z = (1+scale-2*lam/upper)/(1-scale)
            K = (1+np.polynomial.chebyshev.chebval(z,[0]*m+[1]))*eta(m,scale)/2
            self.assertGreaterEqual(weights @ K+1e-10,G)
            self.assertLessEqual(weights @ K,G+eta(m,scale)*(b @ b-G)+1e-10)
        T = 4.
        times = np.linspace(0,T,12001)
        signal = np.cos(times[:,None]*np.sqrt(lam)) @ weights
        integrand = 2*(1-times/T)*signal/T
        avg = ((integrand[:-1]+integrand[1:])*np.diff(times)).sum()/2
        exact = weights @ np.sinc(T*np.sqrt(lam)/(2*pi))**2
        self.assertAlmostEqual(avg,exact,places=6)
        self.assertGreaterEqual(exact,G)


if __name__ == "__main__":
    unittest.main(verbosity=2)
