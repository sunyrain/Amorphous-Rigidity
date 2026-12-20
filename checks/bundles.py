"""Whole-board counts for the fixed-density version of the Ge-Se networks."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
import unittest


def counts(m, D, R, R0, h, e, i, p=None, q=Q(347, 1000)):
    H, L = m*h, 128*(D*m*m*e+m*h)
    uturn = (m-1)*h
    E, I = m*m*e+uturn, m*m*i
    T = m*m*(R*e-2*i) + R0*uturn
    g = 4*L + 2*T
    if p is None:
        p = Q(7*L-4*H+3*T+2*E-2*I-4*g*q, m*m*(8*e+R*e-2*i))
    W, Tw = 2*p*m*m*e, p*m*m*(R*e-2*i)
    U = T-Tw-4*E+2*W
    n = Counter({1: 7*L-4*H+3*T+2*E-2*I-4*W-Tw,
                 3: 4*H+L+2*E+W+2*Tw, 5: 2*I, 9: W})
    b5 = 10*L+8*H+8*T-12*E+8*I+18*W
    return g, n, U, b5, p


def adjust(g, n, U, b5, x):
    j = g*(1/x-1)-b5
    data = n.copy()
    data[5] += U-abs(j)/2
    data[3 if j < 0 else 7] += abs(j)/2
    return data, j


def enumerate_endpoints(m, D, R, R0, edges, wide, inactive):
    # Count the actual runs on each board and the outgoing strips separately.
    # All edges may share the same pair of boards. Track both ports of a loop.
    d = Counter(v for edge in edges for v in edge)
    w = Counter(v for j in wide for v in edges[j])
    chains = Counter()
    ge = free = 0
    rods = [(j in wide, R, j in inactive) for j in range(len(edges))
            for t in range(m*m)]
    for v in d:
        for layer in range(m):
            cols = 64*(D*m*d[v]+2)
            used = m*d[v]+(layer != 0)+(layer != m-1)
            ge += 4*cols
            chains[1] += 3*cols
            chains[1] += 4*(cols-1-w[v]*m)
            chains[3] += 4*w[v]*m + 4
            chains[3] += cols//2-used
            chains[3] += cols//2-m*w[v]
            chains[9] += w[v]*m
            if layer:
                rods.append((False, R0, False))
    for is_wide, r, broken in rods:
        rows = r-2*broken
        ge += 2*rows
        chains[1] += 2*(r+1-3*broken)
        chains[5] += 2*broken
        chains[3 if is_wide else 1] += rows
        chains[3] += rows if is_wide else 4
        if not is_wide:
            free += rows-4
    return ge, chains, free


class Bundles(unittest.TestCase):
    def test_board_counts(self):
        edges=[(0,1),(0,1),(0,2),(0,3),(3,1),(1,2),(2,3)]
        e=len(edges)
        off={0,3,5}
        for m,D,nw in product([1,2,3,5],[1,7],[0,3,e]):
            args=m,D,14,18
            g, n, U, b5, p=counts(*args,4,e,len(off),Q(nw,e))
            # Average uniformly over the placement of wide labels. The formulas
            # are for the intensity, not for a finite sample with correlated marks.
            instances=[enumerate_endpoints(*args,edges,set(w),off)
                       for w in combinations(range(e),nw)]
            z=len(instances)
            self.assertTrue(all(a==g for a,b,c in instances))
            self.assertEqual(sum(c for a,b,c in instances),U*z)
            for ell in n:
                self.assertEqual(sum(b[ell] for a,b,c in instances),n[ell]*z)
            self.assertEqual(sum(n.values())+U,2*g)
            self.assertEqual(sum(l*v for l,v in n.items())+5*U,b5)
            self.assertGreater(4*g-b5,0)

    def test_fixed_density_counting(self):
        # Arbitrary auxiliary positions per volume, illustrative exact rational
        # constants only. No assertion about the physical clearance constants.
        nu=Q(1,10000)
        rho_Y,A0=Q(3,11),Q(1,50)
        h,e=Q(4,3),Q(200,3)
        rho=2*rho_Y*e*nu**2/A0**3
        for D,off in product([9,101],[0,e/3,e]):
            prev=1
            for R in [10**6+2,10**7+2,10**8+2]:
                m=int(R*nu)
                g,n,U,b5,p=counts(m,D,R,1002,h,e,off)
                k3=rho_Y*g/rho
                self.assertEqual(rho_Y*g/k3,rho)
                err=abs(k3/(R*A0)**3-1)
                self.assertLess(err,prev)
                prev=err
                self.assertTrue(Q(1,5)<p<Q(3,10))
                self.assertEqual(n[1]/(4*g),Q(347,1000))
                for j in [18,19,20,21,22]:
                    x=Q(j,100)
                    a,J=adjust(g,n,U,b5,x)
                    self.assertTrue(abs(J)<2*U)
                    self.assertEqual(sum(a.values()),2*g)
                    self.assertEqual(sum(l*v for l,v in a.items()),g*(1/x-1))
                    f=x/g*(6*h+sum(max(l-5,0)*v for l,v in a.items()))
                    self.assertEqual(f,x/g*(6*h+max(J,0)+4*n[9]))
                    self.assertTrue(0<=f-max(0,1-5*x)<=Q(200*D,R))

    def test_limiting_chain_fractions(self):
        R=10**11+2
        g,n,u,b,p=counts(10**5,33,R,1002,1,500,100)
        a,j=adjust(g,n,u,b,Q(1,5))
        self.assertGreater(j,0)
        for l,v in [(1,694),(3,112),(5,194),(7,0),(9,0)]:
            self.assertLess(abs(a[l]/(2*g)-Q(v,1000)),Q(1,10**6))


if __name__=='__main__':
    unittest.main()
