"""Finite rational checks for weak links and the two rigid fits in theorem 72."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import unittest
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research.hidden_channels import sparse_law


def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def rank(rows):
    basis={}
    for v in rows:
        v=list(map(F,v))
        for i in range(len(v)):
            a=v[i]
            if not a:continue
            if i not in basis:
                basis[i]=[z/a for z in v]
                break
            v=[u-a*w for u,w in zip(v,basis[i])]
    return len(basis)


def alpha(m,g,t):
    if g==0:return F(1)
    return m*t/(m*t+g)


def sn(x,h,b):
    """One longitudinal ramp along a positive edge."""
    return max(0,min(1,F(x-h-b,8*h-2*b)))


def steep(x,m,b,gaps):
    h=m*b
    return sum(max(0,min(1,F(x-(h+8*b*j+2*b),4*b))) for j in gaps)*F(1,len(gaps))


def taper(x,h,b):
    return max(0,min(1,1-F(max(0,-x-b,x-h-b),h//4-b)))


def rigid_coeffs(p,m,b,gaps):
    """Interpolation weights on one cube, with a rod on each lower edge."""
    h=m*b
    s=[sn(x,h,b) for x in p]
    w={c:product_values(s[i] if e else 1-s[i] for i,e in enumerate(c))
       for c in product((0,1),repeat=3)}
    for i in range(3):
        diff=steep(p[i],m,b,gaps[i])-s[i]
        d=diff*product_values(taper(x,h,b) for j,x in enumerate(p) if i!=j)
        e=tuple(int(i==j) for j in range(3))
        w[e]+=d
        w[(0,0,0)]-=d
    return {c:x for c,x in w.items() if x}


def product_values(items):
    z=1
    for x in items:z*=x
    return z


class WeakChannels(unittest.TestCase):
    def test_conditional_comparison(self):
        for d in (2,4,8,16,32):
            m,a,b=sparse_law(d)
            self.assertGreater(a[0],F(5,6))
            self.assertLessEqual(a[0],F(8,9))
            for u in [F(0),F(2,5),F(1)]:
                w={g:u*a.get(g,0)+(1-u)*b.get(g,0) for g in set(a)|set(b)}
                q=w[0]
                self.assertLess(sum(g*c for g,c in w.items())/(1-q),F(81,4))
                for t in [F(1,32*m),F(1,m),F(7,13),F(1)]:
                    lam=min(1,m*t)
                    lhs=sum(c/alpha(m,g,t) for g,c in w.items() if g)
                    self.assertLessEqual(lhs*lam,(1-q)*F(85,4))
                    self.assertEqual(alpha(m,0,t),1)
                    for g in w:
                        v=alpha(m,g,t)
                        if g:self.assertLessEqual(v,lam)
                        self.assertGreaterEqual(v,t/2)
                        if g<=m*t:self.assertGreaterEqual(v,F(1,2))
                        else:self.assertLessEqual(m*t/g,2*v)

    def test_weighted_average(self):
        m=128
        for t in [F(1,999),F(9,56),F(1)]:
            weights=[alpha(m,i,t) for i in (1,3,6,24)]
            xs=[F(1,5),F(-1,2),F(7,5),F(4)]
            probs=[F(i,10) for i in (1,2,3,4)]
            high=sum(p*w*x*x for p,w,x in zip(probs,weights,xs))
            cost=sum(p/w for p,w in zip(probs,weights))
            self.assertLessEqual(dot(xs,probs)**2,cost*high)
            attainable=[1/w for w in weights]
            self.assertEqual(dot(attainable,probs)**2,
                             cost*sum(p*w*x*x for p,w,x in zip(probs,weights,attainable)))

    def test_chord_measurements(self):
        # Rigid difference about the far centre. Independent samples on each ball.
        centre=(9*2048,1,-2)
        pts=[(0,0,0),(32,0,0),(0,32,0),(0,0,32)]
        rows=[]
        for x,w in product(pts,repeat=2):
            y=tuple(u+v for u,v in zip(centre,w))
            v=sub(x,y)
            rows.append((*v,*cross(w,v)))
            self.assertEqual(dot(v,cross((3,5,-2),v)),0)
        self.assertEqual(rank(rows),6)
        self.assertEqual(rank(rows[:4]),3)
        self.assertLess((F(1,16)+F(18,2000))*F(2000,1999),F(1,8))

    def test_cost_of_jumps(self):
        for m,b,g in [(8,3,(0,)),(12,2,(0,1,6,11)),(16,4,tuple(range(16)))]:
            h=m*b
            jumps=[steep(x+1,m,b,g)-steep(x,m,b,g) for x in range(h,9*h)]
            self.assertEqual(sum(jumps),1)
            self.assertEqual(sum(d*d for d in jumps)*h,F(m,4*len(g)))
            self.assertEqual(max(jumps),F(1,4*b*len(g)))
            for j,delta in enumerate(jumps):
                if delta:
                    a,r=divmod(j,8*b)
                    self.assertIn(a,g)
                    self.assertTrue(2*b<=r<6*b)

    def test_near_rod_plateaus(self):
        m,b=8,4
        gaps=[(0,5),(1,4,7),(0,2,3)]
        h=m*b
        for axis in range(3):
            e=tuple(int(axis==i) for i in range(3))
            for u,v in [(0,0),(h,h),(h+b,h-b),(h+b,h+b),(b,h+b)]:
                for x in range(h,9*h+1,2):
                    p=[u,v];p.insert(axis,x)
                    w=rigid_coeffs(p,m,b,gaps)
                    self.assertEqual(sum(w.values()),1)
                    self.assertTrue(set(w)<={(0,0,0),e})
                    self.assertEqual(w.get(e,0),steep(x,m,b,gaps[axis]))
        for p in product((h,h+b,h+2*b,h+h//4,2*h),repeat=3):
            self.assertEqual(sum(rigid_coeffs(p,m,b,gaps).values()),1)

    def test_truncated_radius_bound(self):
        # Tail sum upper bound used in (W12), including an infinite component.
        for n in [2,3,9,33]:
            radii=[0,1,3,n,n+1,10**10]
            lhs=sum(min(x,n)**2 for x in radii)
            rhs=sum(2*r*sum(x>=r for x in radii) for r in range(1,n+1))
            self.assertLessEqual(lhs,rhs)

if __name__=='__main__':unittest.main()
