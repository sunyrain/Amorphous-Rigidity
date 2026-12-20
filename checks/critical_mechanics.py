"""Exact finite tests for critical elasticity. The infinite-limit arguments
and the random-field construction are in CRITICAL_MECHANICS.md.
"""
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import critical_mechanics as c, diamond_geometry as d

E=c.E
Z=c.Z
def sumv(*xs):
    return tuple(map(sum,zip(*xs)))

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def inverse(a):
    m,p,_=c.red([x+y for x,y in zip(a,E)])
    assert p==(0,1,2)
    return tuple(v[3:] for v in m)

def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j * col * det([r[:j]+r[j+1:] for r in a[1:]])
               for j,col in enumerate(a[0]) if col)

class Critical(unittest.TestCase):
    def test_alternative_hard_seed(self):
        seed,s,j,r=c.near_certificate()
        self.assertEqual(seed[2][-1],150587031)
        self.assertEqual(r,12)
        self.assertTrue(F(1,100000)<abs(s)<F(12,10**6))
        self.assertTrue(F(5,10**25)<min(j)<F(51,10**26))
        self.assertEqual(j,j[::-1])
        self.assertEqual(c.certificate()[4],12)
        for a in (None,seed):
            loads,bases,resp,jacs,_=c.certificate(a)
            self.assertEqual(c.null(c.bloch(seed=a)),())
            self.assertEqual(len(c.null(c.bloch((1,1,1,1),a))),3)
            for k,w in enumerate(loads):
                self.assertEqual(sumv(*(w[u:u+6] for u in range(0,24,6))),Z+Z)
                v=sumv(*(c.torque_about(w[6*i:6*i+6],c.geom(i,a)[-1]) for i in range(4)))
                self.assertEqual(v,Z+Z)
                self.assertEqual(bases[k],c.T(bases[k]))
                for i,b in enumerate(E,1):
                    # V L^{-T} e_i is the outward area vector.
                    x,y=(c.scale(F(1,d.S),d.lattice(E[(i-1+m)%3])) for m in (1,2))
                    area=d.cross(x,y)
                    self.assertEqual(c.lin(bases[k],area),
                                     c.scale(-16*F(d.D,d.S)**3,w[6*i:6*i+3]))
            for i in range(4):
                legs=c.geom(i,a)
                def work(z):
                    p=(Z,z[:3],z[3:],legs[-1])
                    return tuple(d.dot(h,w[6*i:6*i+6])
                                 for w in loads for h in c.hinges(p))
                z=legs[1]+legs[2]
                self.assertEqual(work(z),Z+Z)
                cols=[work(add(z,tuple(int(i==k) for k in range(6)))) for i in range(6)]
                self.assertEqual(det(cols),jacs[i])

    def test_soft_base_and_slot_choice(self):
        shared=tuple(d.SEEDS.items())
        r,t,s=c.planar_certificate()
        self.assertEqual(tuple(d.SEEDS.items()),shared)
        self.assertTrue(285433724**2<r<285433725**2)
        self.assertGreater(t,F(21,100)*d.S**3)
        self.assertGreater(s,F(1,16))
        for i in range(4):
            self.assertEqual(abs(det(tuple(d.transform(i,b) for b in E))),1)
            for l in (1,2,3):
                p=c.seedpath(i,l)
                self.assertEqual(p[-1],d.sub((d.D,)*3,d.lattice(d.OFF[i])))
                self.assertTrue(d.hinge_bound(p,F(1,4)))
        # A common 1.3e-4 perturbation at any atom preserves all margins.
        t=F(13,10**5)
        self.assertLess(2*t,F(2854337-2750000,10**6))
        self.assertLess(6*t*F(238,100)**2,F(5,1000))
        self.assertLess(2*t*2*(1+F(238,100)+F(501,100)),F(1,100))

    def test_align_and_normal_cost(self):
        n,v=c.plane_data()
        self.assertEqual(n,(F(14554063,190913955),F(176359892,190913955),-1))
        for i,vs in enumerate(v,1):
            g=c.geom(i,c.CSEED)
            self.assertGreater(abs(det(vs)),F(1,10**13))
            for w in vs:
                self.assertLess(sum(map(abs,w)),F(31,10))
                self.assertLessEqual(abs(d.dot(w,g[3])),F(265,10**8))
                for x in g[1:3]:
                    p=c.project(w,x)
                    self.assertEqual(d.dot(w,p),0)
                    self.assertLess(d.dot(d.sub(p,x),d.sub(p,x)),F(51,10**7)**2)
        for rows in product(*v):
            inv=inverse(rows)
            self.assertLess(max(sum(map(abs,x)) for x in inv),F(22,10))
            self.assertGreater(abs(det(rows)),F(17,10))
            worst=[d.dot(tuple(map(abs,w)),(F(1,10**7),)*3)
                   +abs(d.dot(w,c.geom(i)[-1])) for i,w in enumerate(rows,1)]
            self.assertTrue(all(d.dot(tuple(map(abs,x)),worst)<F(66,10**7) for x in inv))
            gradients=[c.scale(F(1,10**7),r) for r in E]
            y=c.align(rows,gradients)
            for i,w in enumerate(rows,1):
                _,p,q,b=c.geom(i,c.CSEED)
                b=sumv(b,y,gradients[i-1])
                p,q=(c.project(w,x) for x in (p,q))
                # Full three cross-star distances Aq, pq, pB, all at zero cost.
                for x in [q,d.sub(q,p),d.sub(b,p)]:
                    self.assertEqual(d.dot(w,x),0)

    def test_moments_of_layer_slips(self):
        _,v=c.plane_data()
        for i,vs in enumerate(v,1):
            inv=inverse(c.T(vs))
            for target in E+((2,4,9),):
                coeff=c.lin(inv,target)
                self.assertEqual(c.lin(c.T(vs),coeff),target)
                for q in (F(1,3),F(1,17),F(1,2203)):
                    y=[c.scale(t/q,r) for t,r in zip(coeff,vs)]
                    self.assertEqual(c.scale(q,sumv(*y)),target)
                    for j,w in enumerate(y):
                        self.assertEqual(d.cross(w,vs[j]),Z)
        for r in (F(1),F(1,4),F(1,10007)):
            fraction=(2*(1-(1-r)**3)+6*r)/10
            self.assertLessEqual(fraction,F(6,5)*r)
            # Exact finite telescoping identity for any decreasing tail.
            rho=[r/(1+F(7,10)*h) for h in range(13)]
            b=[(x-y)/(1-y) for x,y in zip(rho,rho[1:])]
            p=1-rho[-1]
            for j in reversed(range(len(b))):
                p*=1-b[j]
                self.assertEqual(1-p,rho[j])

    def test_age_recursion_and_discrepancy(self):
        # Stationary first and second moment recurrences, including simultaneous
        # failures and simultaneous successes of the two Bernoulli lines.
        for q in (F(1,3),F(1,100),F(2,7)):
            a=(1-q)/q
            a2=(1-q)*(2-q)/q**2
            self.assertEqual(a,(1-q)*(a+1))
            self.assertEqual(a2,(1-q)*(a2+2*a+1))
            self.assertEqual(q*(a+1),1)
            self.assertEqual(q*(a2+2*a+1),(2-q)/q)
            for d0 in (0,q/7,q,2*q):
                gap=(d0/(q+F(d0,2)))*(2-q)/q**2
                self.assertEqual(gap,(1-q-F(d0,2))*gap+d0*(a2+2*a+1))
                self.assertLessEqual(gap,2*d0/q**3)
        for h in range(10):
            R=4**h
            self.assertLessEqual(F(2*(2*R+1),(2*R+1)*(2*R+2)),F(1,R))
        self.assertLess(sum(F((1+h)**2,2**h) for h in range(80)),12)

    def test_finite_radius_corrector(self):
        for N in range(1,18):
            def h(i):
                return (17*i*i+31*i+2)%11-5
            def g(i):
                return sum(F(N-j,N)*h(i-j) for j in range(N))
            for k in range(-N,N+1):
                self.assertEqual(g(k)-g(k-1),h(k)-sum(F(h(k-j),N) for j in range(1,N+1)))

if __name__=='__main__':
    unittest.main()
