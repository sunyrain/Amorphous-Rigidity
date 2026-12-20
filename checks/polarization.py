"""Algebra checks for the acoustic projection and polarization bounds."""
from fractions import Fraction as Q
import itertools as it
from math import pi
import random
import unittest
try:
    from .chain_energy import add,mul,mv,mm,trans,rank,solve
    from .chain_observables import dot
    from .inclusion import sphere_average,isotropic,sym,residual,W
    from .intermediate import axes
except ImportError:
    from chain_energy import add,mul,mv,mm,trans,rank,solve
    from chain_observables import dot
    from inclusion import sphere_average,isotropic,sym,residual,W
    from intermediate import axes


indices = tuple(it.product(range(3),repeat=3))
def random_D(rng):
    d = {(i,j,k):rng.randint(-9,9) for i,j,k in indices}
    return {(i,j,k):d[min(i,j),max(i,j),k] for i,j,k in indices}

def norm2(d):
    return sum(x*x for x in d.values())

def quadratic(d,n):
    return [sum(Q(d[i,j,k]*n[j]*n[k],dot(n,n)) for j,k in it.product(range(3),repeat=2))
            for i in range(3)]

def gram(a):
    return mm(trans(a),a)


class PolarizationTests(unittest.TestCase):
    def test_recovery(self):
        rng=random.Random(995)
        for _ in range(10):
            d=random_D(rng)
            a=[quadratic(d,n) for n in axes]
            b={}
            for i,j,k in indices:
                if j==k:b[i,j,k]=a[j][i]
                else:
                    b[i,j,k]=quadratic(d,add(axes[j],axes[k]))[i]-(a[j][i]+a[k][i])/2
            self.assertEqual(d,{(i,j,k):b[i,j,k]+b[j,i,k]-b[k,i,j] for i,j,k in indices})
            s={(i,j,k):Q(d[i,j,k]+d[j,k,i]+d[k,i,j],3) for i,j,k in indices}
            self.assertEqual(4*norm2(b),norm2(d)+3*norm2(s))
            values=a+[quadratic(d,add(axes[j],axes[k])) for j,k in it.combinations(range(3),2)]
            self.assertLessEqual(norm2(d),20*sum(dot(x,x) for x in values))
            self.assertLessEqual(norm2(d),30*sphere_average(lambda n:dot(quadratic(d,n),quadratic(d,n))))

    def test_lost_directions(self):
        # 18 original components and 18 measured components; dropping any
        # propagation direction from this design destroys injectivity.
        dirs=axes+[add(axes[j],axes[k]) for j,k in it.combinations(range(3),2)]
        columns=[]
        for i,j,k in indices:
            if i>j:continue
            d={t:int(t in [(i,j,k),(j,i,k)]) for t in indices}
            columns.append(sum([quadratic(d,n) for n in dirs],[]))
        self.assertEqual(rank(columns),18)
        for i in range(6):
            self.assertEqual(rank([c[:3*i]+c[3*i+3:] for c in columns]),15)

    def test_spectral_variance_identity(self):
        rng=random.Random(541)
        for _ in range(13):
            A=[[rng.randrange(-9,11) for j in range(5)] for i in range(9)]
            H=gram(A)
            G=[r[:3] for r in H[:3]]
            hh=mm(H,H)
            gg=mm(G,G)
            self.assertEqual(sum(hh[i][i]-gg[i][i] for i in range(3)),
                             sum(x*x for r in H[3:] for x in r[:3]))

    def test_invisible_longitudinal(self):
        a=(1,2,-3)
        for n in it.product(range(-2,3),repeat=3):
            if not any(n):continue
            S=[[Q(n[i]*a[j]+n[j]*a[i],2)-(i==j)*dot(a,n) for i in range(3)]
               for j in range(3)]
            h=mv(S,n)
            self.assertFalse(dot(n,h))
            self.assertEqual(h,[Q(x*dot(n,n)-y*dot(a,n),2) for x,y in zip(a,n)])
            self.assertTrue(any(h))

    def test_ellipsoid_factor(self):
        # For diagonal(a^2,b^2,b^2) a polar integral is 1/(a b^2).
        for a,b in [(1,1),(.5,1),(1,2),(2,3)]:
            N=20000
            z=sum((b*b+(a*a-b*b)*((k+.5)/N)**2)**(-1.5)/N for k in range(N))
            self.assertAlmostEqual(z,1/(a*b*b),6)

    def test_algebraic_miss(self):
        # x=y=z diagonal stress choice n parallel a in section 6.
        for K,G in it.product([1,2,5],[1,3,8]):
            C=isotropic(K,G)
            F=solve(C,[0,-1,-1,0,0,0])
            self.assertLess(F[1],0)
            self.assertGreater(W(C,residual(C,F,(1,0,0))),0)

if __name__=='__main__':
    unittest.main()
