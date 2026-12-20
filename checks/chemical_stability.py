"""Finite checks for Theorem 86.  No box enumeration is used as a
replacement for the uniform rare-event or thermodynamic-limit arguments.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random
import unittest


PERIOD = 653
VOLUME = 1306
NVAR = 265
BET = F(NVAR, PERIOD)


def endpoints(u, i):
    """A endpoint (a,b,layer) and B endpoint in the layer chart."""
    a,b,h=u
    return ('A',a,b,h), ('B',a-(i==1),b-(i==2),h+(i==0))


def census(xi, y):
    lines=Counter()
    for i in range(PERIOD):
        if i<388:
            l=6+int(i<abs(xi))*(1 if xi>0 else -1)
            lines.update((l,1,1,1))
            if i<194: lines.update((1,1))
        else:
            lines.update((3-y[i-388],3,1,1))
    return lines


def dyadic_flow(data,n):
    """Construct a flow equalizing charges on a 3-D array, no periodic edges."""
    original=data.copy()
    v=defaultdict(F)
    r=1
    while r<n:
        for i in range(3):
            change=data.copy()
            for x in product(range(n),repeat=3):
                if x[i]%(2*r):continue
                line=[x[:i]+(x[i]+s,)+x[i+1:] for s in range(2*r)]
                mean=sum(data[y] for y in line)/(2*r)
                bal=F()
                for a,b in zip(line,line[1:]):
                    bal+=data[a]-mean
                    v[a,b]+=bal
                    v[b,a]-=bal
                for a in line:change[a]=mean
            data=change
        r*=2
    return v, original, data


class Stability(unittest.TestCase):
    def test_census_and_imbalance(self):
        rng=Random(86)
        for _ in range(21):
            y=[rng.randrange(-1,2)for _ in range(NVAR)]
            for xi in [0,50,-50,-388,388]:
                c=census(xi,y)
                s=sum(i*k for i,k in c.items())
                self.assertEqual(s,6000+xi-sum(y))
                self.assertEqual(sum(c.values()),3000)
                self.assertEqual(c[1],2082)
                U=sum(max(i-5,0)*k for i,k in c.items())
                self.assertEqual(U,388+xi)
                self.assertEqual(5*1500-(1500+s)+U-388,sum(y))
                self.assertEqual(sum(max(i-2,0)*k for i,k in c.items()),
                                 2082+xi-sum(y))
                self.assertEqual(sum(max(i-4,0)*k for i,k in c.items()),776+xi)
                self.assertEqual(sum(2*k for i,k in c.items() if i>=4),
                                 776+2*y.count(-1))
                self.assertEqual(c[3],530-y.count(-1)-y.count(1))
                w=sum(max(5-i,0)*k for i,k in c.items())-4*388
                self.assertEqual(w-6*VOLUME,sum(y))
                x=F(1500,1500+s)
                self.assertEqual(x-F(1500,7500+xi),
                                 F(1500*sum(y),(7500+xi)*(1500+s)))

    def test_coarse_cell_and_charge(self):
        y=[0]*388+[-1,1,0]*88+[1]
        self.assertEqual(len(y),PERIOD)
        def bidx(v):return v[1],v[2]//PERIOD,v[3]
        u0=(0,0,0)
        total=Counter()
        touch=set()
        adj=defaultdict(set)
        for a,b,h in product(range(-1,2),range(-1,PERIOD+1),range(-1,2)):
            row=[2+y[b%PERIOD],2,4,4] if b%PERIOD>=388 else [0,4,4,4]
            for i,w in enumerate(row):
                v,u=endpoints((a,b,h),i)
                if w==0:continue
                total[v]+=w
                total[u]+=w
                if bidx(v)==bidx(u)==u0:
                    adj[v].add(u)
                    adj[u].add(v)
                elif bidx(v)==u0:touch.add(bidx(u))
                elif bidx(u)==u0:touch.add(bidx(v))
        self.assertEqual(touch,{x for x in product((-1,0,1),repeat=3)
                                if sum(map(abs,x))==1})
        seen=set()
        stack=[('A',0,0,0)]
        while stack:
            v=stack.pop()
            if v in seen:continue
            seen.add(v)
            stack.extend(adj[v]-seen)
            self.assertEqual(total[v]-12,y[v[2]])
        self.assertEqual(len(seen),VOLUME)
        self.assertEqual(sum(total[x]-12 for x in seen),2*sum(y))

    def test_projection_lower_bounds(self):
        # H >= 8 sqrt(6r), and H-(2r+12)>0 exactly up to 83
        for r in range(1,84):
            self.assertGreater(384*r,(12+2*r)**2)
        self.assertLess(384*84,(12+168)**2)
        # Stronger cut with some b_1 reserved for the 01 alternating paths.
        # Verify the rational comparisons independently, without rounded roots.
        for r in range(84,156):
            for M in range(1,r+1):
                square=F(64*11,9)*(M-F(1,4))*(1+F(r,M))**2
                self.assertGreater(square,(12+2*r-F(4*M,3))**2)
                self.assertGreater(square,(2*r+F(2*(155-r),3)-F(4*M,3))**2)

    def test_signed_cut_identities(self):
        rng=Random(442)
        V=list(range(10))
        edges=[(i,j)for i in V for j in V if i<j and rng.random()<.46]
        w={e:rng.randrange(1,5)for e in edges}
        c=Counter()
        for (i,j),s in w.items():
            Fij=F(rng.randint(1-9*s,9*s-1),9)
            c[i,j],c[j,i]=s-Fij,s+Fij
        for flags in product((False,True),repeat=len(V)):
            d=sum(sum(c[i,j] for j in V)-12 for i in V if flags[i])
            inside=sum(s for (i,j),s in w.items() if flags[i]and flags[j])
            cut=sum(s for (i,j),s in w.items() if flags[i]!=flags[j])
            ext=sum(s for (i,j),s in c.items() if flags[i]and not flags[j])
            inc=sum(s for (i,j),s in c.items() if flags[j]and not flags[i])
            self.assertEqual(2*(inside-6*(sum(flags)-1)),12+d-ext)
            self.assertEqual(2*(inside+cut-6*sum(flags)),d+inc)

    def test_dyadic_conservation(self):
        n=8
        rng=Random(653)
        data={x:F(rng.randrange(-265,266),653)for x in product(range(n),repeat=3)}
        flow,old,new=dyadic_flow(data,n)
        divergence=Counter()
        for (a,b),z in flow.items():
            self.assertEqual(sum(abs(i-j)for i,j in zip(a,b)),1)
            self.assertEqual(z,-flow[b,a])
            divergence[a]+=z
        self.assertEqual(len(set(new.values())),1)
        self.assertEqual(new[(0,0,0)],sum(old.values())/n**3)
        for a in data:self.assertEqual(old[a]-divergence[a],new[a])

    def test_scales(self):
        for m in (83,155,247):
            a=m+1
            kappa=F(1,2000*a)
            self.assertLess(4*a*2*kappa,F(1,4))
            self.assertGreater(4*a*(1-2*kappa),2*m)
            R=1
            while R<=(8*a)**3+2:R*=2
            self.assertLess(F(2*m*(8*a)**3,R**3),F(1,4))
            # Exact powers after the union bound.
            self.assertEqual(a-3*F(a,3),0)
        self.assertEqual(F(156,3)-1,51)
        self.assertEqual(F(84,3),28)


if __name__ == "__main__":
    unittest.main()
