"""Exact incidence, pressure and finite-enhancement tests for Theorem 90.

A graph with six body variables per vertex and five ternary edge capacities.
The two outer vertices are wired only in one of the two tests. Free saturation
can be enforced by putting all variable edges at their upper values.
"""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product,combinations
import unittest


def partitions(n):
    if n==1:
        yield (0,)
        return
    for z in partitions(n-1):
        for k in range(max(z)+2):
            yield z+(k,)


n=6
ports=(4,5)
links=((0,1),(1,2),(2,3),(3,0),(0,2))
base={(1,3):4,(0,4):4,(1,4):3,(2,5):4,(3,5):3}
patterns=tuple(product((-1,0,1),repeat=len(links)))
ALL=tuple(combinations(range(n),2))


def rows(wired):
    """Cost and indicators, using the original labels even after wiring."""
    for z in partitions(n):
        if wired and z[4]!=z[5]:
            continue
        fixed=6*(n-int(wired)-1-max(z))
        fixed+=sum(k for (i,j),k in base.items()if z[i]!=z[j])
        yield (fixed,tuple(i for i,(a,b) in enumerate(links) if z[a]!=z[b]),
               frozenset((i,j) for i,j in ALL if z[i]==z[j]))


Cost={wired:list(rows(wired)) for wired in (False,True)}


@lru_cache(None)
def info(y,wired):
    """All optimal partitions; an extra edge is spanned iff some optimum
    keeps its endpoints in one part."""
    ranked=[(v+sum(3+y[i] for i in links_cut),s)
            for v,links_cut,s in Cost[wired]]
    r=min(x for x,_ in ranked)
    saturated=frozenset.union(*(s for x,s in ranked if x==r))
    return r,saturated


def pi(y,w):
    return sum(base.values())+3*len(y)+sum(y)-info(y,w)[0]


def change(y,i,v):
    return y[:i]+(v,)+y[i+1:]


def prob(y,eps,x):
    out=F(1)
    for k in y:
        out*=1-eps if not k else (eps+x*k)/2
    return out


def field_derivative(eps,x,wired):
    """Two independent expressions for a derivative of the finite law."""
    direct=F()
    local=F()
    for y in patterns:
        weight=prob(y,eps,x)
        direct+=weight*pi(y,wired)*sum(F(k,1)/(eps+x*k) for k in y if k)
        for i,k in enumerate(y):
            if k:continue
            edge=tuple(sorted(links[i]))
            for s in (-1,0):
                z=change(y,i,s)
                local+=weight/(2*(1-eps))*int(edge in info(z,wired)[1])
    return direct, local


class PinnedPressure(unittest.TestCase):
    def test_root_difference_and_edge_increment(self):
        examples=0
        for y in patterns:
            r,f=info(y,False)
            R,w=info(y,True)
            self.assertTrue(0<=r-R<=6)
            self.assertLessEqual(f,w)
            I={k for k in range(4)if (k,4)in w}
            self.assertEqual({ab for ab in w if ab[1]<4},
                             {ab for ab in f if ab[1]<4}|set(combinations(sorted(I),2)))
            examples+=sum(1 for x in w-f if x[1]<4)
            for i,(a,b) in enumerate(links):
                if y[i]==1:continue
                z=change(y,i,y[i]+1)
                for wire in (False,True):
                    inc=pi(z,wire)-pi(y,wire)
                    self.assertEqual(inc, int(tuple(sorted((a,b))) in info(y,wire)[1]))
        self.assertGreater(examples,0)

    def test_test_edge_and_finite_enhancement(self):
        top=(1,)*len(links)
        self.assertTrue(all(pair in info(top,False)[1] for pair in ALL if pair[1]<4))
        cases=0
        for y in patterns:
            f,w=info(y,False),info(y,True)
            df=info(top,False)[0]-f[0]
            dw=info(top,True)[0]-w[0]
            self.assertGreaterEqual(df,dw)
            for p in ALL:
                if p[1]>=4:continue
                fp=df-int(p not in f[1])
                wp=dw-int(p not in w[1])
                self.assertGreaterEqual(fp,wp)
                if p in w[1]-f[1]:
                    self.assertGreaterEqual(df,dw+1)
                    cases+=1
                    z=y
                    evidence=0
                    for i in range(len(z)):
                        while z[i]<1:
                            v=change(z,i,z[i]+1)
                            evidence+=pi(v,True)-pi(z,True)-pi(v,False)+pi(z,False)
                            z=v
                    self.assertGreater(evidence,0)
                    self.assertEqual(evidence,df-dw)
        self.assertGreater(cases,0)

    def test_interpolations_and_surface_integral(self):
        eps=F(2,3)
        xs=[eps*i/4 for i in range(-3,4)]
        vals={}
        for w in (True,False):
            vals[w]=[]
            for x in xs:
                a,b=field_derivative(eps,x,w)
                self.assertEqual(a,b)
                vals[w].append(a)
            self.assertEqual(vals[w],sorted(vals[w]))
        diff=[a-b for a,b in zip(vals[True],vals[False])]
        self.assertGreater(min(diff),0)
        # The derivative is of degree at most four; integrate its interpolant.
        integral=F()
        for i,x in enumerate(xs[:5]):
            coeff=[diff[i]]
            for j,u in enumerate(xs[:5]):
                if i==j:continue
                c=[F()]*(len(coeff)+1)
                for k,b in enumerate(coeff):
                    c[k]-=b*u/(x-u)
                    c[k+1]+=b/(x-u)
                coeff=c
            integral+=sum(v*(eps**(j+1)-(-eps)**(j+1))/(j+1)for j,v in enumerate(coeff))
        self.assertLessEqual(integral,6)
        self.assertEqual(integral,sum((pi(y,True)-pi(y,False))*
                           (prob(y,eps,eps)-prob(y,eps,-eps)) for y in patterns))


if __name__=='__main__':
    unittest.main()
