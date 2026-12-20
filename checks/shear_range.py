"""Finite checks for the isotropic shear interval in SHEAR_RANGE.md.
The tests concern local identities, not an estimate of the thermodynamic limit.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
import random
import unittest

try:
    from .bundles import counts, adjust
    from .balance import cluster
    from .selenium import rank, diff
except ImportError:
    from bundles import counts, adjust
    from balance import cluster
    from selenium import rank, diff


def raw_switch(n, edges, main, extra):
    # main[j] = one means two crossing networks. extra[j] = one
    # means a finite independent component. Do not pre-contract the caps.
    expanded = []
    for j,(x,y) in enumerate(edges):
        z=n+4*j
        expanded.extend([(x,z),(y,z+1),
                         (y,z+(1-main[j])),(x,z+main[j]),
                         (x,z+2),(x,z+2+(1-extra[j]))])
    return cluster(n+4*len(edges),expanded)


def rates(B,C,d=343):
    h=B+4*C
    e=d*B+(8*d+6)*C
    a=d*B+(4*d+Q(30,32))*C
    return h,e,e-a


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rigid(r,z):
    a,b,c,x,y,w=r
    u,v,t=z
    return (a+y*t-w*v,b+w*u-x*t,c+x*v-y*u)


def rigid_rows(xyz):
    for i,j in combinations(range(len(xyz)),2):
        v=diff(xyz[j],xyz[i])
        row={}
        for k in range(3):
            row[3*i+k]=-v[k]
            row[3*j+k]=v[k]
        yield row


class ShearRange(unittest.TestCase):
    def test_crossing_cap_components(self):
        n=4
        edges=list(combinations(range(n),2))
        words=list(product([0,1],repeat=len(edges)))
        for main in words:
            expected=cluster(n,[e for e,b in zip(edges,main) if b])
            for extra in words:
                self.assertEqual(raw_switch(n,edges,main,extra),
                                 expected+sum(extra))

    def test_counts_of_caps_and_requests(self):
        for d in [1,7,343]:
            for B,C in [(3,32),(7,64)]:
                h,e,off=rates(B,C,d)
                at=Counter()
                for j in range(B):
                    at['nodes']+=1
                    at['always']+=d
                for j in range(C):
                    at['nodes']+=4
                    for s in range(2):
                        at['paired']+=2*d
                        at['passive']+=2*d
                    cap=j%32<5 or j%32>=27
                    at['caps']+=3*cap
                    at['passive']+=6-3*cap
                self.assertEqual((h,e,off),
                    (at['nodes'],sum(at.values())-at['nodes'],at['passive']))

    def test_compositions_and_internal_modes(self):
        for B,C in [(Q(10),Q(9)),(Q(5,8),Q(125,13))]:
            h,e,i=rates(B,C)
            args=1024,51,10**9+2,5002,h,e,i
            for x in [Q(1,5),Q(2001,10000),Q(21,100),Q(11,50)]:
                g,n,U,b5,p=counts(*args,p=None if x==Q(1,5) else Q(0))
                actual,J=adjust(g,n,U,b5,x)
                f0=x*(max(J,0)+4*n[9])/g
                self.assertEqual(f0,x*sum(max(0,l-5)*v for l,v in actual.items())/g)
                self.assertEqual(sum(n*l for l,n in actual.items()),g*(1/x-1))
                self.assertTrue(-2*U<J<2*U)
                if x==Q(1,5):
                    self.assertEqual(actual[1]/(4*g),Q(347,1000))
                    self.assertTrue(0<f0<Q(1,10000))
                else:
                    self.assertEqual(f0,0)
                    self.assertEqual({l for l,v in actual.items() if v},{1,3,5})

    def test_longitudinal_telescope(self):
        rng=random.Random(56004)
        for steps in [2,7,31,57]:
            n=tuple(rng.randint(1,7) for j in range(3))
            z=tuple(rng.randint(-30,30) for j in range(3))
            v=[tuple(rng.randint(-9,9) for j in range(6)) for t in range(steps+1)]
            # The comparison points differ but lie on the very same line.
            w=tuple(a+steps*b for a,b in zip(z,n))
            target=dot(n,diff(rigid(v[-1],w),rigid(v[0],z)))
            changes=[]
            for t in range(steps):
                at=tuple(a+t*b for a,b in zip(z,n))
                changes.append(dot(n,diff(rigid(v[t+1],at),rigid(v[t],at))))
            self.assertEqual(sum(changes),target)
            self.assertLessEqual(target**2,steps*dot(changes,changes))

    def test_anchor_tetrahedron(self):
        # Include extra points on edges, planes and outside the tetrahedron.
        for offsets in product([-1,0,1],repeat=3):
            xyz=[(0,0,0)]
            for k in range(3):
                xyz.append(tuple(8*(i==k)+offsets[k]*(i==(k+1)%3)
                                 for i in range(3)))
            xyz.extend([(3,0,0),(4,4,0),(-8,-5,12),(1,6,-8)])
            self.assertEqual(rank(rigid_rows(xyz)),3*len(xyz)-6)

    def test_hierarchy_cost_and_telescope(self):
        D=0
        ratios=[]
        for l in range(4):
            B=100*(D+5)**4
            D=40*(D+5)*B
            ratios.append(Q((2*D+5)**2,B**3))
        self.assertTrue(all(y<x for x,y in zip(ratios,ratios[1:])))
        self.assertLess(ratios[-1],Q(1,10**40))
        # On a finite tree merging any m old blocks adds exactly m-1 edges.
        rng=random.Random(56111)
        n=211
        part=[[i] for i in range(n)]
        stages=[]
        ns=[n]
        while len(part)>1:
            nxt=[]
            edges=[]
            while part:
                group=[part.pop() for i in range(min(len(part),rng.randint(2,6)))]
                edges.extend((p[0],q[0]) for p,q in zip(group,group[1:]))
                nxt.append(sum(group,[]))
            stages.append(edges)
            ns.append(len(nxt))
            part=nxt
        self.assertEqual(cluster(n,sum(stages,[])),1)
        for l in range(len(stages)):
            self.assertEqual(sum(map(len,stages[l:])),ns[l]-1)


if __name__=='__main__':
    unittest.main()
