"""Independent integer checks for CHEMICAL_GAUSSIAN.md.

Graph minimization is checked against explicit subsets, and all marker
configurations of a 2 x 1 x 1 piece are summed without sampling.
"""
from collections import deque
from fractions import Fraction as F
from itertools import product
from math import sqrt
from pathlib import Path
from random import Random
import runpy
import unittest

Cut = runpy.run_path(str(Path(__file__).with_name("chemical_window.py")))["Cut"]


def pop(x):
    return bin(x).count("1")


class Piece:
    def __init__(self,dims,plus,anchor=None):
        self.plus=plus
        cell=list(product(*(range(d) for d in dims)))
        sites={z:2*i for i,z in enumerate(cell)}
        self.n=2*len(cell)
        self.root=self.n
        self.anchor=anchor if anchor is not None else sum(
            3<<sites[z] for z in cell if all(d<=3*x<=2*d for x,d in zip(z,dims)))
        assert 0<self.anchor<1<<self.n
        self.E=[]
        for z,k in sites.items():
            self.E.append((k,k+1))
            for i in range(3):
                y=tuple(x-(i==j) for j,x in enumerate(z))
                v=sites[y]+1 if y in sites else self.root
                self.E.append((k,v))
                if z[i]==dims[i]-1:
                    self.E.append((k+1,self.root))
        self.E.sort(key=lambda e:e[1]==self.root)
        self.b=sum(v!=self.root or not plus for _,v in self.E)
        self.c=6 if plus else -1

    def support(self,S):
        mask=delta=0
        for i,(u,v) in enumerate(self.E):
            a,b=(S>>u)&1,(S>>v)&1
            if (a & b if self.plus else a | b):
                mask|=1<<i
            delta+=a^b
        assert delta%2==0 and mask<1<<self.b
        return mask,self.c-3*(delta//2)

    def brute_table(self):
        return [(s,*self.support(s)) for s in range(1<<self.n)
                if s&self.anchor==self.anchor]

    @staticmethod
    def direct(table,X):
        top,best=-10**20,0
        for s,mask,c in table:
            value=c+pop(mask&X)
            if value>top:
                top,best=value,s
            elif value==top:
                best|=s
        return top,best

    def evaluate(self,X):
        assert 0<=X<1<<self.b
        n=self.n
        network=Cut(n+2)
        source,sink=n+1,n
        constant=0
        for i,(u,v) in enumerate(self.E):
            active=(X>>i)&1
            cost=3+active if self.plus else 3-active
            network.put(u,v,cost,0 if v==sink else cost)
            if active:
                for w in (u,v):
                    if w!=sink:
                        network.put(source,w,1)
                        constant+=1
        for u in range(n):
            if self.anchor>>u&1:
                network.put(source,u,20*n+1)
        network.side(source,sink)
        # Take the complement of reverse reachability, not the minimal side.
        reached={sink}
        todo=deque([sink])
        while todo:
            v=todo.popleft()
            for u,_,k in network.g[v]:
                if network.g[u][k][1] and u not in reached:
                    reached.add(u)
                    todo.append(u)
        assert source not in reached
        S=sum(1<<u for u in range(n) if u not in reached)
        assert S&self.anchor==self.anchor
        flow=sum(network.g[v][k][1] for v,_,k in network.g[source])
        assert (constant-flow)%2==0
        value=(constant-flow)//2+self.c
        mask,c=self.support(S)
        assert value==c+pop(mask&X)
        return value,S


class Gaussian(unittest.TestCase):
    def test_all_marker_states(self):
        # p=1/5. Code works with integer weights p^k(1-p)^(m-k)*5^m.
        for plus in (False,True):
            G=Piece((2,1,1),plus,anchor=1<<1)
            table=G.brute_table()
            b=G.b
            row=[G.direct(table,X) for X in range(1<<b)]
            mass=d1=d2=first=second=rhs=0
            I0=G.support(7)[0]
            for X,(value,S) in enumerate(row):
                self.assertEqual(G.evaluate(X),(value,S))
                I=G.support(S)[0]
                k=pop(X)
                weight=4**(b-k)
                H=value-pop(X&I0)
                mass+=weight
                first+=weight*H
                second+=weight*H*H
                # Compare two derivatives multiplied by 4 * 5^m / 5.
                d1+=weight*value*(5*k-b)
                d2+=weight*pop(I&~X)
                rhs+=weight*pop((I^I0)&~X)
                for i in range(b):
                    if not X>>i&1:
                        self.assertEqual(row[X|(1<<i)][0]-value,(I>>i)&1)
            self.assertEqual(mass,5**b)
            self.assertEqual(d1,d2)
            self.assertLessEqual(5*(mass*second-first*first),rhs*mass)

    def test_all_sets(self):
        rng=Random(920512)
        for plus in (False,True):
            G=Piece((2,2,2),plus)
            table=G.brute_table()
            for j in range(24):
                X=rng.randrange(1<<G.b)
                self.assertEqual(G.evaluate(X),G.direct(table,X))

    def test_common_maximizer(self):
        rng=Random(254)
        for n in (3,5):
            for plus in (False,True):
                G=Piece((n,n,n),plus)
                self.assertEqual(G.b,4*n**3+(-3 if plus else 3)*n**2)
                self.assertLess(G.evaluate(0)[0],0)
                self.assertGreater(G.evaluate((1<<G.b)-1)[0],0)
                X=0
                order=rng.sample(range(G.b),G.b)
                for j in order[:int(.50*G.b)]:
                    X|=1<<j
                value,S=G.evaluate(X)
                I=G.support(S)[0]
                for j in order[int(.50*G.b):][:12]:
                    new,_=G.evaluate(X|(1<<j))
                    self.assertEqual(new-value,(I>>j)&1)

    def test_covariance(self):
        gamma=F(70571963972095828,10**17)
        a=1-gamma**3/3
        lam=3/(2*gamma)
        vp=4*a*lam/(4*a)**2
        vm=4*lam-8*a*lam/a+4*a*lam/a**2
        self.assertEqual(vm,4*lam*(1-a)/a)
        self.assertEqual((vm/2500)/(4*vp/625),1-a)
        for x,y in zip([vp,vm,4*vp/625,vm/2500],
                       [.775815,1.062199,.062065,.021244]):
            self.assertAlmostEqual(sqrt(x),y,places=6)


if __name__=="__main__":
    unittest.main()
