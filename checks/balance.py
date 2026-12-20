"""Component compensation and Maxwell excesses in the double-rail networks."""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import Counter
import unittest
try:
    from .ladder import composition,labels
except ImportError:
    from ladder import composition,labels


def cluster(n,edges):
    reps=list(range(n))
    for i,j in edges:
        a,b=reps[i],reps[j]
        if a!=b:
            reps=[a if r==b else r for r in reps]
    return len(set(reps))


def raw(n,edges,state,odd,extra):
    a=[]
    for j,((x,y),t) in enumerate(zip(edges,state)):
        u=n+4*j
        a.append((x,u))
        if t>=1:a.append((y,u+odd))
        if t==2:
            a.append((x,u+1))
            a.append((y,u+1-odd))
        # Independent auxiliary ball can only return to x.
        a.append((x,u+2))
        a.append((x,u+2+extra[j]))
    return cluster(n+4*len(edges),a)


class Balance(unittest.TestCase):
    def test_finite_components_exactly(self):
        n=4
        edges=list(combinations(range(n),2))
        m=len(edges)
        for st in product(range(3),repeat=m):
            low=cluster(n,[e for e,t in zip(edges,st) if t==2])
            hi=cluster(n,[e for e,t in zip(edges,st) if t>0])
            H=st.count(1)
            delta=H-low+hi
            self.assertTrue(0<=delta<=H)
            p=raw(n,edges,st,0,[1]*m)
            q=raw(n,edges,st,1,[1]*m)
            self.assertEqual(p-q,delta)
            self.assertEqual(raw(n,edges,st,1,[0]*delta+[1]*(m-delta)),p)

    def test_any_mixture_of_parities(self):
        for n in [3,5,7]:
            for p in [Q(0),Q(1),Q(2,11),Q(3,7)]:
                words=list(product([0,1],repeat=n))
                for k in range(n):
                    visible=Counter()
                    for w in words:
                        visible[w[:k]+w[k+1:]]+=(p if sum(w)%2==0 else 1-p)/2**(n-1)
                    self.assertEqual(len(visible),2**(n-1))
                    self.assertTrue(all(c==Q(1,2**(n-1)) for c in visible.values()))

    def test_uniform_maxwell_balance(self):
        for R,h,i0,i,q in product([10002,100002],[Q(1,100),Q(2)],
                                  [Q(0),Q(1)],[Q(0),Q(1,3),Q(1)],[Q(345,1000),Q(347,1000),Q(349,1000)]):
            p=labels(R,h,1,i0,Q(1,5),q)
            for j in range(18,23):
                x=Q(j,100)
                g,n,L=composition(R,h,1,i,x,p)
                self.assertTrue(3<L<7)
                f=x/g*(6*h+sum((l-5)*v for l,v in n.items() if l>5))
                a=f-max(0,1-5*x)
                self.assertTrue(0<=a<=Q(100,R))
                self.assertEqual(a,(f+5*x-1)-max(0,5*x-1))
                self.assertEqual(n[9],2*p)
                if j==20 and i0==i:
                    self.assertEqual(n[1]/(4*g),q)

if __name__=='__main__':
    unittest.main()
