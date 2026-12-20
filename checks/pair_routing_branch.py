"""Exact finite checks supporting the branching path construction in R8."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import pair_routing_onset as o


ZERO=(0,0,0)
def step(x,i):
    return tuple(v-int(j==i)for j,v in enumerate(x))


def pair_counts(H,m,branch):
    """Two causal candidates at one vertex. r=-1 done, r=0 waiting, r>0 split."""
    state=Counter({(ZERO,ZERO,0):F(1)})
    for _ in range(H):
        nxt=Counter()
        for (x,y,r),p in state.items():
            for i,j in product(range(3),repeat=2):
                a,b=step(x,i),step(y,j)
                if r==0:
                    assert x==y
                    w=(1-branch)/3 if i==j else branch/6
                    s=0 if i==j else m
                elif r==-1:
                    w=F(int(i==j),3)if x==y else F(1,9)
                    s=-1
                else:
                    assert x!=y
                    w=F(1,9)
                    s=0 if a==b else (-1 if r==1 else r-1)
                if w:nxt[a,b,s]+=p*w
        state=nxt
    return state


def transverse(x,y):
    return (x[0]-y[0])-(x[1]-y[1])


class Branch(unittest.TestCase):
    def test_ordered_fork(self):
        for t in (F(1,10),F(1,2),F(1)):
            p=Counter()
            for w,m in o.base(True).items():
                blocks=o.pr.directions(w)
                i,=(k for k,s in enumerate(blocks)if o.pr.cs.through(s))
                a,b=(j for j in range(3)if j!=i)
                pa,pb=(o.prob_mask(blocks[j],t) for j in (a,b))
                p[i,a]+=m*pa*(1-pb/2)
                p[i,b]+=m*pb*(1-pa/2)
            self.assertEqual(set(p.values()),{(1-o.closed_counts(True,t)[1])/6})
            self.assertEqual(len(p),6)

    def test_stopped_projection(self):
        z={(step(ZERO,0),step(ZERO,1)):F(1)}
        for _ in range(7):
            p=sum(v for (x,y),v in z.items() if x!=y)
            v0=sum(v*transverse(x,y)**2 for (x,y),v in z.items())
            nxt=Counter()
            for (x,y),v in z.items():
                if x==y:nxt[x,y]+=v
                else:
                    for i,j in product(range(3),repeat=2):
                        nxt[step(x,i),step(y,j)]+=v/9
            v1=sum(v*transverse(x,y)**2 for (x,y),v in nxt.items())
            self.assertEqual(v1-v0,4*p/3)  # direction (1,-1,0) has squared norm 2
            z=nxt

    def test_equal_marginals_after_restarts(self):
        branch=1-o.closed_counts(True,F(1,10))[1]
        H=6
        base=Counter()
        for path in product(range(3),repeat=H):
            x=ZERO
            for i in path:x=step(x,i)
            base[x]+=F(1,3**H)
        for m in (1,2,3):
            end=pair_counts(H,m,branch)
            p=Counter()
            q=Counter()
            for (x,y,r),v in end.items():
                p[x]+=v
                q[y]+=v
            self.assertEqual(p,base)
            self.assertEqual(q,base)
            split=pair_counts(1+m,m,F(1))
            good=sum(v for (x,y,r),v in split.items()if r==-1)
            gap=sum(v*abs(transverse(x,y))for (x,y,r),v in split.items()if r==-1)
            success=sum(v for (x,y,r),v in end.items()if r==-1)
            total=sum(v*abs(transverse(x,y))for (x,y,r),v in end.items())
            self.assertGreater(success,0)
            self.assertGreaterEqual(total,success*gap/good)


if __name__=='__main__':
    unittest.main()
