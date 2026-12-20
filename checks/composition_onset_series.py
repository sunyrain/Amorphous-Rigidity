"""Independent finite tests for the series/parallel construction."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import composition_onset_series as s
from research import composition_onset as co


def word(f,mask,N):
    """Actual infinite lifted adjacency with a finite-period chemical mask."""
    period=2
    shifts=list(product(range(period),repeat=3))
    live={}
    ge={}
    choices=f.composition(N)
    k=[]
    for n in shifts:
        live[n]=set(range(250))|{u for r in choices for u in r}
        ge[n]=set(range(76))
        m=mask(n)
        k.append(sum(m))
        for j,b in enumerate(m):
            if b:
                w,l,r,u,v,a,c=co.gateslots(j)
                live[n].difference_update((u,v))
                live[n].update((a,c))
                ge[n].add(w)
    def norm(n):
        return tuple(i%period for i in n)
    def neighbors(t):
        n,i=t
        for j,g in f.adj[i]:
            z=tuple(x+y for x,y in zip(n,g))
            if j in live[norm(z)]:
                yield z,j
    def germanium(t):
        return t[1] in ge[norm(t[0])]
    roots=Counter()
    cycles=Counter()
    # Count cycles in the original atomic graph. Each cycle is recorded
    # twice at every Ge root, then normalized by its number of Ge vertices.
    def visit(anchor,path):
        for v in neighbors(path[-1]):
            if v==anchor and len(path)>=3:
                cycles[len(path),sum(map(germanium,path))]+=1
            elif len(path)<7 and v not in path:
                visit(anchor,path+[v])
    for n in shifts:
        for i in live[n]:
            t=(n,i)
            first=set(neighbors(t))
            assert len(first)==(4 if germanium(t) else 2)
            if germanium(t):
                assert not any(map(germanium,first))
                visit(t,[t])
            second={u for v in first for u in neighbors(v)}-{t}-first
            assert len(second)==sum(len(list(neighbors(v)))-1 for v in first)
            c=sum(y in second for v in second for y in neighbors(v))
            assert c in (0,2)
            a,b=sum(map(germanium,first)),sum(map(germanium,second))
            if germanium(t):
                label={(3,2):'Ge3_ring5',(3,0):'Ge3_plain',(4,0):'Ge4'}[b,c]
            else:
                label={(2,0,2):'Se1_ring5',(2,0,0):'Se1_plain',(1,1,2):'Se2_ring5',
                       (1,0,0):'Se_end_longer',(0,2,0):'Se_middle3',
                       (0,1,0):'Se_near',(0,0,0):'Se_deep'}[a,b,c]
            roots[label]+=1
    ns=Counter()
    for (length,count),v in cycles.items():
        ns[length]+=F(v,2*count)
    return roots,ns,k


class Series(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f=s.geometry()

    def test_geometry(self):
        f=self.f
        self.assertEqual((len(f.pos),len(f.bonds),len(f.incompatible)),(852,1008,8638))
        self.assertEqual(f.distances(),(5538911071000,5563054530949,8824197493050))
        self.assertEqual(f.angles(),(1476,445805123098584403819985))
        self.assertEqual(f.star_check(),(619368765152518902,
                         (1977001219375765530,865805713734130088,653520695578406076)))
        for p in (1000003,1000033):
            self.assertEqual(f.ranks(p),{('body',429):1,('body',39):3,('chain',13):2,
                ('chain',15):14,('chain',17):14,('chain',19):14,('chain',21):14,('chain',23):12})

    def test_long_chains(self):
        for N in range(360,417):
            paths=self.f.composition(N)
            self.assertEqual(sum(map(len,paths)),N-250)
            self.assertEqual(sum(len(r)-5 for r in paths),N-320)
            for k in range(13):
                self.assertEqual(sum(s.root_counts(N,k).values()),N)
                self.assertEqual(sum(max(0,n-2)*v for n,v in self.f.histogram(N,k).items()),
                                 N-266-k)

    def test_actual_colored_balls_and_cycles(self):
        for N,mask in [(360,lambda n:[0]*12),(416,lambda n:[1]*12),
                       (388,lambda n:[int((i*3+sum(x*(j+1)for j,x in enumerate(n)))%7<3)
                                       for i in range(12)])]:
            roots,cycles,k=word(self.f,mask,N)
            self.assertEqual(roots,sum((Counter(s.root_counts(N,a)) for a in k),Counter()))
            self.assertEqual(cycles,+Counter(dict(zip((5,6,7),map(sum,zip(*(s.short_cycles(a)for a in k)))))))

    def test_probabilities(self):
        a,b=s.A,s.B
        self.assertEqual((76+6*(a+b))/388,F(1,5))
        self.assertEqual(s.h(a,b),F(1486444,3515625))
        self.assertEqual(s.h(b,a),F(376844,3515625))
        self.assertGreater(s.h(a,b),F(348,1000))
        self.assertLess(s.h(b,a),F(216,1000))
        self.assertEqual(len(s.coupling()),27)
        self.assertGreater(max(s.excess()),F(152,100))
        for i in range(8):
            for j in range(i+1):
                s.coupling(F(i,7),F(j,7))
        a,b=F(23,120),F(3,40)
        self.assertLess(a*(1-b)/(b*(1-a)),3)
        self.assertGreater(s.h(a,b),F(348,1000))
        self.assertLess(s.h(b,a),F(216,1000))

    def test_threshold_brackets(self):
        lo,hi=F(216,1000),F(348,1000)
        self.assertLess(s.onset(388,'direct',hi)[1],20)
        self.assertGreater(s.onset(388,'series',lo)[0],20)
        for ratio in (3,9,F(219,19)):
            self.assertLess(s.activity_onset(388,ratio,hi)[1],20)
            self.assertGreater(s.activity_onset(388,ratio,lo,False)[0],20)


if __name__=='__main__':
    unittest.main()
