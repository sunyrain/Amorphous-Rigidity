"""Comparisons of pinned molecular partitions and actual distance matrices."""
import itertools as it
from fractions import Fraction as Q
from pathlib import Path
import random
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese9
try:
    from .selenium import rank,diff
except ImportError:
    from selenium import rank,diff


def graph(n,edges):
    rows=[set() for _ in range(n)]
    for u,v in edges:
        rows[u].add(v)
        rows[v].add(u)
    return rows


def partitions(q):
    if q==1:
        yield (0,)
        return
    for prev in partitions(q-1):
        for a in range(max(prev)+2):
            yield prev+(a,)


def rooted(adj,anchors):
    free=[i for i in range(len(adj)) if i not in anchors]
    ed=[(i,j) for i,s in enumerate(adj) for j in s if j>i]
    piv={v:j+1 for j,v in enumerate(free)}
    comp=[(piv.get(i,0),piv.get(j,0)) for i,j in ed]
    val=max(6*max(part)-5*sum(part[i]!=part[j] for i,j in comp) for part in partitions(1+len(free)))
    return val-sum((3,1,0)[min(2,len(adj[i]))] for i in free)


def allowed(adj,p):
    return set(range(len(adj)))-set(p).union(*(adj[v] for v in p))


def actual(adj,Y,ps):
    ed={tuple(sorted((i,j))) for i,s in enumerate(adj) for j in s}
    for s in adj:
        ed.update(it.combinations(sorted(s),2))
    rows=[]
    for a,b in ed:
        v=diff(ps[a],ps[b])
        rows.append({3*i+j:s*x for i,s in [(a,1),(b,-1)] if i in Y for j,x in enumerate(v)})
    return 3*len(Y)-rank(rows)


def partial(adj,Y):
    k=[len(v&Y) for v in adj]
    d=list(map(len,adj))
    return sum(3-Q(x,2)-max(0,2*x-3) if i in Y else
                 -Q(k[i],2)-min(2*k[i],max(0,2*x-3)) for i,x in enumerate(d))


class PinnedDefects(unittest.TestCase):
    def test_all_five_vertex_graphs(self):
        n=5
        ed=list(it.combinations(range(n),2))
        rng=random.Random(894)
        ps=[tuple(rng.randint(-1000,1000) for _ in range(3)) for i in range(n)]
        for b in range(1<<len(ed)):
            adj=graph(n,[edge for j,edge in enumerate(ed) if (b>>j)&1])
            for p in [{0},{0,4}]:
                Y=allowed(adj,p)
                nfree=actual(adj,Y,ps)
                self.assertEqual(rooted(adj,p),nfree)
                self.assertLessEqual(partial(adj,Y),nfree)

    def test_random_eight_vertex_graphs(self):
        n=8
        rng=random.Random(8951)
        for t in range(52):
            ps=[tuple(rng.randint(-10000,10000) for _ in range(3)) for i in range(n)]
            adj=graph(n,[(v,w) for v,w in it.combinations(range(n),2) if rng.random()<.18+t/400])
            p={0,1}
            Y=allowed(adj,p)
            self.assertEqual(rooted(adj,p),actual(adj,Y,ps))
            for i in range(12):
                Y=set(t for t in range(n) if rng.random()<.7)
                self.assertLessEqual(partial(adj,Y),actual(adj,Y,ps))

    def test_paths_local_independence(self):
        rng=random.Random(47)
        for b in [0,1]:
            for length in range(1,13):
                # Ge-Se-(length movable Se)-Se-Ge, or free leaf
                n=length+4-2*b
                adj=graph(n,[(j,j+1) for j in range(n-1)])
                p={0} if b else {0,n-1}
                ps=[tuple(rng.randint(-300,300) for _ in range(3)) for i in range(n)]
                Y=allowed(adj,p)
                self.assertEqual(len(Y),length)
                num=0
                for end in sorted(Y,reverse=True):
                    W=Y & set(range(end,end+4))
                    if (b or len(W)==4):
                        self.assertGreater(actual(adj,W,ps),actual(adj,W-{end},ps))
                        num+=1
                self.assertEqual(num,actual(adj,Y,ps))
                self.assertEqual(num,length if b else max(0,length-3))

    def test_nmr_thresholds_direct_ge(self):
        for m in range(1,4):
            for ls in it.combinations_with_replacement(range(11),2*m):
                gx=m
                n=gx+sum(ls)
                if n<=gx:
                    continue
                x=Q(gx,n)
                b=Q(sum(max(0,t-2) for t in ls),n-gx)
                j=Q(ls.count(0),n)
                u=Q(sum(max(0,t-5) for t in ls),n)
                self.assertLessEqual(gese9.bound(x,b,j),u)
                self.assertLessEqual(gese9.bound(x,b,None),gese9.bound(x,b,j))
                self.assertEqual((1-x)*b-1+5*x-2*j,Q(ls.count(1),n))

    def test_budgets_and_data(self):
        res=[gese9.nmr_row(item) for item in gese9.NMR]
        self.assertFalse(res[0]['center_feasible_no_direct'])
        self.assertEqual(res[0]['unknown_j'],Q(45,100))
        self.assertEqual(res[1]['no_direct'],Q(78,1000))
        self.assertEqual(res[1]['unknown_j'],Q(1125,100000))
        self.assertEqual(res[2]['no_direct'],Q(318,10000))
        self.assertEqual(res[2]['j_margin'],Q(106,10000))
        self.assertFalse(any(v['no_direct'] for v in res[3:]))
        self.assertEqual([gese9.fpmd_row(m)[0] for m in gese9.FPMD],
                         [Q(v,10**6) for v in [228375,51975,70425,62325]])
        for m in gese9.FPMD:
            f,k,g=gese9.fpmd_row(m)
            self.assertTrue(f>=k>0 and k==4*g)


if __name__=='__main__':
    unittest.main()
