"""Independent exact tests of capacity, paths and radius-two chemistry."""
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import chemical_compensation as m


def partitions(xs):
    if not xs:
        yield ()
        return
    a=xs[-1]
    for p in partitions(xs[:-1]):
        yield p+((a,),)
        for i,g in enumerate(p):
            yield p[:i]+(g+(a,),)+p[i+1:]


def rank(n,es):
    best=6*(n-1)
    for p in partitions(tuple(range(n))):
        idx={v:i for i,g in enumerate(p) for v in g}
        best=min(best,6*(n-len(p))+sum(w for u,v,w in es if idx[u]!=idx[v]))
    return best


def mid_shell_key(adj,kinds,i):
    """Root, first sphere with edges into second sphere, modulo permutations.

    We check the two spheres have no internal edges. The mask of a depth-2
    vertex lists *all* its neighbours in sphere one, so 4-cycles are counted.
    """
    shell=tuple(adj[i])
    follow={}
    for j in shell:
        assert j!=i
        for v in adj[j]:
            if v==i:
                continue
            assert v not in shell
            follow.setdefault(v,[]).append(j)
    assert all(u not in follow for v in follow for u in adj[v])
    if all(len(ns)==1 for ns in follow.values()):
        return (kinds[i],0,tuple(sorted((kinds[j],tuple(sorted(kinds[u] for u in adj[j] if u!=i))) for j in shell)))
    forms=[]
    for seq in permutations(shell):
        bit={v:1<<r for r,v in enumerate(seq)}
        forms.append((tuple(kinds[j] for j in seq),
                      tuple(sorted((kinds[v],sum(bit[u] for u in ns)) for v,ns in follow.items()))))
    return kinds[i],1,min(forms)


def torus(L,sd):
    """2 by 1000 by 2. All four lanes have the designated counts per 2000 units."""
    n=2000
    sig=Q(sd,2000)
    # Direct integer population at t=0, independent of the code's path function.
    i4=max(sd,0)
    iL=(500+sd)//(L-5)
    assert iL*(L-5)==500+sd
    r=[4]*i4+[L]*iL+[5]*(623-i4-iL)
    j5=max(0,-sd)
    ls=r+[5]*j5+[4]*(250-j5)+[3]*127
    assert len(ls)==1000
    adj=[]
    kinds=[]
    def new(k):
        u=len(adj)
        adj.append(set())
        kinds.append(k)
        return u
    def link(i,j):
        assert i!=j and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)
    def path(i,j,l):
        for _ in range(l):
            u=new("S")
            link(i,u)
            i=u
        link(i,j)
    starts={}
    ends={}
    dims=(2,1000,2)
    cells=list(product(*(range(a) for a in dims)))
    for h,k,l in cells:
        if k<250:
            u,v=new("D"),new("D")
            path(u,v,1)
            path(u,v,1)
        else:
            u=v=new("G")
        starts[h,k,l]=(u,v,v,u)
        ends[h,k,l]=new("G")
    offsets=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
    for g in cells:
        k=g[1]
        lens=(ls[k],1 if k<623 else (2 if k<873 else 3),1,1)
        for i,move in enumerate(offsets):
            target=tuple((h-j)%q for h,j,q in zip(g,move,dims))
            path(starts[g][i],ends[target],lens[i])
    assert Counter(kinds)==Counter(D=2000,G=7000,S=36000)
    assert all(len(a)==(2 if b=='S' else 4) for a,b in zip(adj,kinds))
    # Derive six-Se counts directly by walking the expanded graph.
    tr=Counter()
    for root,s in enumerate(kinds):
        if s=='S':
            continue
        for x in adj[root]:
            a,b=root,x
            steps=0
            while kinds[b]=="S":
                a,b=b,next(j for j in adj[b] if j!=a)
                steps+=1
                assert steps<=L
            tr[steps]+=1
    # 4 lanes, each counted from both ends.
    assert all(Q(tr[i],8*n)==expect for i,expect in m.path(L,sig,0)['hist'].items())
    six=sum((i-5)*count for i,count in tr.items() if i>5)
    assert six==8*(500+sd)
    return Counter(mid_shell_key(adj,kinds,i) for i in range(len(adj)))


class Compensation(unittest.TestCase):
    def test_rigid_pair_paths_and_redundancy(self):
        for size in range(1,6):
            es=[(i,i+1,4) for i in range(size-1) for _ in range(2)]
            self.assertEqual(rank(size,es),6*(size-1))
            self.assertEqual(sum(w for _,_,w in es)-rank(size,es),2*(size-1))
        for n,mult in [(4,1),(5,2),(6,3)]:
            internal=[(i,i+1,4) for i in range(mult) for _ in range(2)]
            block=lambda x:max(0,x-mult)
            edge=[(0,n-1),(mult,n-2),(n-2,n-1),(1,n-1)]
            for ws in product((0,2,4),repeat=4):
                ext=[(i,j,w) for (i,j),w in zip(edge,ws)]
                small=[(block(i),block(j),w) for i,j,w in ext]
                self.assertEqual(rank(n,internal+ext),6*mult+rank(n-mult,small))

    def test_single_chain(self):
        for l in range(1,8):
            n=l+2
            r=rank(n,[(i,i+1,5) for i in range(l+1)])
            self.assertEqual(r,5*(l+1))
            # Merge endpoints for fixed ends.
            pinned=rank(n-1,[(i,(i+1)%(n-1),5) for i in range(l+1)])
            self.assertEqual(6*l-pinned,max(0,l-5))
            self.assertEqual(r-pinned,max(0,5-l))

    def test_balanced(self):
        g,s,h,abc=m.balanced_653()
        self.assertEqual(Q(g,s+g),Q(1,5))
        self.assertEqual(abc,(776,776,530))
        self.assertEqual(h[6],388)
        self.assertEqual(Q(h[6],s),Q(97,1500))
        self.assertEqual(sum((l-2)*x for l,x in h.items() if l>=3),sum(abc))

    def test_whole_scan(self):
        for L in (6,7):
            lo,t0,sm,sp,t1,hi=m.endpoints(L)
            sv=(sm,-m.B,Q("-0.015"),Q(0),Q(".015"),sp/(L-4),sp)
            ts=sorted({lo,t0,t1,hi,*sv,*[lo+(hi-lo)*i/64 for i in range(65)]})
            last={}
            for t in ts:
                observed=set()
                for s in sv:
                    d=m.path(L,s,t)
                    observed.add(tuple(d[key] for key in ("x","phi","A","B","C","q")))
                    for j,dist in enumerate(d["site"]):
                        for l in range(1,L+1):
                            cdf=sum(p for i,p in dist.items() if i<=l)
                            self.assertLessEqual(cdf,last.get((s,j,l),1))
                            last[s,j,l]=cdf
                    self.assertEqual(d["s"]-d["f"],5*d["x"]-1)
                    self.assertEqual(d["Z"]/(m.SE+t),d["U"])
                self.assertEqual(len(observed),1)

    def test_tight_intervals(self):
        for L,pair in [(6,(Q(750,3791),Q(1123,18000))),(7,(Q(1125,5998),Q(1123,13500)))]:
            box=m.sharp(L)
            self.assertEqual(box['onset'],(pair[0],Q(9,43)))
            self.assertEqual(box["U"],(Q(1,36),pair[1]))
            _,_,sl,sh,_,_=m.endpoints(L)
            end=[m.path(L,h,0) for h in (sl,sh)]
            self.assertEqual((end[0]["U"],end[1]["U"]),box["U"])
            for d in end:
                self.assertEqual(d["phi"],Q(1,18))
                self.assertEqual(d["q"],Q(347,1000))
                self.assertEqual(d["B"],Q(194,1000))
            # Bounding inequalities coincide at the extreme thresholds.
            self.assertEqual(m.path(L,sl,sl)["U"],0)
            e=m.path(L,sh,sh)
            self.assertEqual(e["U"],e["A"]*(L-5)/(L-4))

    def test_actual_species_radius_two(self):
        hist=torus(6,-30)
        for L,sd in ((6,30),(7,30),(7,-30)):
            self.assertEqual(torus(L,sd),hist)
        self.assertEqual(sum(hist.values()),45000)

if __name__=='__main__':
    unittest.main()
