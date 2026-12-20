"""Independent integer checks for research/DIAMOND_DEFECTS.md.

Use forward generating functions rather than maximizing the reverse recurrence.
Build the diamond again in 3D and enumerate the omitted edges of each shape.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import diamond_defects as cert

F = ((0,0,0),(1,0,0),(0,1,0),(0,0,1))
X = range(4)


def linear(*terms):
    return tuple(sum(c*v[i] for c,v in terms) for i in range(3))


def minus(a,b):
    return linear((1,a),(-1,b))


def touched(points):
    adj=defaultdict(set)
    for typ,z in points:
        for i,f in enumerate(F):
            e=(z,i) if typ==0 else (linear((1,z),(1,f)),i)
            adj[e].add((typ,z))
    internal={e for e,ends in adj.items() if len(ends)==2}
    return set(adj),internal


def reflect(edges):
    return {(minus(F[i],z),i) for z,i in edges}


def labels(edges):
    return {((-a[1],-a[2],-a[3]),i) for a,i in edges}


def profile_polynomials(limit):
    # Index by exact budget already charged. Each monomial records the final
    # A count, volume, number of layers, vertical cut so far, end singletons.
    states=[Counter() for _ in range(limit+1)]
    states[0][(0,0,0,0,False,False)]=1
    finish=[Counter() for _ in range(limit+1)]
    # No square roots. These are all costs satisfying the coarse version
    # of the planar bound (D3) and the parity constraints.
    options=[]
    for b,a in product(range(1+limit//2),repeat=2):
        if a+b==0:
            continue
        for s in range(3*abs(a-b),limit+1,2):
            if s*s >= 6*(a+b)+3*(a-b)**2:
                options.append((b,a,s))
                break
    for cost,p in enumerate(states):
        for (x,v,r,up,lo_leaf,hi_leaf),mult in p.items():
            finish[cost+x][v,r,up+x,lo_leaf or hi_leaf]+=mult
            for b,a,s in options:
                q=cost+s+abs(x-b)
                if q+a>limit:
                    continue
                first=lo_leaf if r else (a+b==1)
                dest=(a,v+a+b,r+1,up+abs(x-b),first,a+b==1)
                states[q][dest]+=mult
    return finish


def direct_overlap(es,et,same):
    # Exhaust all possible translations that match the first endpoint of
    # at least one edge. A translation is counted once even if many align.
    shifts={minus(x,y) for x,i in es for y,j in et if i==j}
    if same:
        shifts.remove((0,0,0))
    return max(len(es & {(linear((1,y),(1,t)),i) for y,i in et})
               for t in shifts)


def negative():
    return ({(1,f) for f in F} |
            {(0,linear((1,u),(1,v))) for u,v in combinations(F,2)})


def positive():
    out=set()
    for values in product(range(3),repeat=3):
        for kind in (0,1):
            if 0<=3+kind-sum(values)<=2:
                out.add((kind,tuple(-j for j in values)))
    return out


def feasible_deleted_sets(points,inside,maximum):
    """Group all ways to delete 1 or 2 vertices and preserve d=2v-m."""
    found={}
    for size in range(1,maximum+1):
        for dead in combinations(points,size):
            _,remaining=touched(points-set(dead))
            missing=inside-remaining
            if len(missing)==2*size:
                found[frozenset(missing)]=len(points)-size
    return found


class Diamond(unittest.TestCase):
    def test_paths(self):
        finish=profile_polynomials(36)
        V,paths=cert.relaxation()
        expected=[0,0,1,2,3,4,6,8,10,12,14,16,18,20,22,26,28,31,35]
        for cost in range(37):
            actual=max(v for f in finish[:cost+1] for v,*_ in f)
            self.assertEqual(actual,expected[cost//2])
            self.assertEqual(V(cost),actual)
        for cost,need,counts in [
            (14,8,{(8,2,2,False):1}),
            (16,9,{(9,2,3,False):2,(9,2,5,False):2,
                   (9,3,1,True):2,(10,2,4,False):2}),
            (34,31,{(31,3,7,False):2}),
            (36,33,{(33,3,7,False):2,(33,3,9,False):10,
                    (33,3,11,False):2,(34,3,8,False):2,
                    (34,3,10,False):2,(35,3,9,False):2})]:
            actual=Counter({k:n for k,n in finish[cost].items() if k[0]>=need})
            self.assertEqual(actual,counts)
            self.assertEqual(actual,cert.profile_summary(paths,cost,need))

    def test_small_planar_subsets(self):
        # In one honeycomb plane label points by (x,y) as in D3.
        cells=list(product(range(3),range(2)))
        allsets=[{v for j,v in enumerate(cells) if 1<<j & mask}
                 for mask in range(1<<len(cells))]
        for A,B in product(allsets,repeat=2):
            if not A and not B:
                continue
            a,b=len(A),len(B)
            cuts=[]
            for u,v in [(0,-1),(1,0),(0,0)]:
                shifted={(x+u,y+v) for x,y in A}
                cuts.append(len(shifted ^ B))
            i,j,k=cuts
            self.assertGreaterEqual(i*j+j*k+k*i,2*(a+b)+(a-b)**2)
            self.assertGreaterEqual(sum(cuts),cert.layer(a,b))

    def test_negative_shapes(self):
        pts=negative()
        es,inside=touched(pts)
        self.assertEqual((len(pts),len(inside),len(es)),(10,12,28))
        self.assertEqual(Counter(i for _,i in es),Counter({i:7 for i in X}))
        self.assertEqual(Counter(i for _,i in inside),Counter({i:3 for i in X}))
        pos=labels(cert.negative_edges((2,0,0,0)))
        inv=labels(cert.negative_edges((2,0,0,0),True))
        self.assertEqual(pos,es)
        self.assertEqual(inv,reflect(es))
        self.assertEqual(direct_overlap(es,es,True),10)
        self.assertEqual(direct_overlap(es,inv,False),18)
        sub=[]
        for v in pts:
            touch,internal=touched(pts-{v})
            if len(internal)==10:
                self.assertEqual(len(touch),26)
                sub.append(touch)
        self.assertEqual(len(sub),6)
        hist=Counter()
        for omitted in combinations(es,3):
            flagged=es-set(omitted)
            self.assertEqual(6*10-(3*len(es)-len(flagged)),1)
            small=sum(flagged<=s for s in sub)
            self.assertLessEqual(small,1)
            hist[10-small]+=2
        self.assertEqual(hist,{9:312,10:6240})
        self.assertEqual(sum(hist.values()),6552)

    def test_positive_shapes(self):
        pts=positive()
        es,inside=touched(pts)
        self.assertEqual((len(pts),len(inside),len(es)),(35,52,88))
        self.assertEqual(labels(cert.positive_edges((-3,0,0,0))),inside)
        inv=labels(cert.positive_edges((-3,0,0,0),True))
        self.assertEqual(inv,reflect(inside))
        self.assertEqual(direct_overlap(inside,inside,True),24)
        self.assertEqual(direct_overlap(inside,inv,False),37)
        small=feasible_deleted_sets(pts,inside,2)
        self.assertEqual(Counter(small.values()),{34:6,33:27})
        single=[s for s,v in small.items() if v==34]
        for n,expected in [(4,{33:27,34:7308,35:263390}),
                           (3,{34:300,35:21800})]:
            hist=Counter()
            for omitted in combinations(inside,n):
                deleted=frozenset(omitted)
                if deleted in small:
                    hist[small[deleted]]+=1
                elif any(s<=deleted for s in single):
                    hist[34]+=1
                else:
                    hist[35]+=1
            self.assertEqual(hist,expected)
            self.assertEqual(2*sum(hist.values()),541450 if n==4 else 44200)
            self.assertEqual(4*52-n-6*34,4-n)



    def test_secondary_profiles(self):
        finish=profile_polynomials(38)
        for budget,need,expected in [
            (18,11,{(11,2,5,False):6,(12,2,6,False):1}),
            (38,36,{(36,3,8,False):2,(36,3,10,False):14,
                    (36,3,12,False):2,(36,4,6,False):1,
                    (37,3,9,False):2,(37,3,11,False):2})]:
            relevant=Counter()
            for cost in range(budget+1):
                for key,value in finish[cost].items():
                    if key[0]>=need and not key[-1]:
                        self.assertEqual(cost,budget)
                        relevant[key]+=value
            self.assertEqual(relevant,expected)

        # The sole four-height profile forces five selected points in
        # levels 4,3,2 of the three-dimensional section. Test all 756.
        layers={h:[x for x in product(range(3),repeat=3) if sum(x)==h]
                for h in range(1,6)}
        def count_edges(X,Y):
            return sum(linear((1,x),(1,f)) in Y for x in X for f in F[1:])
        records=[]
        for u,v,w in product(*(combinations(layers[h],5) for h in (4,3,2))):
            records.append((count_edges(u,layers[5]),count_edges(v,u),
                            count_edges(w,v),count_edges(layers[1],w)))
        self.assertEqual(len(records),756)
        self.assertNotIn((8,11,11,8),records)
        self.assertLess(max(map(sum,records)),38)

    def test_theta(self):
        def walk(path,remaining):
            if not remaining:
                yield tuple(path)
                return
            k,z=path[-1]
            for f in F:
                v=(1-k,linear((1,z),(2*k-1,f)))
                if v not in path:
                    yield from walk(path+[v],remaining-1)

        start=(0,(0,0,0))
        # Enumerate the 5-step detours in the 3D graph directly.
        rings=set()
        for f in F:
            end=(1,minus((0,0,0),f))
            detours=[frozenset(p) for p in walk([start],5) if p[-1]==end]
            self.assertEqual(len(detours),6)
            for p,q in combinations(detours,2):
                if len(p | q)==10:
                    rings.add(frozenset(touched(p | q)[0]))
        self.assertEqual(len(rings),36)
        reference={frozenset(labels(set.union(*map(set,cert.edges(v)))))
                   for v in cert.fused_shapes()}
        self.assertEqual(rings,reference)
        old,_=touched(negative())
        # An intersection greater than zero is detected by aligning
        # some edge. Count translations in 3D to check the maxima.
        def overlap(a,b):
            counts=Counter(minus(x,y) for x,f in a for y,g in b if f==g)
            if a==b:
                del counts[(0,0,0)]
            return max(counts.values(),default=0)
        self.assertEqual(max(overlap(a,b) for a in rings for b in rings),24)
        self.assertEqual(max(overlap(a,b) for a in rings
                             for b in (old,reflect(old))),21)

    def test_bivariate_response(self):
        # For every placement of <=3 non-favorable sites and every
        # assignment there to zero or opposite, score all six deletions.
        from math import comb
        for n,balanced in ((28,[6552,-37176,72096,-46716,-2016,0]),
                           (52,[44200,-258696,510624,-339824,0,0])):
            weights=Counter()
            for count in range(4):
                for sites in combinations(range(n),count):
                    for bad in product((0,1),repeat=count):
                        s=4-count-sum(bad)
                        gains=Counter()
                        for i,h in zip(sites,bad):
                            if i<12:
                                gains[i//2]+=1+h
                        score=max(0,s,s+max(gains.values(),default=0)-2)
                        weights[n-count,sum(bad),n]+=2*score
            if n==28:
                for count in (0,1):
                    for sites in combinations(range(29),count):
                        for bad in product((0,1),repeat=count):
                            weights[29-count,sum(bad),29]+=36*max(0,2-count-sum(bad))
            expanded=Counter()
            for (a,b,size),m in weights.items():
                k=size-a-b
                for i in range(k+1):
                    for j in range(k+1-i):
                        expanded[a+i,b+j]+=m*comb(k,i)*comb(k-i,j)*(-1)**(i+j)
            self.assertEqual({e:k for e,k in expanded.items() if k},
                             cert.motif_coefficients(n))
            self.assertEqual([sum(m for (a,b),m in expanded.items() if a+b==i)
                              for i in range(n-3,n+3)],balanced)



    def test_two_chain_switch(self):
        # Rebuild everything in the original (z,i) coordinates.
        K=negative()
        P={(1-s,linear((1,(1,-2,-2)),(-1,z))) for s,z in positive()}
        a=(0,F[1])
        b=(1,minus(F[1],F[2]))
        self.assertEqual(K & P,{a})
        IK=touched(K)[0]
        EP=touched(P)[1]
        incident=touched({a,b})[0]
        self.assertEqual(IK & EP,{(a[1],2),(a[1],3)})
        negative_edges=IK-incident
        positive_edges=EP-incident
        self.assertEqual(Counter(i for z,i in negative_edges),{i:6 for i in X})
        self.assertEqual(Counter(i for z,i in positive_edges),{i:12 for i in X})
        self.assertEqual(positive_edges,touched(P-{a,b})[1])
        self.assertEqual(negative_edges | {(a[1],0),(a[1],1)},touched(K-{a})[0])

        def vertices(e):
            z,i=e
            return (0,z),(1,minus(z,F[i]))
        switches=[(a[1],2),((64,0,0),2)]
        expected={e:-1 for e in negative_edges}
        expected.update({e:1 for e in positive_edges})
        expected.update({((64*j,0,0),j%4):-1 for j in range(2,26)})
        drawings=[]
        for hard in (True,False):
            expected[switches[0]]=-1 if hard else 1
            expected[switches[1]]=1 if hard else -1
            graph={((-x[1],-x[2],-x[3]),i):s
                   for (x,i),s in cert.switch_labels(hard).items()}
            self.assertEqual(graph,expected)
            self.assertEqual(Counter(graph.values()),{-1:49,1:49})
            self.assertEqual({e for e in graph if graph[e]>0} & IK,
                             set() if hard else {switches[0]})
            self.assertEqual({e for e in graph if graph[e]<0} & EP,
                             {switches[0]} if hard else set())
            def cap(edges):
                return sum(3+graph.get(e,0) for e in edges)
            def R(points):
                return cap(touched(points)[1])-6*(len(points)-1)
            self.assertEqual(60-cap(IK),1 if hard else -1)
            self.assertEqual([R(S) for S in (P-{a,b},P-{a},P-{b},P)],
                             [0,0,-3,-1 if hard else 1])
            # In K, the only rooted strict deficit in either sample is
            # H on the whole set. Check every proper subset explicitly.
            for n in range(1,len(K)):
                for chunk in combinations(K,n):
                    self.assertGreaterEqual(cap(touched(chunk)[0]),6*n)
            # U is a square pinned system. Test the two independent
            # inequalities on every possible nonempty vertex subset.
            U=K-{a}
            for n in range(1,len(U)+1):
                for chunk in combinations(U,n):
                    pts=set(chunk)
                    self.assertGreaterEqual(cap(touched(pts)[0]),6*n)
                    self.assertLessEqual(R(pts),0)
            chosen=set()
            for e in switches:
                chosen.update(vertices(e))
            self.assertEqual(graph.keys() & touched(chosen)[0],set(switches))
            # With the zero background outside the packet, the only
            # changes in the Ge star histogram occur at chosen centers.
            def star(v):
                z=v[1]
                return tuple(2-graph.get((z if v[0]==0 else
                             linear((1,z),(1,F[i])),i),0) for i in X)

            def atoms(e):
                left,right=vertices(e)
                return [left]+[('Se',e,k) for k in range(2-graph.get(e,0))]+[right]
            def neighbors(v):
                if v[0]=='Se':
                    chain=atoms(v[1])
                    return chain[v[2]],chain[v[2]+2]
                out=[]
                for e in touched({v})[0]:
                    chain=atoms(e)
                    out.append(chain[1] if v==chain[0] else chain[-2])
                return out
            def signature(v,prev,r):
                color='Se' if v[0]=='Se' else 'Ge'
                sons=(signature(w,v,r-1) for w in neighbors(v) if w!=prev)
                return color,tuple(sorted(sons)) if r else ()
            near=chosen | {w for v in chosen for w in neighbors(v)}
            near.update(w for e in switches for w in atoms(e))
            self.assertEqual(len(near),20)
            drawings.append((Counter((v[0],star(v)) for v in chosen),
                             Counter(signature(v,None,3) for v in near)))
        self.assertEqual(drawings[0],drawings[1])
        # The explicit tree validator is deterministic and covers every
        # copy of all 54 pinned capacities and all 192 inner capacities.
        cert.check_switch()



    def test_guarded_thresholds(self):
        layers=[]
        for a,b in product(range(34),repeat=2):
            if a+b:
                for j in range(3*abs(a-b),67,2):
                    if j*j>=3*(2*(a+b)+(a-b)**2):
                        layers.append((a,b,j))
                        break
        val={(0,0):0}
        for p in range(67):
            for x in range(34):
                if (p,x) not in val:
                    continue
                for a,b,j in layers:
                    q=p+j+abs(x-b)
                    if q+a<=66:
                        val[q,a]=max(val.get((q,a),0),val[p,x]+a+b)
        self.assertEqual([max(v for (q,x),v in val.items() if q+x<=cost)
                          for cost in (62,66)],[79,87])

    def test_guarded_graph_balls(self):
        # Explicit isomorphisms. Fix all visible Ge labels. Only terminal
        # Se adjacent to a Ge may change index within the same bridge.
        from functools import lru_cache
        def packet(hard):
            return {((-a[1],-a[2],-a[3]),i):s for (a,i),s
                    in cert.guarded_labels(hard).items()}
        def endpoints(edge):
            z,i=edge
            return (0,z),(1,minus(z,F[i]))
        e=(F[1],2)
        changed={((0,1,1),i) for i in (0,1)} | {((3,-2,-2),i) for i in (0,1)}
        left,right=endpoints(e)
        H,S=packet(True),packet(False)
        self.assertEqual({k for k in H if H[k]!=S[k]},
                         {e,((129,0,0),2)})
        def local(D,dx):
            return {(minus(z,(dx,0,0)),i):s for (z,i),s in D.items()
                    if max(abs(q) for q in minus(z,(dx,0,0)))<=6}
        loc=[local(d,x) for d in (H,S) for x in (0,128)]
        self.assertEqual([Counter(g.values()) for g in loc],
                         [{-1:25,1:48},{-1:22,1:47},
                          {-1:24,1:49},{-1:23,1:46}])
        self.assertEqual(loc[0].keys()-loc[1].keys(),changed)
        for D in (H,S):
            self.assertEqual(len(D),190)
            self.assertEqual(sum(D.values()),0)
            self.assertEqual(Counter(i for (z,i),s in D.items() if s>0),
                             {0:23,1:23,2:25,3:24})
        @lru_cache(None)
        def vertices(k,edge):
            l,r=endpoints(edge)
            return (l,)+tuple((2,edge,j) for j in range(2-loc[k].get(edge,0)))+(r,)
        @lru_cache(None)
        def linked(k,v):
            if v[0]==2:
                line=vertices(k,v[1])
                return line[v[2]],line[v[2]+2]
            out=[]
            for edge in touched({v})[0]:
                path=vertices(k,edge)
                out.append(path[1] if v==path[0] else path[-2])
            return tuple(out)
        def reached(k,seed,r):
            seen=set(seed)
            fringe=set(seed)
            for _ in range(r):
                fringe={w for v in fringe for w in linked(k,v)}-seen
                seen.update(fringe)
            return seen
        def signature(k,root):
            if root[0]==2 and root[2]>=2-loc[k].get(root[1],0):
                return None
            seen=reached(k,[root],8)
            neigh={v:tuple(w for w in linked(k,v) if w in seen) for v in seen}
            def name(v):
                adj=neigh[v]
                if v[0]==2 and len(adj)==1 and adj[0][0]!=2:
                    return 3,v[1],adj[0]
                return v
            rep={v:name(v) for v in seen}
            self.assertEqual(len(set(rep.values())),len(seen))
            return rep[root],frozenset((rep[v],rep[w]) for v in seen for w in neigh[v])
        roots=set.union(*(reached(k,[left,right],7) for k in range(4)))
        for root in roots:
            comparisons=[signature(k,root) for k in range(4)]
            self.assertCountEqual(comparisons[:2],comparisons[2:],str(root))

        # Recount directed paths through the changed bridge with the
        # specified word directly, without any shortest-path formulas.
        word=(1,2,1,1,1,1,1,1)
        def paths(k,path,remaining):
            if not remaining:
                yield path
                return
            v=path[-1]
            for edge in touched({v})[0]:
                if 2-loc[k].get(edge,0)!=remaining[0]:
                    continue
                u,w=endpoints(edge)
                if u==v:
                    u=w
                if u not in path:
                    yield from paths(k,path+(u,),remaining[1:])
        def count(k):
            ans=0
            for j,l in enumerate(word):
                if l!=2-loc[k][e]:
                    continue
                for x,y in [(left,right),(right,left)]:
                    for prefix in paths(k,(y,x),word[:j][::-1]):
                        for trail in paths(k,prefix[::-1],word[j+1:]):
                            ans+=1
            return ans
        counts=list(map(count,range(4)))
        self.assertEqual(sum(counts[2:])-sum(counts[:2]),18)


if __name__=='__main__':
    unittest.main()
