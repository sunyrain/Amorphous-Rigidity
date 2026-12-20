"""Exact finite ingredients for INDEPENDENT_RANK.md. Standard library.

The large-window and submodularity arguments are analytic. No periodic
coordinate rank is used for the six-forest contraction.
"""
from collections import Counter,deque
from itertools import combinations,product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import matched_patch as patch, hidden_channels as channels

c = patch.c
Q,P = patch.Q,patch.P
ZERO = c.ZERO


def capacities(code):
    """One undirected representative per lifted Ge chain, with multiplicities."""
    _,ge,_,seqs = patch.data(code)
    assert ge==set(range(76)) and len(seqs)==152
    bodies = {i:patch.m.body(i) for i in sorted(ge)}
    core = {i for i,(u,h) in bodies.items() if u==0}
    assert core==set(patch.m.CORE) and len(core)==39
    pairs = {i:tuple(j for j in ge if bodies[j][0]==i)
             for i in patch.m.BODIES if i}
    assert len(pairs)==34
    paired = {u:tuple(sorted(v)) for u,v in pairs.items() if len(v)==2}
    assert set(paired.values())=={(3,71),(13,69),(42,66)}
    assert all(a==ZERO for i,(j,a) in bodies.items() if j!=0)
    counts = Counter()
    internal = Counter()
    outside = Counter()
    lengths = Counter()
    moves = {}
    for seq in seqs:
        i,j = seq[0][0],seq[-1][0]
        u,v,g,a,b = patch.chain_ends(seq)
        assert i<j and bodies[i]==(u,a) and bodies[j]==(v,b)
        assert g==c.add(seq[-1][1],c.add(a,c.neg(b)))
        ell = len(seq)-2
        lengths[ell]+=1
        cap = max(0,5-ell)
        counts[i,j,seq[-1][1]]+=1
        if any(z in patch.MOVED for z,_ in seq):
            assert all(z in patch.MOVED and t==ZERO for z,t in seq[1:-1])
            moves[i,j]=(u,v,g,c.neg(a),cap)
        if u==v and g==ZERO:
            internal[u,i,j]+=cap
        else:
            outside[u,v,g,c.neg(a)]+=cap
    assert sum((max(0,l-5))*n for l,n in lengths.items())==27
    return counts,internal,outside,moves,lengths


def find_path(forest,edges,source,target):
    adj = {}
    for e in forest:
        a,b = edges[e]
        adj.setdefault(a,[]).append((b,e))
        adj.setdefault(b,[]).append((a,e))
    queue = deque([(source,())])
    seen = {source}
    while queue:
        i,path = queue.popleft()
        if i==target:
            return path
        for j,e in adj.get(i,()):
            if j not in seen:
                queue.append((j,path+(e,)))
                seen.add(j)
    return None


def packing(capacity):
    """Search by forest exchanges, then verify the actual packed trees."""
    edges = sorted(capacity.elements())
    vertices = {i for pair in edges for i in pair}
    forests = [set() for _ in range(6)]
    for e in range(len(edges)):
        queue = deque([e])
        prev = {e:None}
        found = None
        while queue and found is None:
            x = queue.popleft()
            for j,T in enumerate(forests):
                if x in T:
                    continue
                cycle = find_path(T,edges,*edges[x])
                if cycle is None:
                    found = (x,j)
                    break
                for y in cycle:
                    if y not in prev:
                        prev[y] = (x,j)
                        queue.append(y)
        while found is not None:
            x,j = found
            forests[j].add(x)
            found = prev[x]
            if found is not None:
                forests[found[1]].remove(x)
    used = set()
    for T in forests:
        assert len(T)==len(vertices)-1 and T.isdisjoint(used)
        used.update(T)
        root = min(vertices)
        assert all(find_path(T,edges,root,i) is not None for i in vertices)
    assert not (Counter(edges[i] for i in used)-capacity)
    return len(vertices),len(used)


def verify_contraction():
    q_in,q_int,q_ext,q_mov,q_lens = capacities(Q)
    p_in,p_int,p_ext,p_mov,p_lens = capacities(P)
    assert q_in==p_in and q_lens==p_lens
    assert q_mov=={(6,32):(6,32,ZERO,ZERO,1),
                   (32,56):(32,56,ZERO,ZERO,1),
                   (22,45):(0,0,ZERO,(0,1,0),4),
                   (30,55):(0,0,ZERO,(1,0,-1),4)}
    assert p_mov=={k:(*v[:-1],5-v[-1]) for k,v in q_mov.items()}
    assert q_int-p_int==Counter({(0,22,45):3,(0,30,55):3})
    assert not p_int-q_int
    assert not q_ext-p_ext
    assert p_ext-q_ext==Counter({(6,32,ZERO,ZERO):3,(32,56,ZERO,ZERO):3})
    assert (sum(q_ext.values()),sum(p_ext.values()))==(207,213)
    groups = {u for u,i,j in p_int}
    assert groups=={0,3,13,42}
    packed = {}
    for u in sorted(groups):
        cap = Counter({(i,j):n for (v,i,j),n in p_int.items() if v==u})
        packed[u] = packing(cap)
    assert packed=={0:(39,228),3:(2,6),13:(2,6),42:(2,6)}
    constant = 3*380-6*76-27+sum(n for v,n in packed.values())
    assert constant==903
    return packed,constant


def gate_laws(d,sites):
    """Uniform subsets of n remote slots, conditional on the vacancy count."""
    M = 6*sites
    a = 4*M+1
    n,plus,minus = channels.channel_law(d,a)
    assert not minus.get(0) and M*(1-plus[0])<1
    assert n==a*d*d
    return n,plus,minus


def geometry_check(n,t=1):
    """Finite coarse polygon. Each vertex is expanded to a whole thick cube."""
    assert n>=1 and t>=1
    L = 2*t*n+4
    perimeter = ([(x,0) for x in range(L+1)]+
                 [(L,y) for y in range(1,5)]+
                 [(x,4) for x in range(L-1,-1,-1)]+
                 [(0,y) for y in range(3,0,-1)])
    bridge = (2,0)
    remote = {(2*t*i,4) for i in range(1,n+1)}
    ends = ((1,0),(3,0))
    def reach(missing,wide):
        todo = [ends[0]]
        allowed = set(perimeter)-missing
        reach = {ends[0]}
        while todo:
            i,j = todo.pop()
            for x,y in product(range(-1,2),repeat=2):
                if not wide and abs(x)+abs(y)!=1:
                    continue
                pos = i+x,j+y
                if pos in allowed and pos not in reach:
                    reach.add(pos)
                    todo.append(pos)
        return ends[1] in reach
    assert (L+1)+3==2*t*n+8
    assert all(abs(p[0]-q[0])>=2*t for p,q in combinations(remote,2))
    assert reach({bridge},False)
    assert reach(remote,False)
    assert all(not reach({bridge,q},True) for q in remote)
    return L


class IndependentRank(unittest.TestCase):
    def test_common_forest_basis(self):
        self.assertEqual(verify_contraction()[1],903)

    def test_conditioned_marginals(self):
        for d in (2,4,8,17):
            for sites in (1,101**3):
                n,pos,neg = gate_laws(d,sites)
                for e in range(d+1):
                    for f in range(d+1-e):
                        self.assertEqual(channels.pattern_prob(pos,n,e,f),
                                         channels.pattern_prob(neg,n,e,f))
                self.assertEqual((pos.get(0,0)-neg.get(0,0)),pos[0])

    def test_geometry(self):
        for n in (1,2,5,17,93):
            for t in (1,2,3):
                self.assertEqual(geometry_check(n,t),2*t*n+4)

    def test_gap_and_packing(self):
        for d in (2,4,9):
            for width in (100,101):
                sites = width**3
                n,positive,_ = gate_laws(d,sites)
                self.assertLess((1-positive[0])*6*sites,1)
                for t in (1,7,11):
                    shape = (2*t*n+8,8,4)
                    size = shape[0]*shape[1]*shape[2]*sites
                    h = 2*size
                    copies = 1
                    for axis in shape:
                        count,rem = divmod(h,2*axis*width)
                        self.assertEqual(rem,0)
                        copies *= count
                    self.assertEqual(copies*18**3*size,(9*h)**3)
                    # Only the single bridge cube differs in a coupled ring.
                    self.assertLess(2*10*sites*n*t,380*18**3*size)

    def test_probe_bound(self):
        # Exhaust all spanning subgraphs of a small auxiliary graph.
        # A check of the algebraic inequality independent of the atom test.
        E = list(combinations(range(5),2))
        def r(mask):
            labels = list(range(5))
            for k,(i,j) in enumerate(E):
                if (mask>>k)&1:
                    a,b = labels[i],labels[j]
                    labels = [b if x==a else x for x in labels]
            return 5-len(set(labels))
        rank = [r(i) for i in range(1<<len(E))]
        J = 1  # edge 01
        U = set(range(1<<len(E)))
        checks = 0
        for G in U:
            if not rank[G]==rank[G|J] or G&J:
                continue
            H = ((1<<len(E))-1) & ~(G|J)
            if rank[H]!=rank[H|J]:
                continue
            f0 = rank[H|G]-rank[H]
            S = H
            while True:
                diff = rank[S|G]-rank[S]-f0
                self.assertGreaterEqual(diff,rank[S|J]-rank[S])
                checks+=1
                if not S:
                    break
                S = (S-1)&H
        self.assertGreater(checks,100)


if __name__=="__main__":
    unittest.main()
