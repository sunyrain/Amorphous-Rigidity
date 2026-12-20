"""Independent 380-atom rigidity certificates. Pure Python 3.9+.

The computation uses all Cartesian atom velocities, every original bond,
and all pairs of neighbours of every atom. No body or hinge matrix is
used to compute a lower bound. Upper bounds are combinatorial.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
import json
import math
from pathlib import Path
from random import Random

DATA = Path(__file__).resolve().parent / "data" / "spatial"
SPEC = json.loads((DATA / "case380.json").read_text())
ZERO = (0, 0, 0)
PRIME = 1000003
SEED = 222840
N = 380


def add(a, b):
    return tuple(x+y for x,y in zip(a,b))


def neg(a):
    return tuple(-x for x in a)


def paired(choices):
    """0 unchanged, 1 both short bridges in balanced lift, 2 other cut."""
    assert len(choices) == 3 and set(choices) <= set("012")
    for c, (a,b,i,j,g) in zip(choices, SPEC["paired"]):
        if c != "0":
            yield (a,b,i,j if c=="1" else 7-j,tuple(g))


def cases():
    for chars in product("012", repeat=3):
        name = "".join(chars)
        yield name, list(paired(name)), False
    yield "swap", [], True
    for i in [1,2]:
        yield f"short{i}", SPEC["short"][:i], False


def gain_potentials(edges):
    """Lift each selected vertex exactly once, or signal an unbalanced cycle."""
    adj = defaultdict(list)
    for i,j,g in edges:
        adj[i].append((j,g))
        adj[j].append((i,neg(g)))
    root = min(adj)
    todo = [root]
    lifts = {root: ZERO}
    for i in todo:
        for j,g in adj[i]:
            h = add(lifts[i],g)
            if j in lifts:
                if h != lifts[j]:
                    raise ValueError("nonzero cycle")
            else:
                todo.append(j)
                lifts[j] = h
    assert len(todo) == len(adj)
    return lifts


def labels():
    """Port IDs and Se IDs of the initial cell. Atom indices start at zero."""
    E = SPEC["edges"]
    port_owner = {}
    for i,j,x,y,z,a,b,l in E:
        for u,v in ((a,i),(b,j)):
            assert port_owner.setdefault(u,v)==v
    assert set(port_owner)==set(range(76))
    assert all(port_owner[i]==i for i in range(64))
    assert len({port_owner[u] for u in range(64,76)})==12
    chains = []
    start = 100
    for row in E:
        end = start+row[7]
        chains.append(list(range(start,end)))
        start = end
    assert start == N
    return port_owner, chains


def atom_graph(edits=(), swap=False):
    """Keep a fixed numbering of all N atoms, redirect only specified bonds."""
    ports, chains = labels()
    if swap:
        for a,b in SPEC['exchange_pairs']:
            chains[a],chains[b] = chains[b],chains[a]
        assert {str(k):len(chains[int(k)]) for k in SPEC['exchange']}==SPEC['exchange']
    bonds = []
    for v in range(64,76):
        for z in [76+2*(v-64),77+2*(v-64)]:
            bonds.extend([(ports[v],z,ZERO),(z,v,ZERO)])
    for k, row in enumerate(SPEC["edges"]):
        seq = [row[5]]+chains[k]
        bonds.extend((i,j,ZERO) for i,j in zip(seq,seq[1:]))
        bonds.append((seq[-1],row[6],tuple(row[2:5])))
    ge = set(range(76))
    used = set()
    for a,b,i,j,g in edits:
        assert a!=b and not ({a,b} & used)
        used.update([a,b])
        assert 1<=i<len(chains[a])-1 and 1<=j<len(chains[b])
        u,v = chains[b][j-1:j+1]
        w = chains[a][i]
        ge.add(w)
        bonds.remove((u,v,ZERO))
        bonds.extend([(u,w,neg(g)),(w,v,tuple(g))])
    return ge,bonds


def adjacency(ge,bonds):
    adj = [[] for i in range(N)]
    for i,j,g in bonds:
        adj[i].append((j,g))
        adj[j].append((i,neg(g)))
    for i,neighbours in enumerate(adj):
        assert len(neighbours)==len(set(j for j,g in neighbours))==(4 if i in ge else 2)
        assert all(j!=i for j,g in neighbours)
    assert len(bonds)==N+len(ge)
    return adj


def trace(ge,adj):
    """Read the histogram back from actual bonds, including the 24 dimer Se."""
    hist = Counter()
    ends = Counter()
    used = set()
    for i in sorted(ge):
        for j,g in adj[i]:
            u,v = i,j
            length = 0
            h = g
            while v not in ge:
                length += 1
                assert length<=N
                used.add(v)
                w,delta = next(e for e in adj[v] if e[0]!=u)
                h = add(h,delta)
                u,v = v,w
            assert length>0 and v!=i
            if i<v:
                hist[length]+=1
                if length==1:
                    ends[i,v,h]+=1
    assert len(used)==N-len(ge)
    assert sum(hist.values())==2*len(ge)
    assert sum(l*c for l,c in hist.items())==len(used)
    assert max(ends.values())==2
    assert sum(s==2 for s in ends.values())==12
    return hist


def bars(adj,bonds):
    # The law of cosines replaces the angle by the opposite length.
    yield from bonds
    for nn in adj:
        for (u,p),(v,q) in combinations(nn,2):
            yield u,v,add(q,neg(p))


def order(rows):
    # Static minimum degree elimination of the undirected squared graph.
    # Only a column permutation, unrelated to the 6-variable body reduction.
    import heapq
    nbr = [set() for i in range(N)]
    for i,j,g in rows:
        nbr[i].add(j)
        nbr[j].add(i)
    pq = [(len(s),i) for i,s in enumerate(nbr)]
    heapq.heapify(pq)
    perm = {}
    while len(perm)<N:
        degree,i = heapq.heappop(pq)
        if i in perm or len(nbr[i])!=degree:
            continue
        perm[i] = 3*len(perm)
        for j in nbr[i]:
            nbr[j].update(nbr[i])
            nbr[j].remove(j)
            nbr[j].remove(i)
            heapq.heappush(pq,(len(nbr[j]),j))
    return perm


def rank_lower(ge,bonds,mod=PRIME,seed=SEED,coords=None):
    """One nonzero minor suffices. No numerical cutoff or probabilistic upper."""
    assert mod>=3 and all(mod%i for i in range(2,math.isqrt(mod)+1))
    adj = adjacency(ge,bonds)
    raw = list(bars(adj,bonds))
    perm = order(raw)
    tail = 3*N
    q = [[] for i in range(tail)]
    loads = []
    if coords is None:
        rng = Random(seed)
        pos = [tuple(rng.randrange(mod) for _ in range(3)) for i in range(N)]
    else:
        side,points = coords
        inv = pow(side,-1,mod)
        pos = [tuple(x*inv%mod for x in p) for p in points]

    def put(row):
        if not row:
            return
        h = min(row)
        if h<tail:
            q[h].append(row)
        else:
            loads.append([row.get(tail+k,0) for k in range(6)])

    for i,j,g in raw:
        d = add(add(pos[j],g),neg(pos[i]))
        r = {}
        for k in range(3):
            r[perm[i]+k] = -d[k]
            r[perm[j]+k] = d[k]
            r[tail+k] = d[k]*g[k]
            l = (k+1)%3
            r[tail+3+k] = d[k]*g[l]+d[l]*g[k]
        put({k:x%mod for k,x in r.items() if x%mod})
    rank = 0
    for k,queue in enumerate(q):
        if not queue:
            continue
        rank+=1
        pivot = min(queue,key=len)
        inv = pow(pivot[k],-1,mod)
        for other in queue:
            if other is pivot:
                continue
            scale = other[k]*inv%mod
            for h,y in pivot.items():
                z = (other.get(h,0)-scale*y)%mod
                if z:
                    other[h]=z
                else:
                    other.pop(h,None)
            assert k not in other
            put(other)
        queue.clear()
    actual = len(raw)-rank
    assert actual>=len(loads)
    probes = [int(any(r[k] for r in loads)) for k in [3,4,5]]
    probes.append(int(any(sum(r[:3])%mod for r in loads)))
    basis = {}
    for row in loads:
        for k,v in enumerate(row):
            if not v:
                continue
            if k not in basis:
                basis[k]=row
                break
            a = basis[k]
            t = v*pow(a[k],-1,mod)%mod
            for j in range(k,6):
                row[j] = (row[j]-t*a[j])%mod
    return rank, rank+len(basis), tuple(probes)


def body_rows(edits=(), swap=False):
    """Return (contracted vertex I,J, gain, Ge labels, Se count) per arm pair."""
    E = [(i,j,(x,y,z),a,b,l) for i,j,x,y,z,a,b,l in SPEC["edges"]]
    if swap:
        for k,l in SPEC["exchange"].items():
            E[int(k)] = (*E[int(k)][:-1],l)
    for t,(a,b,i,j,g) in enumerate(edits):
        for k,h,left,loss in ((a,ZERO,i,1),(b,neg(g),j,0)):
            u,v,q,r,s,l = E[k]
            E[k] = (u,64+t,h,r,76+t,left)
            E.append((64+t,v,add(q,neg(h)),76+t,s,l-left-loss))
    assert all(l>0 for *_,l in E)
    return E


def certificate(edits=(),swap=False):
    """Combinatorial upper bound, derived without any modular output."""
    E = body_rows(edits,swap)
    n = len(E)//2
    assert n==64+len(edits)
    assert all(t==4 for t in Counter(u for e in E for u in e[:2]).values())
    m = sum(max(0,5-l) for *_,l in E)
    u = sum(max(0,l-5) for *_,l in E)
    balanced = set(SPEC["balanced"])
    defect = 0
    if not swap:
        assert len(balanced)==45 and all(E[k][-1]==1 for k in balanced)
        assert len(gain_potentials(E[k][:3] for k in balanced))==30
        # Enlarge the lift only if both incident one-Se bridges are compatible.
        for t,(a,b,*_) in enumerate(edits):
            extra = {k for k in (a,b,128+2*t,129+2*t) if E[k][-1]==1}
            if len(extra)!=2 or a in balanced or b in balanced:
                continue
            v = len(gain_potentials(E[k][:3] for k in balanced))
            try:
                loc = gain_potentials(E[k][:3] for k in balanced|extra)
            except ValueError:
                continue
            if len(loc)==v+1:
                balanced |= extra
        r = len(gain_potentials(E[k][:3] for k in balanced))
        defect = 4*len(balanced)-(6*r-6)
        assert defect>=0
    max_a = 3*N-3-u
    max_b = min(max_a+6,3*N-6*n-u + m-defect)
    return m, u, defect, max_a, max_b


def verify(name,edits,swap=False,mod=PRIME,seed=SEED,coords=None):
    ge, bonds = atom_graph(edits,swap)
    adj = adjacency(ge,bonds)
    hist = trace(ge,adj)
    assert hist==Counter(l for *_,l in body_rows(edits,swap))+Counter({1:24})
    m,u,defect,ra,rb = certificate(edits,swap)
    rank,aug,probes = rank_lower(ge,bonds,mod,seed,coords)
    assert (ra,rb)==(rank,aug), (name,(ra,rb),(rank,aug))
    return len(ge),u,m,defect,rank,aug,aug-rank,probes


if __name__=="__main__":
    print("case Ge internal rows certified_defect A A+ elastic xy,yz,zx,bulk")
    for name,edits,swap in cases():
        print(name,*verify(name,edits,swap))
