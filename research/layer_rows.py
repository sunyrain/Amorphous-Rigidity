"""Finite local reductions for the 380-atom layered cells.

rows(code) returns sorted (i,j,g) with i<j and all three components of g.
pins(code) returns sorted Cartesian column indices, excluding translations.
The code never evaluates a Bloch symbol. See LAYER_ROWS.md.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations

if __package__:
    from . import periodic_geometry as pg
else:
    import periodic_geometry as pg

c = pg.c
ZERO = c.ZERO


def orient(a,b):
    """Return the quotient bar and the lift of its smaller endpoint."""
    (i,h),(j,k) = sorted((a,b))
    assert i < j
    return (i,j,c.add(k,c.neg(h))),h


def ends(row,shift):
    i,j,g = row
    return (i,shift),(j,c.add(shift,g))


def point(coords,node):
    side,p = coords
    i,h = node
    return tuple(x+side*t for x,t in zip(p[i],h))


def matrix_row(coords,a,b,cols):
    """Independent Cartesian velocities at all free nodes of a finite lift."""
    d = tuple(y-x for x,y in zip(point(coords,a),point(coords,b)))
    return {cols[u,k]:s*x for u,s in ((a,-1),(b,1)) for k,x in enumerate(d)
            if (u,k) in cols and x}


def independent(raw,prime=c.PRIME):
    """Indices of a greedy independent subset over the indicated prime field."""
    pivots = {}
    for i,raw_row in enumerate(raw):
        row = {j:x%prime for j,x in raw_row.items() if x%prime}
        while row:
            k = min(row)
            if k not in pivots:
                scale = pow(row[k],-1,prime)
                pivots[k] = {j:x*scale%prime for j,x in row.items()}
                yield i
                break
            scale = row[k]
            for j,x in pivots[k].items():
                y = (row.get(j,0)-scale*x)%prime
                if y:
                    row[j] = y
                else:
                    row.pop(j,None)


def columns(nodes,skip=()):
    free = ((v,k) for v in sorted(nodes) for k in range(3) if (v,k) not in skip)
    return {key:j for j,key in enumerate(free)}


def lift_rank(coords,edges,prime=c.PRIME):
    nodes = {v for e in edges for v in e}
    cols = columns(nodes)
    return list(independent((matrix_row(coords,a,b,cols) for a,b in edges),prime))


def stars(ge,adj,bonds,coords):
    """One private chord per Ge star, shared chords are always retained."""
    raw = Counter(orient((i,ZERO),(j,g))[0] for i,j,g in c.bars(adj,bonds))
    assert Counter(raw.values())[2]==24 and max(raw.values())==2
    dropped = set()
    selected = {}
    for i in sorted(ge):
        arms = sorted(adj[i])
        center = (i,ZERO)
        pairs = list(combinations(arms,2))
        omit = next(e for e in pairs if raw[orient(*e)[0]]==1)
        dropped.add(orient(*omit)[0])
        keep = [(center,v) for v in arms] + [e for e in pairs if e!=omit]
        assert len(keep)==len(lift_rank(coords,keep))==9
        selected[i] = keep
    assert len(dropped)==len(ge)
    return set(raw)-dropped,selected


def core_centers(code):
    """Absolute Ge lifts in a single finite patch. Only used without exchange."""
    assert code[3]=="0"
    base = {
        (-1,-1,0): (53,67),
        (-1, 0,0): (4,63,64),
        (-1, 0,1): (1,18,20,30,39,40,52),
        ( 0,-1,0): (22,),
        ( 0,-1,1): (2,36,45,55,61,68,72),
        ( 0, 0,0): (0,19,27,44,65,70),
        ( 0, 0,1): (10,12,14,16,17,26,34,48,49,62,73,74,75),
    }
    lifted = {i:h for h,ids in base.items() for i in ids}
    extra = ((117,(0,-1,1)),(252,(-1,0,0)),(366,(0,-1,1)))
    for digit,(i,h) in zip(code[:3],extra):
        if digit=="1":
            lifted[i] = h
    return lifted


def core_cuts(code):
    """Closed-form list of Ge-Ge bars to discard, including the gains."""
    if code[3]=="1":
        return set()
    cuts = {(55,72,ZERO),(61,62,(0,1,0)),(61,68,ZERO),
            (63,64,ZERO),(65,70,ZERO),(70,73,(0,0,1))}
    if code[0]=="1":
        cuts.add((68,117,ZERO))
    if code[2]=="1":
        cuts.add((61,366,ZERO))
    menu = [(53,67,ZERO),(53,55,(1,0,1)),(48,62,ZERO),(45,72,ZERO)]
    cuts.update(menu[:code[:3].count("1")+int(code[1]=="1")])
    return cuts


def core_rows(code,selected,available):
    """Concrete finite edges in the lifted core, not periodic velocity rows."""
    centers = core_centers(code)
    lifts = {}
    for a,h in sorted(centers.items()):
        for edge in selected[a]:
            row,g = orient(*edge)
            offset = c.add(h,g)
            old = lifts.setdefault(row,offset)
            assert row in available and old==offset
    for row in sorted(available):
        i,j,g = row
        if i in centers and j in centers and c.add(centers[i],g)==centers[j]:
            lifts[row] = centers[i]
    return lifts


def chains(ge,adj):
    """Follow oriented Ge-Se-...-Ge chains, keeping the full lift."""
    for i in sorted(ge):
        for j,g in adj[i]:
            seq = [(i,ZERO),(j,g)]
            while seq[-1][0] not in ge:
                u,v = seq[-2][0],seq[-1][0]
                w,h = next((b,x) for b,x in adj[v] if b!=u)
                seq.append((w,c.add(seq[-1][1],h)))
                assert len(seq)<=c.N
            if i < seq[-1][0]:
                yield seq


def chain_block(seq):
    """Internal variables and every bar incident to them."""
    length = len(seq)-2
    assert length>=6
    inside = seq[2:length]
    fixed = {(seq[j],0) for j in range(3,length-2)}
    edges = [(seq[i],seq[i+1]) for i in range(1,length)]
    edges += [(seq[i-1],seq[i+1]) for i in range(1,length+1)]
    return inside,fixed,edges


def chain_pins(ge,adj,coords):
    result = []
    for seq in chains(ge,adj):
        if len(seq)<8:
            continue
        inside,fixed,edges = chain_block(seq)
        cols = columns(inside,fixed)
        mat = (matrix_row(coords,a,b,cols) for a,b in edges)
        assert len(list(independent(mat)))==len(cols)==len(edges)
        result.extend(3*i+k for (i,g),k in fixed)
    assert len(set(result))==len(result)
    return sorted(result)


@lru_cache(maxsize=216)
def _reduce(code,source=pg.COORDS):
    edits,swap = pg.getrules(code)
    coords = pg.coordinates(code,source)
    ge,bonds = c.atom_graph(edits,swap)
    adj = c.adjacency(ge,bonds)
    available,selected = stars(ge,adj,bonds,coords)
    cuts = core_cuts(code)
    if not swap:
        lifted = core_rows(code,selected,available)
        assert cuts<=lifted.keys()
        patch = {row:ends(row,h) for row,h in lifted.items()}
        nodes = {v for edge in patch.values() for v in edge}
        basis = [edge for row,edge in patch.items() if row not in cuts]
        assert len(lift_rank(coords,basis))==len(basis)==3*len(nodes)-6
        assert len(cuts)==6+2*code[:3].count("1")
    gauge = chain_pins(ge,adj,coords)
    assert len(gauge)==27-3*sum(t!="0" for t in code[:3])
    assert len(available-cuts)==2*c.N+5*len(ge)-24-len(cuts)
    return tuple(sorted(available-cuts)),tuple(gauge)


def rows(code,source=pg.COORDS):
    """Retained raw Cartesian bars, one directed representative per orbit."""
    return list(_reduce(code,source)[0])


def pins(code,source=pg.COORDS):
    """Tie each listed x component to the x component of Ge 0 in its layer."""
    return list(_reduce(code,source)[1])
