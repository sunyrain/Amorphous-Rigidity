"""Full-lift local rigidity for arbitrary Q/P mixtures. Standard library only.

Run without -O. Exact integer checks on the rational high-precision template,
with a uniform singular-value margin for independently perturbed positions.
A "bar" is used only for a rank or energy comparison, not as a new bond.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path
import argparse
import json
if __package__:
    from . import hidden_channels as hc, periodic_case as c, periodic_geometry as pg
else:
    import hidden_channels as hc, periodic_case as c, periodic_geometry as pg

L,S,CELLS,MOVED=hc.states()
Q,P=CELLS
assert S==10**24 and L==22448700*10**18
ALL=frozenset(range(380))
COMMON=ALL-MOVED
ZERO=c.ZERO
AXES=((1,0,0),(0,1,0),(0,0,1))
_,CHAINS=c.labels()
LONG={k:t for k,t in enumerate(CHAINS) if len(t)>=6}
INSIDE=frozenset(i for v in LONG.values() for i in v[1:-1])
BACK=COMMON-INSIDE
GOOD=("SSSS","GSSS","SGSS")
COUNTS={"SSSS":66,"GSSS":78,"SGSS":282,"GSSG":8,"GSGS":630}
# The extra rods below supplement all safe contacts at 3.43 or 5.02 A.
# The first number is the chain whose confined motion is being removed.
CRITICAL={"SS":((125,365,373),(20,102,140),(20,142,362),(101,313,359),
                 (10,118,189),(83,267,371),(76,213,250)),
          "GS":((101,38,314),)}
BASE={"SS":343,"GS":502}
# For the lifted interior matrix match every variable label to just one
# physical copy, with no identification of velocities in separate cells.
LIFTS={k:ZERO for k in LONG}
LIFTS.update({34:(-1,1,0),50:(-1,0,0),125:(-1,0,0)})
SITE={i:LIFTS[k] for k,v in LONG.items() for i in v[1:-1]}
SUPPORT=Path(__file__).with_name("weak_gese_patches.json")


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def cross(x,y):
    return tuple(x[j-2]*y[j-1]-x[j-1]*y[j-2] for j in range(3))


def norm2(a):
    return sum(t*t for t in a)


def rod(i,j,g):
    assert i!=j
    return (i,j,g) if i<j else (j,i,c.neg(g))


def kind(nodes):
    s=''.join('G' if i<76 else 'S' for i in nodes)
    return min(s,s[::-1])


def path_rows(nb,bonds):
    """Endpoints of all two- and three-bond paths, using lifted gains."""
    strong={rod(*b) for b in c.bars(nb,bonds)}
    torsions=defaultdict(list)
    for i,j,h in bonds:
        for a,x in nb[i]:
            if a==j:continue
            for b,y in nb[j]:
                if b==i:continue
                seq=(a,i,j,b)
                assert len(set(seq))==4
                e=rod(a,b,c.add(sub(h,x),y))
                torsions[kind(seq)].append((e,seq,(x,h,y)))
    return strong,dict(torsions)


@lru_cache(None)
def graph(mode):
    ge,bonds=c.atom_graph(swap=(mode=="P"))
    nb=c.adjacency(ge,bonds)
    if mode=="common":
        bonds=[e for e in bonds if set(e[:2])<=COMMON]
        nb=[[(j,g) for j,g in t if j in COMMON] if i in COMMON else []
            for i,t in enumerate(nb)]
        assert all(len(nb[i])>=2 for i in COMMON)
    else:
        assert mode in ("Q","P")
    strong,torsions=path_rows(nb,bonds)
    return strong,torsions,nb


@lru_cache(None)
def forbidden():
    """Exclude every pair at distance <=3 in either covalent graph."""
    result=set()
    for k in ("Q","P"):
        g,t,_=graph(k)
        result.update(g)
        result.update(r for paths in t.values() for r,_,_ in paths)
    return result


def point(slot):
    i,z=slot
    return tuple(x+L*a for x,a in zip(Q[i],z))


def distance(i,j,g,coords=Q):
    return pg.distance_vector(L,coords,i,j,g)


@lru_cache(None)
def contacts(mode):
    """All common weak test rods for which the chemical separation
    exceeds three bonds. Lengths have a guard at the fixed lower cutoff.
    """
    assert mode in BASE
    hi=BASE[mode]*S//100
    edges=set()
    for i,j in combinations(sorted(COMMON),2):
        if kind((i,j))!=mode:continue
        r,g=pg.nearest(Q[i],Q[j],L)
        assert max(map(abs,g))<=1
        if (i,j,g) in forbidden():continue
        if r<=hi**2:
            assert (hi-S//10**8)**2>r>(297*S//100)**2
            edges.add((i,j,g))
    return edges


def key_rows(mode):
    result=[]
    for k,i,j in CRITICAL[mode]:
        r,g=pg.nearest(Q[i],Q[j],L)
        assert (i,j,g) not in forbidden() and kind((i,j))==mode
        assert k in LONG and ({i,j}&set(LONG[k][1:-1]))
        assert min(isqrt(r),L-isqrt(r))>BASE[mode]*S//100+S//10**6
        result.append((i,j,g))
    return result


def rows_of(mode):
    strong,t,_=graph("common")
    if mode=="SSSS":
        # All four-Se paths on the 14 chains with l >= 6. A proper
        # subset of the 66 SSSS paths, unchanged at every Q/P switch.
        v={(a[i],a[i+3],ZERO) for a in LONG.values() for i in range(len(a)-3)}
        assert len(v)==55 and v<={r for r,_,_ in t[mode]}
        return strong|v
    if mode in COUNTS:
        return strong|{r for r,_,_ in t[mode]}
    return strong|contacts(mode)


def decode(z):
    q,i=divmod(z,380)
    assert 0<=q<27
    return i,(q//9-1,q//3%3-1,q%3-1)


def patch(mode):
    """Finite free patch. Ordering in the JSON only reduces fill-in."""
    v=json.loads(SUPPORT.read_text())[mode]
    V=list(map(decode,v))
    U=set(V)
    assert len(V)==len(U)
    assert {i for i,q in U}==(COMMON if mode in GOOD else BACK)
    assert all((i,ZERO) in U for i in (0,1,2))
    # Two translated patches share many noncollinear triples.
    overlap=[]
    for direction in AXES:
        nodes=[a for a in V if (a[0],c.add(a[1],direction)) in U]
        overlap.append(len(nodes))
        x=point(nodes[0])
        assert any(norm2(cross(sub(point(u),x),sub(point(v),x)))>(10*S*S)**2
                   for u,v in combinations(nodes[1:],2))
    rules=defaultdict(list)
    for i,j,g in sorted(rows_of(mode)):
        rules[i].append((j,g))
    edges=[]
    for u in V:
        i,a=u
        for j,g in rules[i]:
            v=(j,c.add(a,g))
            if v in U:
                assert distance(i,j,g)==sub(point(v),point(u))
                edges.append((u,v))
    return V,edges,tuple(overlap)


def vector(d,a,b):
    # An endpoint start index of None denotes a fixed exterior velocity.
    return [(t+j,sign*x) for t,sign in ((a,-1),(b,1)) if t is not None
            for j,x in enumerate(d) if x]


def patch_matrix(mode):
    V,edges,overlap=patch(mode)
    pin={(i,ZERO):j for i,j in enumerate((3,2,1))}
    # The 3+2+1 omitted coordinates fix only the six infinitesimal motions.
    d=sub(point((1,ZERO)),Q[0])
    e=sub(point((2,ZERO)),Q[0])
    assert abs(d[2])>S//100 and abs(cross(d,e)[0])>S*S//100
    columns={(v,k):None for v in V for k in range(pin.get(v,0),3)}
    columns={a:b for b,a in enumerate(columns)}
    E=[]
    for a,b in edges:
        z=sub(point(b),point(a))
        E.append([(columns[i,k],sign*x) for i,sign in ((a,-1),(b,1))
                  for k,x in enumerate(z) if (i,k) in columns and x])
    n=len(columns)
    assert n==3*len(V)-6
    return E,n,overlap


def pinned(mode):
    """The ten active slots or all long chain interiors. A pinned row
    with two free atoms must be internal to this *finite* lifted set."""
    E=[]
    if mode in ("Q","P"):
        coords=Q if mode=="Q" else P
        anchor={i:ZERO for i in MOVED}
        rows=graph(mode)[0]
    else:
        coords=Q
        anchor=SITE
        rows=rows_of(mode)|set(key_rows(mode))
    index={i:3*k for k,i in enumerate(sorted(anchor))}
    for i,j,g in sorted(rows):
        if i not in anchor and j not in anchor:continue
        if i in anchor and j in anchor:
            assert c.add(anchor[i],g)==anchor[j]
        E.append(vector(distance(i,j,g,coords),index.get(i),index.get(j)))
    return E,3*len(anchor)


def singular_bound(E,n,loaded=False):
    """Prove sigma_min>10^-8 for the lifted, pinned rod matrix in angstroms.
    Sparse integer Cholesky of X'X - shift, rounding only factor entries.
    Every error is a directly checked or Euclidean-division remainder.
    """
    assert len(E)<10000 and n<9000 and len(E)>=n
    d0=S//10**8
    H=[{i:-4*d0*d0} for i in range(n)]
    for row in E:
        assert len(row)<=(12 if loaded else 6) and len({i for i,x in row})==len(row)
        assert all(0<=i<n and abs(x)<(20 if loaded else 8)*S for i,x in row)
        v=sorted(row)
        for h,(i,x) in enumerate(v):
            z=H[i]
            for j,y in v[h:]:
                z[j]=z.get(j,0)+x*y
    nz=0
    biggest=0
    for i,h in enumerate(H):
        a=h.pop(i)
        assert a>0,(n,i)
        d=isqrt(a)
        biggest=max(biggest,d)
        terms=sorted((j,x//d) for j,x in h.items() if x)
        nz+=len(terms)
        for t,(j,x) in enumerate(terms):
            m=H[j]
            for k,y in terms[t:]:
                m[k]=m.get(k,0)-x*y
        h.clear()
    assert n*(2*biggest+1)<3*d0*d0
    return nz,biggest


def verify_geometry():
    """Only a single switch can enter a three-bond path. Check every
    resolved path and the two completions of each shared star."""
    hc.distances()
    assert len(COMMON)==370 and len(BACK)==301 and len(INSIDE)==69
    assert len(LONG)==14 and len(SITE)==69
    assert max(abs(x-y) for name,X in enumerate(CELLS)
               for i in range(3)
               for x,y in [(min(q[i] for q in X),max(q[i] for q in X))])<32*S
    assert all(max(q[i] for X in CELLS for q in X)-min(q[i] for X in CELLS for q in X)<32*S
               for i in range(3))
    a,t,_=graph("common")
    for name,X in (("Q",Q),("P",P)):
        strong,paths,nb=graph(name)
        assert a<=strong and len(a)==1145 and len(strong)==1192
        assert {k:len(L) for k,L in paths.items()}==COUNTS
        for k,v in t.items():
            assert set(v)<=set(paths[k])
        for i,arms in enumerate(nb):
            vals=[distance(i,j,g,X) for j,g in arms]
            if i<76:
                for a0,b0,c0,d0 in combinations([ZERO]+vals,4):
                    h0=cross(sub(b0,a0),sub(c0,a0))
                    assert abs(sum(x*y for x,y in zip(h0,sub(d0,a0))))>S**3//100
            for u,v in combinations(vals,2):
                assert norm2(cross(u,v))>10*S**4
        for k,allrows in paths.items():
            for (u,v,z),seq,(r,g,h) in allrows:
                b,i,j,d=seq
                x=distance(i,b,r,X)
                y=distance(i,j,g,X)
                w=distance(j,d,h,X)
                assert abs(sum(a*t for a,t in zip(cross(x,y),w)))>5*S**3//1000
                assert max(map(abs,z))<=3
                if k not in GOOD:assert INSIDE.isdisjoint(seq)
        # Every bar involving two movable atoms reads just one origin.
        for i,j,g in strong:
            if i in MOVED and j in MOVED:assert g==ZERO
    assert sum(COUNTS.values())==1064
    return {k:len(v) for k,v in t.items()}


def confined(k,mode):
    """Support strictly internal to one seven-Se chain. For chain 125
    also pin atom 376 to exhibit the one hidden dimension on four atoms."""
    x=CHAINS[k][1:-2 if k==125 and mode=="SS" else -1]
    assert len(x) in (4,5) and set(x)<=INSIDE
    return frozenset(x)


def barriers(mode):
    """Count every extra rod that could kill the localized modes. Include
    even 3-bond-path pairs, all species for SS and Ge--Se pairs for GS.
    Already implied opposite sides of angles are discarded."""
    critical=key_rows(mode)
    widths=[]
    for i,j,g in critical:
        r=norm2(distance(i,j,g))
        widths.append(isqrt(r))
    gap=S//10**6
    assert all(b-a>10*gap for a,b in zip(widths,widths[1:]))
    boxes=[]
    for k in sorted({k for k,_,_ in CRITICAL[mode]}):
        inside=confined(k,mode)
        assert all(inside.isdisjoint(z) for z in boxes)
        boxes.append(inside)
        marked=[e for (n,i,j),e in zip(CRITICAL[mode],critical) if n==k]
        for name,X in (("Q",Q),("P",P)):
            strong=graph(name)[0]
            rows={e for e in strong if set(e[:2])&inside}
            assert all(g==ZERO for i,j,g in rows if {i,j}<=inside)
            candidates=set()
            for i in inside:
                for j in ALL-{i}:
                    if mode=="GS" and j>=76:continue
                    r,g=pg.nearest(X[i],X[j],L)
                    e=rod(i,j,g)
                    if e not in strong:candidates.add((r,e))
            # Values preceding the keys are present even at the base
            # cutoff. No additional contact is possible until after every
            # key for this support has already entered.
            t=3*len(inside)-len(rows)
            assert t==(2 if len(inside)==5 else 1)
            lower=BASE[mode]*S//100
            v=sorted(candidates)
            assert len(v)>t and all(r<(lower-gap)**2 for r,e in v[:t-len(marked)])
            assert [e for r,e in v[t-len(marked):t]]==marked
            assert all(not MOVED.intersection(e[:2]) for r,e in v[:t])
            assert v[t][0]>(isqrt(v[t-1][0])+gap)**2
    return tuple(widths)


def check_order():
    """The three-by-three-by-three row lifts in the stored support are
    actual copies of each label. Key rows live in just one pinned cluster."""
    for mode in BASE:
        marks=set(key_rows(mode))
        extras=contacts(mode)
        assert not marks.intersection(extras)
        for i,j,g in graph("common")[0]|extras|marks:
            if i in INSIDE and j in INSIDE:
                assert c.add(SITE[i],g)==SITE[j]
        assert all(i in INSIDE or j in INSIDE for i,j,g in marks)
        assert all(i in BACK or i in INSIDE for i,j,g in marks)
    assert all(CHAINS[k][1:-1] for k in LONG)


def mechanical(full=False):
    check_order()
    out={}
    for name in ("Q","P","SS","GS"):
        E,n=pinned(name)
        singular_bound(E,n)
        out[name]=(len(E),n)
    for mode in ("SS","GS",*GOOD,"GSGS"):
        E,n,overlap=patch_matrix(mode)
        if full:singular_bound(E,n)
        out["free-"+mode]=((n+6)//3,len(E),n,overlap)
    return out


def main():
    if not __debug__:raise SystemExit("Assertions must be enabled")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full",action="store_true",
                    help="also check all six integer Cholesky certificates")
    args=ap.parse_args()
    print("Common torsion paths",verify_geometry())
    for mode in BASE:
        print("Critical distances in units of 10^-15 A",mode,
              tuple(d//10**9 for d in barriers(mode)))
    for name,result in mechanical(args.full).items():
        print(name,result)
    if args.full:print("All free and pinned singular-value certificates verified.")
    else:print("For the six large-patch singular-value certificates, run with --full.")


if __name__=="__main__":
    main()
