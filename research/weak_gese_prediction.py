"""Gauges and restricted calibration for the matched Q/P weak networks.

No optional packages needed for geometry, signatures or pivot checks.
Use --calibration and python-flint for the 34 restricted derivatives.
"""
from functools import lru_cache
from itertools import combinations
import argparse
import gzip
import json

if __package__:
    from . import weak_gese_torus as t
else:
    import weak_gese_torus as t
w=t.w
S=w.S
PICK=(1,2,10,14,16,17,27,34,39,45,55,61,64,65,68,70,72,73)
ANCHORS=(0,4,12,19)
E1=(172,302,(0,0,1))
E2=(172,247,w.ZERO)
OWNER={i:k for k,v in w.LONG.items() for i in v[1:-1]}
SHORT=sorted(e for e in w.graph("common")[0] if set(e[:2])&w.INSIDE)
INDEX={i:3*k for k,i in enumerate(sorted(w.INSIDE))}
NAMES=("A","SS","GS","A4","SS4")
FINE=10**14   # +/- 1e-10 in units 1e-24 A
NEAR=74*S//10


@lru_cache(None)
def freeze():
    """The listed Ge sites can be replaced by barycentric trial values.
    Other calibration variables will be long interiors and S bridges."""
    doc=json.loads(gzip.decompress(t.SUPPORT.read_bytes()))
    U=set(t.baseline())
    for rec in doc.values():
        U.update((i,j,tuple(g)) for i,j,g in rec["add"])
    L=cluster()
    assert len(L)==130 and not w.MOVED.intersection(L)
    assert set(PICK).isdisjoint(ANCHORS)
    center=t.lr.core_centers("000000")
    assert set(PICK)|set(ANCHORS)<=center.keys()
    for i,j,g in U:
        if i in PICK or j in PICK:
            assert i in L and j in L and w.c.add(L[i],g)==L[j]
    a,b,c,d=[w.point((i,L[i])) for i in ANCHORS]
    volume=abs(sum(x*y for x,y in zip(w.cross(w.sub(b,a),w.sub(c,a)),w.sub(d,a))))
    assert volume>10*S**3
    return len(U),volume//S**3


def cluster():
    z={}
    for i,n in t.lr.core_centers("000000").items():
        for j,g in [(i,w.ZERO)]+w.graph("common")[2][i]:
            a=w.c.add(n,g)
            assert z.setdefault(j,a)==a
    return z


def calibration():
    if __package__:
        from . import medium_certificate as m
    else:
        import medium_certificate as m
    freeze()
    m.ctx.prec=180
    err,J=m.evaluate(m.read(),True)
    assert all(abs(x)<m.R(1)/10**23 for x in err)
    inner={242,286}|{380+j for j,i in enumerate(m.SHIFT) if i not in (242,286)}
    assert len(inner)==10
    active=set(PICK)|w.INSIDE|inner
    cols=[3*i+h for i in sorted(active) for h in range(3)]
    assert len(cols)==291
    A=m.arb_mat([[r[i] for i in cols] for r in J])
    T=A.transpose()
    B=T*(A*T).inv()
    norms=[sum(abs(B[i,j]) for j in range(34)) for i in range(len(cols))]
    assert all(x<1025 for x in norms)
    chk=A*B
    assert all(abs(chk[i,j]-int(i==j))<m.R(1)/10**30 for i in range(34) for j in range(34))
    assert 1025*10**15<10**19 and 10**8*1025**2*10<10**19
    return max(float(x.abs_upper()) for x in norms)


@lru_cache(None)
def pair_distances():
    """All possible distances through 7.4 A. No distinct switch origins
    can meet this close. Labelled contact windows are used for proof only.
    """
    w.hc.distances()  # checks the inter-origin gap with integers
    v={}
    for i,j in combinations(range(380),2):
        for mode,X in zip(("Q","P"),w.CELLS):
            if mode=="P" and not {i,j}&w.MOVED:continue
            d,g=w.pg.nearest(X[i],X[j],w.L)
            if d<=(NEAR+S//100)**2:
                assert max(map(abs,g))<=1
                v[mode,(i,j,g)]=w.isqrt(d)
    order=sorted(v.values())
    gap=min(b-a for a,b in zip(order,order[1:]))
    assert gap>4*FINE
    K={(a[i],a[i+3],w.ZERO) for a in w.LONG.values()
       for i in ([1] if len(a)==6 else [0,3])}
    assert len(K)==27 and all(v["Q",e]<NEAR for e in K)
    return v


def paths(name):
    a,T,_=w.graph(name)
    return a|{e for pp in T.values() for e,_,_ in pp}


@lru_cache(None)
def first(name,mode):
    """Ordered contacts meeting interior chain coordinates, with all
    strong opposite-angle rods omitted since they impose no new row."""
    assert name in NAMES
    hi=(502 if name=="GS" else 343)*S//100
    ban=paths(mode) if name.endswith("4") else w.graph(mode)[0]
    out=[]
    for (phase,e),d in pair_distances().items():
        i,j,g=e
        if phase!=(mode if {i,j}&w.MOVED else "Q"):continue
        if not {i,j}&w.INSIDE:continue
        if not name.startswith("A") and w.kind((i,j))!=name[:2]:continue
        assert abs(d-hi)>FINE
        if d>=hi or e in ban:continue
        if {i,j}&w.MOVED:assert e==E1 and mode=="P"
        if {i,j}<=w.INSIDE:assert w.c.add(w.SITE[i],g)==w.SITE[j]
        out.append((d,e))
    return [e for d,e in sorted(out)]


def tokens(e):
    """Two endpoint tokens per seven-Se chain and one per six-Se chain.
    Each terminal interior site only reads its own token."""
    for i in e[:2]:
        if i not in OWNER:continue
        k=OWNER[i]
        v=w.LONG[k]
        if len(v)==6:
            yield k,0
        else:
            assert len(v)==7
            if i!=v[-2]:yield k,0
            if i!=v[1]:yield k,1


def matching(rows):
    occupied={}
    kept=[]
    def visit(e,seen):
        for h in tokens(e):
            if h in seen:continue
            seen.add(h)
            if h not in occupied or visit(occupied[h],seen):
                occupied[h]=e
                return True
        return False
    for e in rows:
        if visit(e,set()):kept.append(e)
    return kept


def interior(edges,X):
    return [w.vector(w.distance(i,j,g,X),INDEX.get(i),INDEX.get(j))
            for i,j,g in edges]


@lru_cache(None)
def pivots(name,mode):
    X=w.Q if mode=="Q" else w.P
    selected=matching(first(name,mode))
    last=w.key_rows("GS" if name=="GS" else "SS")
    rows=SHORT+selected+last
    assert len(rows)==len(set(rows))==207
    assert all(e in first(name,mode) for e in selected)
    assert all(("Q",e) in pair_distances() for e in last)
    w.singular_bound(interior(rows,X),207)
    return tuple(selected+last)


def outcome(name,cut):
    """Return the minimum and maximum confined modes per interior group
    at a fixed radius in units 1e-6 A outside transition windows."""
    out=[]
    for phase in ("Q","P"):
        r=cut*10**18
        v=pair_distances()
        def d(e):
            return v[phase if w.MOVED&set(e[:2]) else "Q",e]
        keys=pivots(name,phase)
        assert all(abs(d(e)-r)>FINE for e in keys)
        out.append(sum(d(e)>r for e in keys))
    return tuple(out)


def certify():
    w.verify_geometry()
    w.check_order()
    w.barriers("GS")
    w.barriers("SS")
    assert len(SHORT)==180
    assert all(g==w.ZERO for i,j,g in SHORT if {i,j}<=w.INSIDE)
    assert w.norm2(w.distance(*E1,w.P))<w.norm2(w.distance(*E2,w.Q))
    assert (paths("Q")^paths("P")).isdisjoint(
        {e for (k,e),d in pair_distances().items() if d<343*S//100 and not set(e[:2])&w.MOVED})
    report={}
    for name in NAMES:
        a,b=(first(name,k) for k in ("Q","P"))
        assert set(b)==set(a)|({E1} if name!="GS" else set())
        q,p=(pivots(name,k) for k in ("Q","P"))
        if name=="GS":assert q==p
        else:
            assert set(p)-set(q)=={E1} and set(q)-set(p)=={E2}
            assert tuple(e for e in q if e!=E2)==tuple(e for e in p if e!=E1)
        report[name]=(len(a),len(b),outcome(name,t.CUTOFF[name]))
    return report


if __name__=="__main__":
    if not __debug__:raise SystemExit("Assertions must be enabled")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calibration",action="store_true")
    args=p.parse_args()
    print("S incidence and anchor determinant",freeze())
    if args.calibration:print("Restricted inverse infinity norm",calibration())
    print("Contact pivots",certify())
