"""Exact comparison with homogeneous Q. Standard library, no float rank.

This file alone uses periodic displacements. The full-lift mixing result
is verified independently in weak_gese.py.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt
if __package__:
    from . import weak_gese as w, layer_rows as lr
else:
    import weak_gese as w, layer_rows as lr

S,L=w.S,w.L
STRONG,PATHS,ADJ=w.graph("Q")
MIX={"all":("SS","GS","GG"),"SS":("SS",),"GS":("GS",),"GG":("GG",)}


@lru_cache(None)
def cluster():
    """One finite rigid lift, with *all* the strong opposite sides inside."""
    z={}
    for i,h in lr.core_centers("000000").items():
        for j,g in [(i,w.ZERO)]+ADJ[i]:
            k=w.c.add(h,g)
            assert z.setdefault(j,k)==k
    assert len(z)==132
    rows=[r for r in STRONG if redundant(r,z)]
    assert len(rows)==435 and set(z)&set(range(76))==set(lr.core_centers("000000"))
    pin={0:3,1:2,2:1}
    d,e=(w.sub(w.point((j,z[j])),w.Q[0]) for j in (1,2))
    assert abs(d[2])>S//100 and abs(w.cross(d,e)[0])>S*S//100
    cols=[(i,k) for i in sorted(z) for k in range(pin.get(i,0),3)]
    E=matrix(rows,{v:j for j,v in enumerate(cols)})
    assert len(cols)==390
    w.singular_bound(E,390)
    return z


def redundant(edge,z):
    i,j,g=edge
    return i in z and j in z and w.c.add(z[i],g)==z[j]


@lru_cache(None)
def candidates():
    hits=[]
    for i,j in combinations(range(380),2):
        r,g=w.pg.nearest(w.Q[i],w.Q[j],L)
        if 4*r>=L*L or (i,j,g) in STRONG:continue
        hits.append((r,(i,j,g)))
    return sorted(hits)


def matrix(rows,cols,load=False):
    E=[]
    for i,j,g in rows:
        assert max(map(abs,g))<=1
        d=w.distance(i,j,g)
        a=[(cols[q,k],sg*x) for q,sg in ((i,-1),(j,1))
           for k,x in enumerate(d) if (q,k) in cols and x]
        if load:
            x,y,z=d
            h,l,m=g
            b=(x*h,y*l,z*m,x*l+y*h,y*m+z*l,z*h+x*m)
            a.extend((len(cols)+k,t) for k,t in enumerate(b) if t)
        E.append(a)
    return E


def loaded(rows):
    """Remove 3 translations and l-5 interior coordinates per long chain."""
    assert all(not ({i,j}&w.INSIDE) for i,j,g in rows)
    edges=sorted(STRONG|set(rows))
    order=w.c.order(edges)
    pin={(0,k) for k in range(3)}
    for t in w.LONG.values():
        pin.update((i,0) for i in t[1:len(t)-4])
    assert len(pin)==30
    cols=[(i,k) for i in sorted(order,key=order.get)
          for k in range(3) if (i,k) not in pin]
    assert len(cols)==1110
    E=matrix(edges,{v:j for j,v in enumerate(cols)},bool(rows))
    if rows:w.singular_bound(E,1116,loaded=True)
    else:w.singular_bound(E,1110)
    return len(E)


def sparse():
    """Six GSSG paths already carry six strains in pure Q.
    Fix the 27 long-chain interior modes with another 27 SSSS paths.
    """
    picks={(3,60,w.ZERO),(6,15,w.ZERO),(8,9,w.ZERO),(28,66,w.ZERO),
           (35,46,w.ZERO),(36,38,(0,0,-1))}
    assert picks<={e for e,_,_ in PATHS["GSSG"]}
    assert loaded(picks)==1198
    keys={(t[i],t[i+3],w.ZERO) for t in w.LONG.values()
          for i in ([1] if len(t)==6 else [0,3])}
    assert len(keys)==27
    assert keys<={e for e,_,_ in w.graph("common")[1]["SSSS"]}
    a={v:3*k for k,v in enumerate(sorted(w.INSIDE))}
    E=[]
    for i,j,g in sorted(STRONG|keys):
        if not {i,j}&w.INSIDE:continue
        assert (i,j,g) in w.graph("common")[0]|keys
        if {i,j}<=w.INSIDE:assert g==w.ZERO
        E.append(w.vector(w.distance(i,j,g),a.get(i),a.get(j)))
    assert len(E)==207
    w.singular_bound(E,207)
    return len(picks),len(keys)


def six(mode,skip3=False):
    three={r for pp in PATHS.values() for r,_,_ in pp}
    picks=[]
    z=cluster()
    for r,e in candidates():
        if w.kind(e[:2]) not in MIX[mode]:continue
        if skip3 and e in three:continue
        if redundant(e,z):continue
        picks.append((isqrt(r),e))
        if len(picks)==7:break
    assert len(picks)==7 and all(v-u>S//10**6 for (u,_),(v,_) in zip(picks,picks[1:]))
    if mode=="SS":assert all(e not in three for _,e in picks[:6])
    loaded([e for _,e in picks[:6]])
    return picks[:6]


if __name__=="__main__":
    if not __debug__:raise SystemExit("Assertions must be enabled")
    print("Strong Q",loaded([]))
    print("Sparse torsions",sparse())
    for m,h in [(n,False) for n in MIX]+[("all",True)]:
        print(m,h,[(d//10**9,e[0],e[1]) for d,e in six(m,h)])
    print("GSSG",loaded([e for e,_,_ in PATHS["GSSG"]]))
