"""Finite certificates for the original 380 / 388 long-chain substitution model."""
from collections import defaultdict, Counter
from itertools import product
from functools import lru_cache
from pathlib import Path
from fractions import Fraction as F
if __package__:
    from . import composition_path as cp
else:
    import composition_path as cp
t=cp.t
Z=t.ZERO
SWITCHES=tuple(t.ACTIVE[t.LONG])
SHIFTS=tuple(t.NEIGHBOURS)
WITNESS=Path(__file__).resolve().parent/'data'/'spatial'/'composition_onset_original.txt'


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def neg(a):
    return tuple(-x for x in a)


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


@lru_cache(None)
def base():
    return tuple((i,j,tuple(g),len(r))for i,j,g,r in t.effective(t.BASE))


@lru_cache(None)
def events():
    return {w:tuple(sorted(t.event_ends(t.LONG,w))) for w in SWITCHES}


def endpoints(w,q):
    return tuple((add(x,q),i) for x,i in events()[w])


def beyond(U):
    return max(max(abs(x)for x in z) for z in U)


def interior_edges(U,wired,select):
    """The last auxiliary vertex is the exterior root when wired=True."""
    ids={u:i for i,u in enumerate(sorted(U))}
    root=len(ids)
    edges=[]
    def push(x,y,c):
        u,v=ids.get(x,root),ids.get(y,root)
        if min(u,v)==root or (not wired and max(u,v)==root):return
        assert u!=v
        edges.extend([tuple(sorted((u,v)))]*c)
    for x,i in sorted(U):
        for u,v,g,c in base():
            if i==u:push((x,i),(add(x,g),v),c)
            if wired and i==v and (sub(x,g),u) not in U:
                push((sub(x,g),u),(x,i),c)
    for q,w in sorted(select):
        push(*endpoints(w,q),2)
    return root+int(wired),sorted(edges)


@lru_cache(None)
def patch():
    P=defaultdict(set)
    for q,i in t.rigid_set(t.LONG):P[i].add(q)
    return dict(P)


def pure_graph():
    P=t.rigid_set(t.LONG)
    V={v for v in P if v[1] not in SWITCHES}
    S=P-V
    return interior_edges(V,False,S)


def single_graph():
    V=t.soft_set()
    marks=[((1,1,1),w)for w in SWITCHES]
    assert all(v in V for q,w in marks for v in endpoints(w,q))
    return interior_edges(V,True,marks)


def hole(j):
    F=set(map(neg,patch()[j]))
    # Every allowed patch translate shares a 0 body with adjacent translates.
    # The following finite flood fill tests connectedness outside the forbidden set.
    R=beyond(F)+1
    free=set(product(range(-R,R+1),repeat=3))-F
    todo=[(R,R,R)]
    while todo:
        x=todo.pop()
        if x not in free:continue
        free.remove(x)
        todo.extend(add(x,e) for e in SHIFTS)
    assert not free
    U=set()
    for i,V in patch().items():
        if i in SWITCHES:continue
        for z in F:
            x=add(z,min(V))
            if all(sub(x,a)in F for a in V):
                U.add((x,i))
    marks={(sub(x,q),w) for x,i in U for w,ends in events().items()
                            for q,k in ends if i==k}
    marks.discard((Z,j))
    return interior_edges(U,True,marks)


def graphs():
    yield 'off',single_graph()
    yield 'on',pure_graph()
    for j in SWITCHES:
        yield 'omit'+str(j),hole(j)


def verify(n,edges,colors,independent=False):
    assert len(colors)==len(edges)
    parent=[list(range(n))for _ in range(6)]
    def root(A,v):
        while A[v]!=v:
            A[v]=A[A[v]]
            v=A[v]
        return v
    count=0
    for (u,v),digit in zip(edges,colors):
        color=int(digit)
        assert 0<=color<=6
        if color==0:
            continue
        forest=parent[color-1]
        x,y=root(forest,u),root(forest,v)
        assert x!=y
        forest[x]=y
        count+=1
    assert count==(len(edges) if independent else 6*(n-1))
    return count


def finite():
    assert len(base())==69 and sum(c for _,_,_,c in base())==207
    V={i for u,v,_,_ in base() for i in (u,v)}
    assert len(V)==35 and set(patch())==V|set(SWITCHES)
    assert all(q in patch()[0]for q in product((0,1),repeat=3))
    assert all(max(map(abs,g))<=1 for _,_,g,_ in base())
    assert all(max(map(abs,sub(a,b)))<=1
               for (a,_),(b,_) in events().values())
    assert all(max(map(abs,g))<=1 for E in events().values()for g,_ in E)
    assert set(cp.star_ranks().values())=={6}
    assert set(cp.choices())==set(range(-14,35))
    assert beyond(x for V in patch().values()for x in V)==7
    assert beyond(x for x,i in t.soft_set())<=5
    colors=dict(line.split()for line in WITNESS.read_text().strip().splitlines())
    return {tag:(n,len(E),verify(n,E,colors[tag],tag=='off')) for tag,(n,E)in graphs()}


def rank_bounds(N,p):
    """Strict interior bounds for the thermodynamic free rank per cell."""
    assert 366<=N<=414 and 0<=p<=1
    common=903+2*(N-380)+9*p
    return common+207+3*p, common+min(207+6*p,210)


def endpoints_interval(N):
    low=1-(1-.0042)**(1/3)
    high=.963
    return (76+3*low)/N,(76+3*high)/N


if __name__=='__main__':
    print('endpoints',events())
    print('graphs',finite())
    for N in (380,388,395):
        print('Ge percent',N,tuple(x*100 for x in endpoints_interval(N)))
    print('388, Ge = 20%, strict rank bounds',rank_bounds(388,F(8,15)))
