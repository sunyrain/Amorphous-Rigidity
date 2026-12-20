"""Certified scalar shear and its first derivative via interval Schur complements.

Only integer arithmetic. A column permutation is used for speed.
The limits of the computed intervals enclose the exact answer irrespective
of the heuristic used to order the variables.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import isqrt
if __package__:
    from . import periodic_bounds as pb, layer_rows as lr
else:
    import periodic_bounds as pb, layer_rows as lr
pg=pb.pg
BITS=320
UNIT=1<<BITS
ZERO=(0,0)


def ratio(x,y):
    a,r=x
    b,s=y
    assert b>s
    c=a*UNIT//b
    return c,(a*UNIT-b*c+r*UNIT+s*abs(c)+b-s-1)//(b-s)


def minus(x,z,y):
    a,r=x
    b,s=z
    c,t=y
    p=b*c
    q=p>>BITS
    return (a-q,r+((p-q*UNIT+s*(abs(c)+t)+t*abs(b)+UNIT-1)>>BITS))


@lru_cache(maxsize=8)
def rows(code,source,strong):
    _,terms=pb.build(code,source)
    pins=set(lr.pins(code,source)) if strong else set()
    edges=set()
    for co,den,weak,load in terms:
        if weak and strong: continue
        edges.update(combinations(sorted({i//3 for i,a in co if i>=3}),2))
    order=pb.c.order([(i,j,None) for i,j in edges])
    dofs=sorted((j for j in range(3,3*pb.c.N) if j not in pins),
                key=lambda j:order[j//3]+j%3)
    cols={k:j for j,k in enumerate(dofs)}
    n=len(cols)
    assert n==(1110 if strong else 1137)
    result=[]
    for co,den,weak,load in terms:
        if weak and strong: continue
        # unknowns in A, double the applied strain and displacements
        c=sorted((cols[i],x*pg.U) for i,x in co if i in cols and x)
        f=[x//(pb.T//2) for x in load]
        assert all(x==y*(pb.T//2) for x,y in zip(load,f))
        result.append((c,f,den,weak))
    return n,result


def assemble(n,raw,x):
    out=[{} for _ in range(n+5)]
    for row,f,d,tw in raw:
        v=row+[(n+j,a) for j,a in enumerate(f) if a]
        p,q=(x.numerator,x.denominator) if tw else (1,1)
        for k,(i,u) in enumerate(v):
            r=out[i]
            m=(u*p)<<BITS
            for j,w in v[k:]:
                a,s=r.get(j,ZERO)
                r[j]=(a+(m*w)//(q*d),s+1)
    return out


def solve(H,n,back):
    for k in range(n):
        h=H[k]
        pivot=h.pop(k)
        if pivot[1]>=pivot[0]: raise ArithmeticError(('pivot',k,pivot))
        v=sorted(h.items())
        for t,(i,a) in enumerate(v):
            z=ratio(a,pivot)
            h[i]=z
            r=H[i]
            for j,b in v[t:]:
                r[j]=minus(r.get(j,ZERO),z,b)
    E=[H[n+i][n+i] for i in range(5)]
    if not back: return E,None
    w=[]
    for i in range(5):
        u=[None]*n
        for k in reversed(range(n)):
            f,s=H[k].get(n+i,ZERO)
            y=(-f,s)
            for j,a in H[k].items():
                if j<n:y=minus(y,a,u[j])
            u[k]=y
        w.append(u)
    return E,w


def weak_squares(raw,w):
    buf=[]
    for i,u in enumerate(w):
        lo=hi=0
        for c,f,d,tw in raw:
            if not tw: continue
            a=f[i]*UNIT
            r=0
            for j,x in c:
                a+=x*u[j][0]
                r+=abs(x)*u[j][1]
            low=max(abs(a)-r,0)
            lo+=low*low//(d*UNIT)
            hi+=(abs(a)+r)**2//(d*UNIT)+1
        buf.append((lo,hi))
    return buf


def mean(v):
    return tuple((3*sum(t[:4])+t[4])*F(1,60*pb.c.N*UNIT) for t in zip(*v))


def response(code,source,x):
    assert isinstance(x,F) and x>=0
    n,raw=rows(code,source,not x)
    H=assemble(n,raw,x)
    G,w=solve(H,n,bool(x))
    f=mean([(a-s,a+s) for a,s in G])
    if not x: return f,None
    slope=mean(weak_squares(raw,w))
    return f,slope
