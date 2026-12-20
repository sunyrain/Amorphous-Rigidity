"""Integer verification of the rank on the exact moment-matching chart."""
from itertools import combinations,combinations_with_replacement
import json
if __package__:
    from . import periodic_schur as s
else:
    import periodic_schur as s
pg=s.pg
c=pg.c
D=c.DATA/'matched_center.json'
U=10**24
L=22_448_700*(U//pg.U)
K=10**10
SHIFT=tuple(sorted(map(int,pg.database(pg.MATCH)['changes']['000100'])))


def center(code):
    obj=json.loads(D.read_text())
    assert code in pg.DUO and obj['scale']==U and obj['side']==L
    assert obj['moved']==list(SHIFT) and len(obj['xyz'])==390
    q=[tuple(v) for v in obj['xyz']]
    pos=q[:380]
    if code==pg.DUO[1]:
        for j,v in zip(SHIFT,q[380:]):pos[j]=v
    assert all(len(v)==3 and all(type(t) is int for t in v) for v in pos)
    old=pg.coordinates(code,pg.MATCH)
    assert L==old[0]*(U//pg.U)
    assert all(2*abs(x-y*(U//pg.U))<U//pg.U
               for p,r in zip(pos,old[1]) for x,y in zip(p,r))
    return pos


def geometry(code):
    p=center(code)
    ge,bonds=c.atom_graph(*pg.getrules(code))
    adj=c.adjacency(ge,bonds)
    actual={(i,j,g) if i<j else (j,i,c.neg(g)) for i,j,g in bonds}
    found=set()
    counts=[0,0]
    for i,j in combinations(range(c.N),2):
        d2,g=pg.nearest(p[i],p[j],L)
        if d2<(275*U//100)**2:
            found.add((i,j,g))
            assert (231*U//100)**2<d2<(242*U//100)**2
        else:assert d2>(297*U//100)**2
        for h,(a,b) in enumerate(((340,380),(289,315))):
            if (i in ge)!=(not h) or (j in ge)!=(not h):continue
            x,y=a*U//100,b*U//100
            assert min(abs(d2-x*x),abs(d2-y*y))>U*U//10**8
            if x*x<d2<y*y:counts[h]+=1
    assert counts==[73,10] and found==actual
    for i,nb in enumerate(adj):
        for (j,g),(k,h) in combinations(nb,2):
            u=pg.distance_vector(L,p,i,j,g)
            v=pg.distance_vector(L,p,i,k,h)
            assert 4*pg.dot(u,v)**2<3*pg.dot(u,u)*pg.dot(v,v)
    return p,adj,bonds


def gram(code):
    p,adj,bonds=geometry(code)
    edges=list(c.bars(adj,bonds))
    assert len(edges)==1216
    pin=set(s.lr.pins(code,pg.MATCH))
    order=c.order(edges)
    cols=sorted((i for i in range(3,3*c.N) if i not in pin),
                key=lambda j:order[j//3]+j%3)
    dof={k:j for j,k in enumerate(cols)}
    n=len(cols)
    assert n==1110
    m=n+(6 if code==pg.DUO[1] else 0)
    H=[{} for i in range(m)]
    for i,j,g in edges:
        d=pg.distance_vector(L,p,i,j,g)
        assert i!=j and pg.dot(d,d)<25*U*U
        row={dof[3*t+h]:sign*q*U for t,sign in ((i,-1),(j,1))
             for h,q in enumerate(d) if 3*t+h in dof}
        if m>n:
            x,y,z=d
            for k,v in enumerate((x*x,y*y,z*z,2*x*y,2*y*z,2*x*z)):
                row[n+k]=v
        for (a,v),(b,w) in combinations_with_replacement(sorted(row.items()),2):
            H[a][b]=H[a].get(b,0)+v*w
    assert U%K==0
    d=U**4
    for k,row in enumerate(H):
        row[k]-=d//(K*K)
        H[k]={j:(v*s.UNIT//d,1) for j,v in row.items()}
    return H


def prove(code):
    H=gram(code)
    n=len(H)
    for k,h in enumerate(H):
        pivot=h.pop(k)
        if pivot[1]>=pivot[0]:raise ArithmeticError(('pivot',k,pivot))
        v=sorted(h.items())
        for t,(i,a) in enumerate(v):
            z=s.ratio(a,pivot)
            r=H[i]
            for j,b in v[t:]:r[j]=s.minus(r.get(j,s.ZERO),z,b)
        h.clear()
    assert 3500*K<10**15
    return n


if __name__=='__main__':
    for code in pg.DUO:
        print(code,prove(code),K,flush=True)
