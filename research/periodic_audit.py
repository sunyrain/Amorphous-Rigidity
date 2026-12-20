"""Integer certificates for PERIODIC_AUDIT.md.  Standard library only.

All subgraphs and gains are constructed from explicit instructions below.
The atomic rigidity matrices use no reduction to body or hinge variables.
An opposite-side distance row in the presence of both arm lengths has the
same infinitesimal kernel as a noncollinear angle row.
"""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from random import Random

O=(0,0,0)
A=(0,1,-1)
B=(1,-1,-1)
C=(1,-1,0)
D=(1,1,-1)
CONE=(A,B,C,D,(0,1,1),(1,1,0))
BASIS=(A,B,C,D,(1,0,1),(1,1,1))

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))

def sym(x,g):
    return (x[0]*g[0],x[1]*g[1],x[2]*g[2],
            x[0]*g[1]+x[1]*g[0],x[0]*g[2]+x[2]*g[0],x[1]*g[2]+x[2]*g[1])

def complete(n,omit):
    return [pair for pair in combinations(range(n),2) if pair not in omit]

def core_types():
    first=complete(6,[(1,2),(0,1),(0,2),(0,3),(4,5)])
    fifth=complete(6,[(2,3),(0,1),(0,2),(1,3),(0,4),(1,5)])
    last=complete(5,[(0,1),(2,3)])
    return [(6,[(a,b,2) for a,b in first]),
            (6,[(a,b,1 if (a,b) in ((0,3),(0,5),(1,2)) else 2)
                   for a,b in fifth]),
            (5,[(a,b,2) for a,b in last])]

def molecular_pair(gains):
    """35 Ge, 140 Se, four/two-fold, simple 4-regular quotient Ge graph."""
    types=core_types()
    edges=[]
    for j,k in enumerate((0,0,0,0,1,2)):
        offset=6*j
        n,E=types[k]
        edges.extend((offset+a,offset+b,O,l) for a,b,l in E)
        a,b=((1,2),(2,3),(0,1))[k]
        edges.append((offset+a,offset+b,gains[j],2))
    edges.extend((i,i+6,O,1) for i in (0,6,12,18))
    edges.extend([(25,32,O,2),(25,33,O,3),(0,24,O,8)])
    return 35,edges

def small_pair():
    """10 Ge, 40 Se, invisible yz strain."""
    es=complete(5,[(0,1),(1,2),(2,3)])
    out=[]
    for i,(u,v) in enumerate((((0,1,0),(1,1,0)),((0,0,1),(1,0,1)))):
        h=5*i
        out.extend((h+a,h+b,O,1 if t<3 else 2) for t,(a,b) in enumerate(es))
        out.extend([(h,h+1,u,2),(h+2,h+3,v,2)])
    return 10,out+[(1,6,O,2),(2,7,O,8)]

def verify_ge(g,E):
    degree=Counter(k for a,b,*r in E for k in (a,b))
    assert set(degree)==set(range(g)) and set(degree.values())=={4}
    assert len({(min(a,b),max(a,b)) for a,b,*r in E})==len(E)==2*g
    assert sum(l for a,b,v,l in E)==4*g
    assert all(a!=b and 1<=l and max(map(abs,v))<=1 for a,b,v,l in E)

def atom_edges(g,E):
    n=g
    arcs=[]
    for a,b,h,l in E:
        first=a
        for _ in range(l):
            arcs.append((first,n,O))
            first=n
            n+=1
        arcs.append((first,b,h))
    return n,arcs

def cpp_job(g,E,seed=19521):
    return f"{g} 0 {seed}\n"+" ".join(
        str(t) for a,b,h,l in E for t in (a,b,*h,a,b,l))+"\n"

def exchange50():
    """Interchange a two-Se chain and the eight-Se chain; all gains fixed."""
    g,E=small_pair()
    assert E[3]==(1,3,O,2) and E[-1]==(2,7,O,8)
    E[3]=(1,3,O,8)
    E[-1]=(2,7,O,2)
    return g,E

def rank(rows,p=1000003):
    piv={}
    for row in rows:
        z={j:v%p for j,v in row.items() if v%p}
        while z:
            i=min(z)
            if i not in piv:
                q=pow(z[i],-1,p)
                piv[i]={k:v*q%p for k,v in z.items()}
                break
            f=z[i]
            for k,t in piv[i].items():
                v=(z.get(k,0)-f*t)%p
                if v:z[k]=v
                else:z.pop(k,None)
    return len(piv)

def det(M):
    if not M:return 1
    if len(M)==1:return M[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]])
               for j,x in enumerate(M[0]) if x)

def same_sites50():
    """Two bonded networks on exactly the same 50 labelled coordinates."""
    g,E=small_pair()
    n,old=atom_edges(g,E)
    removed={(14,3,O),(43,44,O),(49,7,O)}
    inserted=[(14,44,O),(49,3,O),(43,7,O)]
    assert removed<=set(old)
    new=[arc for arc in old if arc not in removed]+inserted
    return n,old,new


def xyz_rows(g,E,seed=172452,atom_map=None):
    """Rows are unnormalised differential lengths, in integer arithmetic.
    A bond to a translated atom has an E g contribution.  Bond angles use
    the two consecutively lifted arms, including their translation change.
    """
    n,edges=atom_edges(g,E) if atom_map is None else atom_map
    rng=Random(seed)
    period=251
    positions=[tuple(rng.randrange(-120,121) for j in range(3)) for i in range(n)]
    assert len(set(positions))==n
    neighbours=[[] for i in range(n)]
    for u,v,t in edges:
        neighbours[u].append((v,t))
        neighbours[v].append((u,diff(O,t)))
    angles=[]
    for i,N in enumerate(neighbours):
        assert len(N)==(4 if i<g else 2)
        disps=[add(diff(positions[v],positions[i]),tuple(period*k for k in t))
               for v,t in N]
        for x,y in combinations(disps,2):
            assert any(x[k]*y[j]!=x[j]*y[k] for k,j in combinations(range(3),2))
        if i<g:
            assert all(det(list(T)) for T in combinations(disps,3))
        angles.extend((u,v,diff(t,s)) for (u,s),(v,t) in combinations(N,2))
    rows=[]
    for u,v,t in edges+angles:
        h=tuple(period*k for k in t)
        f=add(diff(positions[v],positions[u]),h)
        assert u!=v
        row={3*u+i:-x for i,x in enumerate(f)}
        row.update({3*v+i:x for i,x in enumerate(f)})
        rows.append((row,sym(f,h)))
    return n,rows

def xyz_cert(g,E,seed=172452,p=1000003,atom_map=None):
    n,rows=xyz_rows(g,E,seed,atom_map)
    i0=3*n
    base=rank((r for r,u in rows),p)
    aug=rank(({**r,**{i0+i:v for i,v in enumerate(u)}} for r,u in rows),p)
    yz=rank(({**r,i0:u[-1]} for r,u in rows),p)
    cone=rank(({**r,i0:2*(u[0]-u[1]+u[2])+u[4]} for r,u in rows),p)
    return (n,len(rows),base,aug,yz-base,cone-base)

def partitions(n):
    def search(a,top):
        if len(a)==n:
            yield a
        else:
            for t in range(top+2):
                yield from search(a+(t,),max(t,top))
    yield from search((0,),0)

def rigid_core(n,E):
    assert sum(5-l for a,b,l in E)==6*(n-1)
    degree=Counter(v for a,b,l in E for v in (a,b))
    assert min(degree.values())>=2
    for labels in partitions(n):
        value=sum(5-l for a,b,l in E if labels[a]!=labels[b])
        assert value>=6*max(labels),(labels,value,n,E)

def simple_cycles(g,E):
    """Every undirected simple cycle in the contracted Ge graph."""
    adj=[[] for _ in range(g)]
    for i,(a,b,h,l) in enumerate(E):
        adj[a].append((b,i))
        adj[b].append((a,i))
    def search(start,current,used,inds,second):
        for nxt,k in adj[current]:
            if nxt==start and len(used)>=3 and second<current:
                yield inds+(k,)
            elif nxt>start and nxt not in used:
                yield from search(start,nxt,used|{nxt},inds+(k,),nxt if second<0 else second)
    for start in range(g):
        yield from search(start,start,{start},(),-1)

def plane_bars():
    """Two quotient bodies; no parallel edges in the infinite cover."""
    X,Y,Z=(1,0,0),(0,1,0),(0,0,1)
    E=[(i,i,tuple(j*x for x in h)) for i,u in enumerate((Y,Z))
       for h in (u,add(X,u)) for j in range(1,4)]
    return E+[(0,1,h) for h in (O,X,diff(O,X))]

def compress_dirs(dirs):
    """Rational vector basis for a subset of three-dimensional integer directions."""
    out=[]
    for x in dirs:
        if not any(x) or len(out)==3:
            continue
        if not out or (len(out)==1 and any(x[i]*out[0][j]!=x[j]*out[0][i]
                      for i,j in combinations(range(3),2))) or (len(out)==2 and det(out+[x])):
            out.append(x)
    return out

def symmetric_dim(parts):
    matrix=[sym(x,y) for part in parts for x,y in combinations_with_replacement(part,2)]
    # This version is only for the small rational cases.  Fraction-free
    # integer elimination, not a rank over a finite field.
    p={}
    for row in matrix:
        u=list(row)
        for i in range(6):
            if not u[i]:
                continue
            if i not in p:
                p[i]=u
                break
            u=[p[i][i]*v-u[i]*w for v,w in zip(u,p[i])]
    return len(p)

def orbit_bounds(F):
    """Fixed rank, joint strain rank, and BST bound for a set of bars."""
    adj=defaultdict(list)
    for a,b,h in F:
        adj[a].append((b,h))
        adj[b].append((a,diff(O,h)))
    seen={}
    parts=[]
    r=0
    for s in adj:
        if s in seen:continue
        q=[s]
        seen[s]=O
        dirs=[]
        for v in q:
            for u,h in adj[v]:
                t=add(seen[v],h)
                if u in seen:
                    dirs.append(diff(t,seen[u]))
                else:
                    seen[u]=t
                    q.append(u)
        G=compress_dirs(dirs)
        r+=6*(len(q)-1)+(0,2,3,3)[len(G)]
        parts.append(G)
    s=len(compress_dirs([v for G in parts for v in G]))
    return r,r+symmetric_dim(parts),r+s*(s+1)//2

def all_bar_deficits():
    E=plane_bars()
    maxima=[0]*3
    for k in range(1,len(E)+1):
        for F in combinations(E,k):
            d=orbit_bounds(F)
            maxima=[max(old,k-u) for old,u in zip(maxima,d)]
    return tuple(maxima)

def pair_wedge(x,y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i,j in combinations(range(4),2))

def exterior_rows(l,free,tries=32):
    """Span of the reciprocal wrench k-vectors for fixed or free endpoints.

    H is the list of axis bivectors in homogeneous coordinates.
    Complements of maximal minors give a volume form of Ann(H).
    Contract that form with every coordinate (c-k)-vector.
    """
    n=l+1
    c=6-n
    basis=range(6)
    subsets=list(combinations(basis,n))
    pattern={k:[] for k in range(1,c+1)}
    for k in pattern:
        for I in combinations(basis,c-k):
            cols={}
            for j,J in enumerate(combinations(basis,k)):
                if set(I)&set(J):continue
                K=tuple(t for t in basis if t not in I and t not in J)
                order=K+I+J
                sign=(-1)**sum(order[a]>order[b] for a,b in combinations(basis,2))
                cols[j]=(K,sign)
            pattern[k].append(cols)
    rng=Random(28002+l)
    out={k:[] for k in pattern}
    for _ in range(tries):
        pts=[tuple(rng.randint(-7,7) for j in range(3))+(1,) for i in range(l+2)]
        if not free:
            pts[0],pts[-1]=(0,0,0,1),(1,0,0,1)
        H=[pair_wedge(x,y) for x,y in zip(pts,pts[1:])]
        minors={K:det([[r[j] for j in K] for r in H]) for K in subsets}
        for k in pattern:
            for cols in pattern[k]:
                out[k].append({j:s*minors[I] for j,(I,s) in cols.items()})
    return {k:rank(rows) for k,rows in out.items()}

def null_tests():
    for g,E in (small_pair(),exchange50(),molecular_pair(CONE),molecular_pair(BASIS)):
        verify_ge(g,E)
        print("N, rows, fixed, augmented, yz, cone",xyz_cert(g,E))
    n,old,new=same_sites50()
    print("Q50 on unchanged labels",xyz_cert(10,None,atom_map=(n,new)))
    print("deficits in two-body example",all_bar_deficits())
    for l in range(1,5):
        print("Se",l,"fixed ports",exterior_rows(l,False),
              "both ports free",exterior_rows(l,True))

if __name__=="__main__":
    null_tests()
