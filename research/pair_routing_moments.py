"""Support test in the physical lift, retaining all labeled neighboring cells."""
from collections import defaultdict,deque
from itertools import combinations,product
from fractions import Fraction as F
if __package__:
    from . import pair_routing as pr
else:
    import pair_routing as pr

def support(f,N):
    co=pr.cs.co
    live=set(range(250))|{i for path in f.composition(N)for i in path}
    alt={}
    mutable={}
    for k in range(12):
        w,a,b,u,v,s,t=co.gateslots(k)
        alt[s]=u
        alt[t]=v
        mutable.update({w:k,u:k,v:k})
    adj=defaultdict(set)
    for (i,j),g in f.bonds.items():
        a=alt.get(i,i)
        b=alt.get(j,j)
        if a in live and b in live:
            adj[a].add((b,g))
            adj[b].add((a,co.neg(g)))
    assert set(adj)==live
    graph=defaultdict(set)
    rows=defaultdict(set)
    for v,arms in adj.items():
        for x,y in combinations(arms,2):
            t=(x,y,(v,co.Z))
            tags={(mutable[i],g)for i,g in t if i in mutable}
            assert len(tags)<=1
            if tags:
                tag,g=next(iter(tags))
                rows[tag].add(frozenset((i,co.sub(h,g))for i,h in t))
            for i,g in t:
                for j,h in t:
                    graph[i].add((j,co.sub(h,g)))
    assert all(len(s)>=2 for s in adj.values())
    return graph,rows


def lengths(N,reverse=True,changed=None):
    """Lower bounds for products with a distinguishing triple of letters.

    Distances in the union graph are truncated at six. A row can join any
    two atoms in its support in a single matrix factor. The preceding/next
    gaps need at least the set-to-set graph distances used below.
    """
    co=pr.cs.co
    graph,rows=support(pr.cs.geometry(),N)
    cap=6
    def shift(k):
        return co.neg(co.AXES[k//4]) if reverse else co.Z
    def move(i,g,h):
        return i,(g[0]+h[0],g[1]+h[1],g[2]+h[2])
    R={k:[[move(i,g,shift(k))for i,g in sorted(S)]for S in sorted(T,key=sorted)]
       for k,T in rows.items()}
    def dist(S):
        d={v:0 for v in S}
        queue=deque(S)
        while queue:
            i,g=queue.popleft()
            r=d[(i,g)]+1
            if r>=cap:
                continue
            for j,h in graph[i]:
                v=move(j,g,h)
                if v not in d:
                    d[v]=r
                    queue.append(v)
        return d
    tables={}
    for i,T in R.items():
        d=[dist(S)for S in T]
        for j,U in R.items():
            if i==j:
                continue
            tables[i,j]=[[min(t.get(v,cap)for v in u)for u in U] for t in d]
    def interior(i,j,k):
        return min(min(r)+min(s)for r,s in zip(tables[j,i],tables[j,k]))
    ans={}
    for i,j,k in combinations(range(12),3):
        w=tuple(int(t in (i,j,k))for t in range(12))
        a,b=pr.grade3(w)
        if (a==b if changed is None else (i,j,k) not in changed):
            continue
        X,Y,Z=tables[i,j],tables[j,k],tables[i,k]
        cyc=3+min(r+min(x+y for x,y in zip(Y[q],Z[p]))
                  for p,row in enumerate(X)for q,r in enumerate(row))
        walk=3+min(interior(i,j,k),interior(j,i,k),interior(i,k,j))
        ans[i,j,k]=walk,cyc
    return ans


def radius2(x,y,z):
    co=pr.cs.co
    a,b,c=sorted(co.norm2(co.sub(u,v))for u,v in ((x,y),(x,z),(y,z)))
    if c>=a+b:
        return F(c,4)
    return F(a*b*c,2*(a*b+a*c+b*c)-a*a-b*b-c*c)


def visible_list(ge_only=False,changed=None):
    """All minimum enclosing radii squared for potentially changed triples."""
    co=pr.cs.co
    f=pr.cs.geometry()
    def positions(i):
        w,l,r,u,v,s,t=co.gateslots(i)
        ids=(w,) if ge_only else (w,u,v,s,t)
        return [(x,f.at(x,co.neg(co.AXES[i//4])))for x in ids]
    minima=[]
    for T in combinations(range(12),3):
        w=tuple(int(i in T)for i in range(12))
        a,b=pr.grade3(w)
        if (a==b if changed is None else T not in changed):
            continue
        for v in product(*(positions(i)for i in T)):
            labels,x=zip(*v)
            minima.append((radius2(*x),T,labels))
    return sorted(minima)


def visible(ge_only=False):
    return visible_list(ge_only)[0][:2]


TARGET=(7822000,11485000,12383000)
WINDOWS={(5,6,7):TARGET,(0,2,3):(9566000,12888000,14841000),
         (8,10,11):(10071000,15790000,16951000),
         (9,10,11):(10071000,13929000,14257000)}


def ge_positions():
    co=pr.cs.co
    f=pr.cs.geometry()
    fixed=[f.at(i)for i in range(76)]
    mobile=[f.at(co.gateslots(k)[0],co.neg(co.AXES[k//4]))for k in range(12)]
    return f.side,fixed+mobile


def triangle_shapes(delta=66000,target=TARGET):
    """All lifted Ge-eligible triangles in the sorted side-length windows.

    Choose first vertex by lexicographic (cell, slot), translate its cell
    to zero, and bound each remaining shift by the largest allowed side.
    Distances and inclusive tests are exact integers in units of 1e-6 A.
    No minimum-image wrapping, even for edges longer than half the box.
    """
    co=pr.cs.co
    side,pos=ge_positions()
    intervals=[((t-delta)**2,(t+delta)**2)for t in target]
    R=max(target)+delta
    def inside(d):
        return any(a<=d<=b for a,b in intervals)
    found=[]
    for i,x in enumerate(pos):
        near=[]
        for j,y in enumerate(pos):
            lifts=[range(-((R+b-a)//side),(R+a-b)//side+1) for a,b in zip(x,y)]
            for g in product(*lifts):
                if (g,j)<=(co.Z,i):
                    continue
                p=tuple(a+s*side for a,s in zip(y,g))
                r=co.norm2(co.sub(p,x))
                if inside(r):
                    near.append(((g,j),p,r))
        for (a,p,r),(b,q,s) in combinations(near,2):
            d=tuple(sorted((r,s,co.norm2(co.sub(p,q)))))
            if all(lo<=t<=hi for t,(lo,hi)in zip(d,intervals)):
                found.append((tuple(sorted(((co.Z,i),a,b))),d))
    return found


def diameters():
    """Squared largest side and change in K=3 probability for all exceptions."""
    co=pr.cs.co
    _,pos=ge_positions()
    ans=[]
    for T in combinations(range(12),3):
        h,s=pr.grade3(tuple(int(i in T)for i in range(12)))
        if h!=s:
            d=max(co.norm2(co.sub(pos[76+i],pos[76+j]))for i,j in combinations(T,2))
            ans.append((d,T,F(s-h,96000)))
    return sorted(ans)


def sample95(den):
    """Smallest n at which (1-1/den)^n < 0.05, rational test."""
    n=0
    x,y=20,1
    while x>=y:
        x*=den-1
        y*=den
        n+=1
    return n


if __name__=='__main__':
    print('Ge triples near target',triangle_shapes())
    for T,C in WINDOWS.items():
        print(T,triangle_shapes(64000,C))
    print('shortest changed Ge triples',diameters()[:2])
    print('95% detection cells',sample95(60),sample95(375),sample95(15),sample95(F(375,4)))
    for ge in (False,True):
        for d,t,labels in visible_list(ge)[:2]:
            print('Ge only' if ge else 'all',t,labels,d,float(d)**.5/10**6)
    for N in (388,395):
        for reverse in (False,True):
            d=lengths(N,reverse)
            print(N,'negative directions' if reverse else 'positive directions',
                  len(d),'minimum length (open,closed)',tuple(map(min,zip(*d.values()))))
