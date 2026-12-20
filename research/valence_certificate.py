"""Integer certificates for valence incompatibility of the GeSe4 RMC cell.

The two proof objects are (i) vertex deletion sets for an ordinary matching
upper bound and (ii) feasible full bond lists. The independent checks below
do not use any optimization library or trust the search's optimality claims.
"""
from base64 import b64decode
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, sqrt, isqrt
from pathlib import Path
import zlib

DATA = Path(__file__).resolve().parent/"data"/"gese_md_elastic"
SOURCE = DATA/"antipas_ge_se4.csv"
SHA = "7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08"
BOXES = ((45042000,45016000,45028000),(45042210,45016220,45028420))
CAP = (4,)*600+(2,)*2400
T = sum(CAP)
M = T//2
N = len(CAP)
U = 10**6
FORCE = (911,1693,2561)  # 0-based, a Se triangle
BEST = (3675,3679,3681)
OPT = 1613


@lru_cache(None)
def centres():
    assert sha256(SOURCE.read_bytes()).hexdigest() == SHA
    rows = []
    with SOURCE.open() as f:
        for i,r in enumerate(csv.DictReader(f)):
            assert int(r["id"])==i+1 and r["species"]==("Ge" if i<600 else "Se")
            rows.append(tuple(int(r[x]) for x in "xyz"))
    assert len(rows)==N
    return tuple(rows)


def length_gain(i,j,box):
    """Unique minimum image here. Return squared length in micro-Angstroms."""
    v = tuple(y-x for x,y in zip(centres()[i],centres()[j]))
    g = tuple(-((2*q+b)//(2*b)) for q,b in zip(v,box))
    return sum((q+t*b)**2 for q,t,b in zip(v,g,box)),g


@lru_cache(None)
def candidates(index=0, forbidden=False, cutoff=4_150_000):
    """Exact integer cell list with bucket widths at least cutoff."""
    box = BOXES[index]
    cells = tuple(b//cutoff for b in box)
    assert min(cells)>=3
    parts = defaultdict(list)
    pairs=[]
    offsets = list(product((-1,0,1),repeat=3))
    for j,p in enumerate(centres()):
        z = tuple(((x%b)*t)//b for x,b,t in zip(p,box,cells))
        if j>=600 or forbidden:
            for d in offsets:
                y = tuple((r+w)%t for r,w,t in zip(z,d,cells))
                for i in parts.get(y,()):
                    r,_ = length_gain(i,j,box)
                    if r<=cutoff**2:
                        pairs.append((r,i,j))
        parts[z].append(j)
    return tuple(sorted(pairs))


def decode(s):
    """A zlib-compressed bit vector with the least significant bit first."""
    raw = zlib.decompress(b64decode(s,validate=True))
    return [8*j+k for j,x in enumerate(raw) for k in range(8) if x & (1<<k)]


def barrier_limit(pairs,deleted,cap=CAP):
    """Return upper bound on number of simultaneously usable pairs."""
    start=[0]
    for d in cap:
        start.append(start[-1]+d)
    t=start[-1]
    n=t+2*len(pairs)
    assert all(0<=i<n for i in deleted)
    delete=set(deleted)
    assert len(delete)==len(deleted)
    parent=list(range(n))
    def find(u):
        while u!=parent[u]:
            parent[u]=parent[parent[u]]
            u=parent[u]
        return u
    def join(u,v):
        if u not in delete and v not in delete:
            parent[find(u)]=find(v)
    for h,(_,i,j) in enumerate(pairs):
        a=t+2*h
        join(a,a+1)
        for v in range(start[i],start[i+1]):
            join(v,a)
        for v in range(start[j],start[j+1]):
            join(v,a+1)
    components=Counter(find(i) for i in range(n) if i not in delete)
    odd=sum(nv%2 for nv in components.values())
    assert (odd-len(delete)-n)%2==0
    ub=(t+len(delete)-odd)//2
    return ub,len(delete),odd


def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def connected_cover(graph):
    """Spanning tree labels and index of the cycle subgroup of Z^3."""
    pot={0:(0,0,0)}
    todo=[0]
    cycles=set()
    for i in todo:
        for j,d in graph[i]:
            y=tuple(a+b for a,b in zip(pot[i],d))
            if j not in pot:
                pot[j]=y
                todo.append(j)
            elif pot[j]!=y:
                cycles.add(tuple(a-b for a,b in zip(y,pot[j])))
    if len(pot)!=N:
        return False
    index=0
    for a,b,c in combinations(sorted(cycles),3):
        index=gcd(index,det(a,b,c))
        if index==1:
            return True
    return False


def check_edges(E,index,k=None,require_connected=True):
    """An incidence, contact, and connectivity check independent of search."""
    assert len(E)==M and len(set(E))==M
    graph=[[] for _ in range(N)]
    distances=[]
    for i,j in E:
        assert 0<=i<j<N and j>=600
        r,d=length_gain(i,j,BOXES[index])
        graph[i].append((j,d))
        graph[j].append((i,tuple(-x for x in d)))
        distances.append(r)
    assert tuple(map(len,graph))==CAP
    assert max(distances) <= (6*U)**2
    if require_connected:
        assert connected_cover(graph)
    if k is None:
        return max(distances)
    H={(i,j) for _,i,j in candidates(index)[:k]}
    return len(set(E)&H),len(set(E)^H),max(distances)


def full_list(record):
    """The recorded pairs are stored as compressed pairs of 16-bit IDs."""
    b=zlib.decompress(b64decode(record,validate=True))
    assert len(b)==4*M
    return [(int.from_bytes(b[j:j+2],'little'),int.from_bytes(b[j+2:j+4],'little'))
            for j in range(0,len(b),4)]


def lower_profile(n, bounds):
    """Max of integer 1-Lipschitz cones. No interpolation assumptions."""
    gap=[abs(m-M) for m in range(n+1)]
    for j,b in bounds.items():
        if j<=n:
            gap[j]=max(gap[j], M+j-2*b)
    for j in range(1,n+1):
        gap[j]=max(gap[j],gap[j-1]-1)
    for j in range(n-1,-1,-1):
        gap[j]=max(gap[j],gap[j+1]-1)
    return gap


def read(index):
    obj=json.loads((DATA/("valence_%d.json"%index)).read_text())
    assert tuple(obj["box"])==BOXES[index] and obj["sha256"]==SHA
    return obj


@lru_cache(None)
def check(index=0):
    obj=read(index)
    ps=candidates(index)
    first_gg=next(r for r,i,j in candidates(index,True) if j<600)
    last=5300
    assert ps[max(BEST)][0] < first_gg and len(ps)>last
    assert all(a[0]<b[0] for a,b in zip(ps,ps[1:]))
    barriers={int(k):barrier_limit(ps[:int(k)],decode(v))
              for k,v in obj['deletions'].items()}
    gap=lower_profile(last,{k:r[0] for k,r in barriers.items()})
    assert min(gap)==OPT and last-M>OPT
    assert tuple(j for j,l in enumerate(gap) if l==OPT)==BEST
    best=[]
    for k in BEST:
        E=full_list(obj['graphs'][str(k)])
        keep,dist,maxsq=check_edges(E,index,k)
        assert dist==OPT
        best.append((k,keep,ps[k-1][0],ps[k][0],maxsq))
    k=sum(r<=2750000**2 for r,i,j in ps)
    assert k==3042 and barriers[k][0]==2424
    assert check_edges(full_list(obj['graphs']['any']),index,k,False)[:2]==(2424,1794)
    stronger=[]
    omitted=sorted(t for t,(_,i,j) in enumerate(ps[:k])
                   if i in FORCE and j in FORCE)
    assert len(omitted)==3
    for t in omitted:
        b=barrier_limit(ps[:t]+ps[t+1:k],decode(obj['triangle'][str(t)]))
        assert b[0]==2423
        stronger.append((t,b))
    assert check_edges(full_list(obj['graphs']['connected']),index,k)[:2]==(2423,1796)
    # Fourth closest Se of Ge number 203 gives the full lower bound.
    bottleneck=[(r,j) for r,i,j in ps if i==202][3]
    assert bottleneck==(16597140870957,2353)
    maxsq=check_edges(full_list(obj['graphs']['tight']),index)
    assert maxsq==bottleneck[0]
    return best,barriers,tuple(stronger),maxsq


@lru_cache(None)
def deformation(index,cutoff=2750000):
    """Necessary displacements if every selected bond must be <= cutoff."""
    ps=candidates(index)
    _,barriers,_,bottleneck=check(index)
    closest=[[] for _ in CAP]
    for ds,i,j in ps:
        closest[i].append(ds)
        closest[j].append(ds)
    first=min((a[d],i) for i,(a,d) in enumerate(zip(closest,CAP)) if len(a)>d)
    profile=lower_profile(len(ps),{k:v[0] for k,v in barriers.items()})
    keep=[(j+M-ell)//2 for j,ell in enumerate(profile)]
    assert keep[0]==0 and keep[-1]==M
    assert all(b-a in (0,1) for a,b in zip(keep,keep[1:]))
    ranks=[ps[j-1][0] for j in range(1,len(ps)+1) if keep[j]>keep[j-1]]
    ranks[-1]=max(ranks[-1],bottleneck)
    # Sum of squares in micro-Angstroms, lower rounded.
    cost=sum(max(0,isqrt(ds)-cutoff)**2 for ds in ranks)
    rms=isqrt(cost//(6*N))
    # Number of vertices whose displacement exceeds the indicated value.
    counts={}
    for delta in (0,50000,100000,200000,250000,300000,400000,500000):
        j=sum(r<=(cutoff+2*delta)**2 for r,_,_ in ps)
        missing=M-keep[j]
        counts[delta]=(missing+3)//4
    return first,bottleneck,cost,rms,counts


@lru_cache(None)
def displacement_dual(index,cutoff):
    """Integer dual bound with no relaxation gap assumption.

    All values in this computation use 1/12 of a squared micro-Angstrom.
    Slots i,j have maximum total valence 6 because Ge-Ge edges are absent.
    """
    price=read(index)["prices"][str(cutoff)]
    assert len(price)==N and all(type(u)==int for u in price)
    p=[1200*y for y in price]
    radius=4800000
    assert 2*max(p)<=2*(radius-cutoff)**2
    value=sum(b*y for b,y in zip(CAP,p))
    for ds,i,j in candidates(index,False,radius):
        unit=12//(CAP[i]+CAP[j])
        w=unit*max(0,isqrt(ds)-cutoff)**2
        value-=max(0,p[i]+p[j]-w)
    assert value>0
    return value,isqrt(value//(12*N))


def report(index):
    best,barriers,forced,R=check(index)
    print("box",BOXES[index],"minimum bottleneck",sqrt(R)/U)
    print("2.75 upper, deleted, odd",barriers[3042])
    print("remove one side of the triangle",forced)
    print("prefix kept first last complete-max")
    for j,keep,lo,hi,r in best:
        print(j,keep,*(format(sqrt(z)/U,'.10f') for z in (lo,hi,r)))
    print("deletion sets",len(barriers))
    for c in (2430000,2750000):
        print("cutoff",c,"first excess, bottleneck, cost, rms lower, counts",deformation(index,c))
        print("vertex dual in 1/12 squared micro-A and RMS in micro-A",displacement_dual(index,c))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without -O to verify all assertions")
    for index in range(2):
        report(index)
