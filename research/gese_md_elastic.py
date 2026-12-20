"""Rank and load certificates for an archived GeSe4 RMC cell and Ge-Se MD.

Only actual archived positions are used. Units are microangstroms for the
Antipas centres, milliangstroms for the Materials Cloud trajectories.
See GESE_MD_ELASTIC.md for provenance, assumptions and the upper-bound proof.
"""
import argparse
from collections import Counter, defaultdict
from csv import DictReader, DictWriter
from hashlib import sha256
from itertools import combinations
from math import sqrt
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

DATA = Path(__file__).resolve().parent / "data" / "gese_md_elastic"
CENTRES = DATA / "antipas_ge_se4.csv"
HASH = "7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08"
WPD = "083e73571c1f6c2954031d89a118b56414295f2ad090bb44fb3f6623e5d16abf"
REPORTED = (45042000, 45016000, 45028000)
IMAGE_MODE = (45042210, 45016220, 45028420)
P = 1000000007


def source(path):
    """Read the text only, never run commands embedded in the old report."""
    block = Path(path).read_bytes()
    assert sha256(block).hexdigest() == WPD
    text = block.decode('ascii').replace('\r\n', '\n')
    assert 'Simulation box lengths (A): 45.042, 45.016, 45.028' in text
    assert 'Cluster data (up to 4.740 A, interatomic distance)' in text
    pat = (r'^(\d+) (Ge|Se) \(r = ([.\d]+)\)\n \n(\d+)\n \n'
           r'((?:(?:Ge|Se) [-.\d]+ [-.\d]+ [-.\d]+\n)+)')
    lines = ['id,species,x,y,z']
    all_xyz, owner = [], []
    for m in re.finditer(pat, text, re.M):
        i = int(m[1])
        assert i == len(lines)
        cluster = []
        for row in m[5].splitlines():
            symbol, *strs = row.split()
            assert all(len(s.split('.')[1]) == 6 for s in strs)
            cluster.append((symbol, *(int(s.replace('.', '')) for s in strs)))
        assert len(cluster) == int(m[4])
        centre = cluster[0]
        assert centre[0] == m[2]
        r = sqrt(sum(a*a for a in centre[1:])) / 1e6
        assert abs(r-float(m[3])) < .00051
        lines.append(','.join(map(str, (i, *centre))))
        all_xyz.extend(cluster)
        owner.extend([i-1] * len(cluster))
    csv = ('\n'.join(lines)+'\n').encode('ascii')
    assert sha256(csv).hexdigest() == HASH and csv == CENTRES.read_bytes()
    assert len(all_xyz) == 45812
    x, ge = centres()
    y = np.array([a[1:] for a in all_xyz], dtype=np.int64)
    box = np.array(REPORTED, dtype=np.int64)
    t = cKDTree(x % box, boxsize=box)
    dis, idx = t.query(y % box, k=2)
    assert dis[:, 0].max() < 520 and dis[:, 1].min() > 2_000_000
    idx = idx[:, 0]
    assert np.array_equal(ge[idx], [a[0] == 'Ge' for a in all_xyz])
    assert np.array_equal(np.bincount(idx), np.bincount(owner))
    offsets = np.abs(y-x[idx])
    for axis in range(3):
        hist = Counter(int(v) for v in offsets[:, axis] if v)
        assert hist.most_common(1)[0][0] == IMAGE_MODE[axis]
        print('axis', axis, 'nonzero absolute offsets', dict(hist))
    archived = set(zip(owner, map(int, idx)))
    assert len(archived) == 45812
    print('3000 centres, 45812 species and periodic-image matches')
    for box in (REPORTED, IMAGE_MODE):
        q = PairTable(x, box, 4_740_000)
        actual = {(i, i) for i in range(len(x))}
        for i,j in q.ij:
            actual.update([(i,j),(j,i)])
        print(box, 'shell missing, extra', len(archived-actual), len(actual-archived))


def centres():
    assert sha256(CENTRES.read_bytes()).hexdigest() == HASH
    with CENTRES.open() as inp:
        rows = list(DictReader(inp))
    assert [int(a['id']) for a in rows] == list(range(1,3001))
    assert [a['species'] for a in rows] == ['Ge']*600+['Se']*2400
    x = np.array([[int(a[k]) for k in 'xyz'] for a in rows],dtype=np.int64)
    return x, np.arange(3000)<600


def delta(x, box, pairs):
    d = x[pairs[:,1]] - x[pairs[:,0]]
    return d - (2*d+box)//(2*box)*box


class PairTable:
    """The query finds candidates only. All inclusions use integer squares."""
    def __init__(self,x,box,limit):
        self.box = box = np.array(box,dtype=np.int64)
        self.x = x = x % box
        assert 4*limit < min(box)
        e = cKDTree(x,boxsize=box).query_pairs(limit+1,output_type='ndarray')
        r2 = (delta(x,box,e)**2).sum(axis=1)
        order = np.lexsort((e[:,1],e[:,0],r2))
        order = order[r2[order] <= limit**2]
        self.ds = r2[order]
        self.ij = e[order]
        self.limit = limit

    def count(self,cutoff):
        assert cutoff <= self.limit
        return int(np.searchsorted(self.ds,cutoff**2,side='right'))

    def graph(self,m,mask):
        assert 0 < m < len(self.ds) and self.ds[m-1] < self.ds[m]
        stars = [[] for _ in range(len(self.x))]
        for i,j in self.ij[:m].tolist():
            stars[i].append(j)
            stars[j].append(i)
        angles = [pair for i,nbr in enumerate(stars) if mask[i]
                  for pair in combinations(nbr,2)]
        bars = np.vstack((self.ij[:m],np.array(angles,dtype=int).reshape(-1,2)))
        # 4 * cutoff < shortest box. Hence the nearest endpoint image of a
        # two-edge path is exactly its lifted displacement in the angle row.
        d = delta(self.x,self.box,bars)
        assert ((d*d).sum(1)>0).all()
        return stars,bars,d


def small_rank(M):
    """Prime-field rank of the restricted six strain columns."""
    rows = [[int(v)%P for v in a] for a in M]
    r = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(r,len(rows)) if rows[i][j]),None)
        if i is None:continue
        rows[r],rows[i] = rows[i],rows[r]
        y = pow(rows[r][j],-1,P)
        for i in range(r+1,len(rows)):
            f = rows[i][j]*y%P
            rows[i] = [(a-f*b)%P for a,b in zip(rows[i],rows[r])]
        r+=1
    return r


def lower(exe,n,bars,d):
    """Sparse modular pivots, residual strain rows and two trial motions."""
    a = coo_matrix((np.ones(len(bars)),bars.T),shape=(n,n))
    # This floating operation only reorders columns.
    lap = (a+a.T+eye(n)*500).tocsc()
    perm = splu(lap,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0).perm_c
    assert np.array_equal(np.sort(perm),np.arange(n))
    text = f'{n} {len(bars)}\n'+'\n'.join(
        '%d %d %d %d %d'%tuple(row) for row in np.hstack((perm[bars],d)))
    data = subprocess.run([str(exe)],input=text.encode(),stdout=subprocess.PIPE,
                          check=True).stdout.splitlines()
    r,ra = map(int,data[0].split())
    pivot = np.fromstring(data[1],sep=' ',dtype=np.int64)
    pivot = 3*np.argsort(perm)[pivot//3]+pivot%3
    H = np.fromstring(data[2],sep=' ',dtype=np.int64).reshape(6,6)
    assert len(pivot)==r and small_rank(H)==ra-r
    motions=[]
    for line in data[3:]:
        z = np.fromstring(line,sep=' ',dtype=np.int64)
        v = 2*z[:-6].reshape(-1,3)[perm]%P
        a,b,c,h,j,k = z[-6:]
        E = np.array([[2*a,h,k],[h,2*b,j],[k,j,2*c]],dtype=np.int64)%P
        dv = (v[bars[:,1]]-v[bars[:,0]]+d@E)%P
        assert ((d*dv).sum(axis=1)%P==0).all()
        motions.append((v,E))
    return r,ra,H,motions,pivot


def cross(a,b):
    return tuple(int(a[i-2])*int(b[i-1])-int(a[i-1])*int(b[i-2]) for i in range(3))


def dimension(vectors):
    """Exact rank over the rationals of any set of three-vectors."""
    a = orth = None
    for w in vectors:
        if not any(w):continue
        if a is None:a=w
        elif orth is None:
            c=cross(a,w)
            if any(c):orth=c
        elif sum(int(x)*int(y) for x,y in zip(orth,w)):return 3
    return 2 if orth is not None else int(a is not None)


def spin(i,u,x,box,v,E):
    """Find a useful colour for grouping stars. Proof does not trust colours."""
    def arm(j):
        a=x[j]-x[i]
        return a-(2*a+box)//(2*box)*box
    def cp(a,b):
        return np.array(cross(a,b),dtype=np.int64)%P
    a,b=arm(u[0]),arm(u[1])
    c=cp(a,b)
    assert c.any() and int(a@a)%P
    y=(v[u[0]]-v[i]+E@a)%P
    w=(v[u[1]]-v[i]+E@b)%P
    z=cp(a,y)*pow(int(a@a),-1,P)%P
    j=int(np.argmax(c))
    z=(z+a*((int(w[j]-cp(z,b)[j])*pow(int(c[j]),-1,P))%P))%P
    assert ((cp(z,b)-w)%P==0).all() and ((cp(z,a)-y)%P==0).all()
    return tuple(z)


def partition(x,box,stars,mask,motion):
    """Merge touching stars of equal colour into groups of constraints."""
    owners={}
    parent={}
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for i,u in enumerate(stars):
        if not mask[i] or len(u)<2:continue
        parent[i]=i
        omega=spin(i,u,x,box,*motion)
        for t in [i]+u:
            other=owners.setdefault((t,omega),i)
            parent[root(i)]=root(other)
    groups=defaultdict(list)
    for i in parent:groups[root(i)].append(i)
    return list(groups.values())


def independence(edges,x,box):
    """Peel vertices whose incident rows are locally independent."""
    if not edges:return
    nbr=defaultdict(set)
    for i,j in edges:
        nbr[i].add(j)
        nbr[j].add(i)
    q=list(nbr)
    for i in q:
        t=nbr[i]
        if not t or len(t)>3:continue
        ds=[x[j]-x[i] for j in t]
        if dimension(d-(2*d+box)//(2*box)*box for d in ds)!=len(t):continue
        for j in t:
            nbr[j].remove(i)
            if len(nbr[j])<=3:q.append(j)
        t.clear()
    assert not any(nbr.values()),'unproved independence of shared bars'


def winding(edges,x,box):
    nbr=defaultdict(list)
    for i,j in edges:
        g=-((2*(x[j]-x[i])+box)//(2*box))
        nbr[i].append((j,g))
        nbr[j].append((i,-g))
    start=next(iter(nbr))
    offset={start:np.zeros(3,dtype=np.int64)}
    q=[start]
    turns=[]
    for i in q:
        for j,g in nbr[i]:
            s=offset[i]+g
            if j in offset:turns.append(s-offset[j])
            else:
                offset[j]=s
                q.append(j)
    assert len(offset)==len(nbr)
    axes=tuple(any(v[k] for v in turns) for k in range(3))
    return len(nbr),dimension(turns),axes


def upper(x,box,stars,mask,motion):
    groups=partition(x,box,stars,mask,motion)
    memberships=[set() for _ in stars]
    edges=[set() for _ in groups]
    for a,centres_ in enumerate(groups):
        for i in centres_:
            memberships[i].add(a)
            for j in stars[i]:
                memberships[j].add(a)
                edges[a].add((min(i,j),max(i,j)))
    shared=[set() for _ in groups]
    left=0
    if mask.all():
        # Use actual crossing bonds only. Adding the nearest virtual bar
        # between remote slots may produce spurious extra winding labels.
        owner={i:a for a,subset in enumerate(groups) for i in subset}
        for i,u in enumerate(stars):
            for j in u:
                if i>=j:continue
                if i not in owner and j not in owner:left+=1
                if i in owner and j in owner and owner[i]!=owner[j]:
                    shared[owner[i]].add((i,j))
                    shared[owner[j]].add((i,j))
    else:
        for i,u in enumerate(stars):
            for j in u:
                if i<j:
                    owners=memberships[i]&memberships[j]
                    if not owners:left+=1
                    for a in owners:edges[a].add((i,j))
        common=defaultdict(list)
        for i,t in enumerate(memberships):
            for pair in combinations(sorted(t),2):common[pair].append(i)
        for (a,b),slots in common.items():
            for pair in combinations(slots,2):
                shared[a].add(pair)
                shared[b].add(pair)
    duplicates=sum(map(len,shared))-len(set().union(*shared))
    fixed=affine=left-duplicates
    xy=off=0
    for bars,t in zip(edges,shared):
        independence(t,x,box)
        n,h,axes=winding(bars|t,x,box)
        xy+=int(axes[0] and axes[1])
        off+=min(h*(h+1)//2,sum(axes)*(sum(axes)-1)//2)
        fixed+=3*n-6+(0,2,3,3)[h]
        affine+=3*n-6+3*h
    return fixed,affine,fixed+xy,fixed+off


def certificate(exe,pool,ge,m,angles='all'):
    ge=np.asarray(ge,dtype=bool)
    z=np.bincount(pool.ij[:m].ravel(),minlength=len(ge))
    mask={'ideal':z==2+2*ge,'Se2':ge|(z<=2),'Se3':ge|(z<=3),
          'Se4':ge|(z<=4),'Ge4':~ge|(z<=4),'Ge5':~ge|(z<=5),
          'all':np.ones(len(ge),bool),'none':np.zeros(len(ge),bool),
          'Ge':ge,'Se':~ge}[angles]
    stars,bars,d=pool.graph(m,mask)
    r,ra,H,motions,pivot=lower(exe,len(ge),bars,d)
    u,ua,ux,uo=upper(pool.x,pool.box,stars,mask,motions[0])
    ua=min(ua,u+6)
    if u!=r or ua!=ra:
        f,g,x0,o0=upper(pool.x,pool.box,stars,mask,motions[1])
        u,ua=min(u,f),min(ua,g,f+6)
        ux,uo=min(ux,x0),min(uo,o0)
    assert (u,ua)==(r,ra),('rank gap',m,angles,r,ra,u,ua)
    q=ra-r
    off=small_rank(H[:,3:])
    dev=small_rank(np.column_stack((H[:,:2]-H[:,[2]],H[:,3:])))
    xy=int(H[:,3].any())
    assert xy<=min(ux-r,q,1) and off<=min(q,uo-r,3) and dev<=min(q,5)
    assert (xy,off,dev)==(min(ux-r,q,1),min(q,uo-r,3),min(q,5)), (m,angles,xy,off,dev,ux-r,uo-r)
    z=np.array(list(map(len,stars)))
    tail,head=pool.ij[m-1]
    out=dict(n=len(ge),Ge=int(ge.sum()),angle=angles,m=m,
             last_sq=int(pool.ds[m-1]),next_sq=int(pool.ds[m]),
             last_a=int(tail+1),last_b=int(head+1),
             rows=len(bars),r=r,ra=ra,q=q,
             xy_lower=int(H[:,3].any()),off_lower=off,dev_lower=dev,
             zero_modes=3*len(ge)-3-r,stress=len(bars)-r,
             isolated=int((z==0).sum()),wrong=int((z!=2+2*ge).sum()))
    return out,pivot


def save(rows,path):
    writer=None
    with open(path,'w',newline='') as stream:
        for row in rows:
            if not writer:
                writer=DictWriter(stream,fieldnames=list(row),lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            stream.flush()


def rmc_rows(exe):
    x,ge=centres()
    for box,label in [(REPORTED,'header'),(IMAGE_MODE,'image')]:
        pool=PairTable(x,box,3_250_000)
        for cutoff in (2600000,2750000,2800000,2850000,2890000,2900000,3000000,3100000):
            m=pool.count(cutoff)
            row,_=certificate(exe,pool,ge,m)
            yield dict(box=label,cutoff=cutoff,**row)
        for m in range(3499,3519):
            row,_=certificate(exe,pool,ge,m)
            yield dict(box=label,cutoff=0,**row)
        for m in (3600,pool.count(2_900_000),pool.count(3_000_000)):
            for angle in ('all','none','Ge','Se','ideal','Se2','Se3','Se4','Ge4','Ge5'):
                if angle=='all' and m!=3600:continue
                row,_=certificate(exe,pool,ge,m,angle)
                yield dict(box=label,cutoff=0,**row)


def md_rows(exe,archive,first):
    from gese_evidence_atoms import frames
    for name,f,box,x,ge in frames(Path(archive)):
        if first and f!=1:continue
        pool=PairTable(x,box,3200)
        for cutoff in ([2900,3000,3100] if f==1 else [2900,3000]):
            m=pool.count(cutoff)
            print('MD',name,f,cutoff,flush=True,file=sys.stderr)
            options=['all','ideal','Se3','Ge4'] if f==1 and cutoff==3000 else ['all']
            for angle in options:
                row,_=certificate(exe,pool,ge.astype(bool),m,angle)
                yield dict(label='Ge'+name,frame=f,cutoff=cutoff,**row)


def steps(exe):
    """A minimal sequence of extra rows attaining each jump at the header box."""
    x,ge=centres()
    p=PairTable(x,REPORTED,3_250_000)
    # Each tuple gives one-based (outer, centre, outer) IDs in the archive.
    witnesses={3500: [(1124,304,1641)],
               3509: [(2552,39,1496),(39,1496,1820)],
               3518: [(1807,110,1331)]}
    for m,triples in witnesses.items():
        a,_=certificate(exe,p,ge,m-1)
        b,_=certificate(exe,p,ge,m)
        assert a['r']==b['r']
        nbr,bars,_=p.graph(m-1,np.ones(len(x),bool))
        i,j=p.ij[m-1]
        common=set(nbr[i]) & set(nbr[j])
        if m==3518:assert 2774-1 in common
        else:assert not common
        extra=[(i,j)]
        for k in range(len(triples)+1):
            if k:
                u,v,w=(t-1 for t in triples[k-1])
                assert set([i,j]) in ({u,v},{v,w})
                assert ({u,w}-{i,j}) <= set(nbr[v])
                extra.append((u,w))
            e=np.vstack((bars,extra))
            r,ra,H,_,_=lower(exe,len(x),e,delta(p.x,p.box,e))
            # Each row increases rank by at most one. The new bond is already
            # a bar of an old angle precisely in the third case.
            assert r==a['r'] and ra-r==a['q']+len(extra)-bool(common)
            assert int(H[:,3].any())==1
            if k==len(triples):assert ra==b['ra']
            yield dict(m=m,i=i+1,j=j+1,added_angles=k,r=r,ra=ra,q=ra-r,xy=1)



def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wpd',type=Path,help='inspect extracted GeSe4.wpd')
    parser.add_argument('--md',type=Path,help='Materials Cloud traj.zip')
    parser.add_argument('--first',action='store_true',help='only initial archived MD frames')
    parser.add_argument('--steps',action='store_true',help='check the individual added rows')
    parser.add_argument('--solver',type=Path,help='compiled gese_md_rank.cpp')
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    if args.wpd:source(args.wpd)
    if args.solver:
        assert args.out
        exe=args.solver.resolve()
        if args.steps:save(steps(exe),args.out)
        else:save(md_rows(exe,args.md,args.first) if args.md else rmc_rows(exe),args.out)
    if not (args.wpd or args.solver):parser.print_help()


if __name__=='__main__':main()
