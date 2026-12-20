"""Exact equal-length realization of the 64 contact graphs at the movement bound.

Run without -O.  The real certificate uses python-flint ball arithmetic.
--full additionally checks the simultaneous specialization of the minors.
No fitted floating point coordinates are used as exact bond constraints.
"""
from collections import Counter,defaultdict
from dataclasses import dataclass
from functools import lru_cache,cached_property
from itertools import combinations,product
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import argparse
import json
import random
import subprocess
import tempfile

if __package__:
    from . import exchange_cube as ex
else:
    import exchange_cube as ex
v=ex.v
BOX=v.BOXES[0]
R=F(235,100)
S=F(237,100)
D=F(297,100)
L2=2*R**2+D**2
ALPHA=(D**2-R**2)/L2
H2=(D**2-ALPHA**2*L2)/4
# Two disjoint four-cycles in the two-state test, eight in the six-bit test.
# In each cycle choose the opposite vertices i,k as the sparse support.
SMALL=(960,1868,896,1480,1063,2481,1072,2159,
       1360,1913,1532,2086,704,2889,925,1924)
PAIR=(1126,1513,603,1763)
P=1000000007
RECORD=v.DATA/'ideal_responses.json'


def adj(E):
    a=[[] for _ in range(v.N)]
    for i,j in E:a[i].append(j);a[j].append(i)
    return a

@dataclass(frozen=True)
class Family:
    pair:bool=False
    wide:bool=False

    @property
    def names(self):
        return ('pair0','pair6') if self.pair else tuple(ex.NAMES)

    @property
    def key(self):
        return ('pair' if self.pair else 'cube')+('_wide' if self.wide else '')

    @property
    def path(self):
        return v.DATA/('ideal_'+self.key+'.json')

    @property
    def groups(self):
        return ((90,38),) if self.pair else ex.GROUPS

    @cached_property
    def templates(self):
        nbr=adj(ex.bonds(self.names[0]))
        out=[]
        for bit,group in enumerate(self.groups):
            for n in group:
                old,new=ex.MOVES[n]
                group4={i for e in old for i in e}
                i,k=sorted(group4&set(PAIR if self.pair else SMALL))
                j,=group4&set(nbr[i])
                l,=group4&set(nbr[k])
                u,=set(nbr[i])-{j}
                w,=set(nbr[k])-{l}
                g,=set(nbr[j])-{i}
                h,=set(nbr[l])-{k}
                assert group4=={i,k,j,l}
                assert all(tuple(sorted(e)) in old|new for e in
                           [(i,j),(k,l),(i,l),(k,j)])
                out.append((bit,j,l,i,k,u,w,g,h))
        assert len({i for bit,*a in out for i in a})==8*len(out)
        return tuple(out)

    @cached_property
    def alt(self):
        moved=[]
        for _,j,l,i,k,*etc in self.templates:moved.extend((j,l,i,k) if self.wide else (i,k))
        return {i:v.N+j for j,i in enumerate(moved)}

    @cached_property
    def ident(self):return tuple(range(v.N))+tuple(self.alt)

    def slots(self,code):
        z=list(range(v.N))
        for bit,j,l,i,k,u,w,g,h in self.templates:
            active=(code=='pair6') if self.pair else (code[bit]=='1')
            if active:
                for p in ((j,l,i,k) if self.wide else (i,k)):z[p]=self.alt[p]
        return tuple(z)

    @lru_cache(None)
    def shift(self,i,j):
        g=v.length_gain(self.ident[i],self.ident[j],BOX)[1]
        return tuple(t*b for t,b in zip(g,BOX))

    @property
    def disp2(self):return (D-R)**2/2 if self.wide else ALPHA**2*L2

    @lru_cache(None)
    def framework(self):
        """Distinct slots, activation masks, fixed gains and the deposition order."""
        mask=[0]*len(self.ident)
        edges=defaultdict(int)
        angles=set()
        for num,name in enumerate(self.names):
            z=self.slots(name)
            for j in z:mask[j]|=1<<num
            E=ex.bonds(name)
            for i,j in E:edges[edge(z[i],z[j])]|=1<<num
            for i,near in enumerate(adj(E)):
                for j,k in combinations(near,2):angles.add((z[i],*edge(z[j],z[k])))
        assert all(mask)
        assert all(m==mask[i]&mask[j] for (i,j),m in edges.items())
        assert len(edges)==3600+(6 if self.wide else 4)*len(self.templates)
        placed=set()
        tight=set()
        forced=set()
        for _,j,l,i,k,u,w,g,h in self.templates:
            t,y=self.alt[i],self.alt[k]
            a,b=self.alt.get(j,j),self.alt.get(l,l)
            here={j,l,i,k,t,y,u,w,a,b}
            extra=[(i,l),(t,a),(k,j),(y,b)]
            force=[(j,i),(l,k),(b,t),(a,y),(u,i),(u,t),(w,k),(w,y)]
            if self.wide:
                here.update([g,h])
                force.extend([(j,g),(a,g),(l,h),(b,h)])
            else:
                extra.extend([(i,k),(t,y)])
            placed.update(here)
            tight.update(edge(r,s) for r,s in extra)
            forced.update(edge(r,s) for r,s in force)
            # For these small groups, one lift gives all needed pair vectors.
            for r,s in combinations(sorted(here),2):
                assert self.shift(r,s)==sub(self.shift(j,s),self.shift(j,r))
        assert not (tight&edges.keys()) and len(tight)==(4 if self.wide else 6)*len(self.templates)
        assert all(mask[i]&mask[j] for i,j in tight)
        assert {e for e in edges if set(e)<=placed}==forced
        nbr=defaultdict(set)
        for i,j in edges:nbr[i].add(j);nbr[j].add(i)
        steps=[]
        for i in range(3000):
            if i in placed:continue
            prev=tuple(sorted(nbr[i]&placed))
            assert len(prev)<=(1 if i<600 else 2)
            steps.append((i,prev))
            placed.add(i)
        assert sum(len(p) for i,p in steps)+len(forced)==len(edges)
        return tuple(mask),frozenset(edges),tuple(sorted(angles)),frozenset(tight),tuple(steps)

CUBE=Family()
CASES=tuple(Family(i,j) for i in (False,True) for j in (False,True))
def bar(i,j):return S if min(i,j)<600 else R
def edge(i,j):return (min(i,j),max(i,j))

def add(*terms):return tuple(map(sum,zip(*terms)))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def mul(k,x):return tuple(k*t for t in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def norm2(x):return dot(x,x)
def perp(x,d):return sub(x,mul(dot(x,d)/norm2(d),d))

def read_target(family=CUBE):
    data=json.loads(family.path.read_text())
    assert data['source']==v.SHA and data['box']==list(BOX)
    assert len(data['guide'])==v.N and data['scale']==10**10
    return data

def real_sample(family=CUBE,return_points=False,prec=200):
    """Return diagnostics, or the 3D slots in Angstroms as Arb balls."""
    import flint
    with flint.ctx.workprec(max(200,prec)):
        return _real_sample(family,return_points)

def _real_sample(family,return_points):
    """Build an algebraic sample by normalization and circle intersection."""
    import flint
    from flint import arb
    data=read_target(family)
    def Q(a):return arb(a.numerator)/a.denominator
    def offset(a,b):return mul(arb(1)/v.U,family.shift(a,b))
    def rescale(d,sq):return mul((sq/norm2(d)).sqrt(),d)
    guide=[tuple(arb(y)/data['scale'] for y in row) for row in data['guide']]
    X=[None]*len(family.ident)
    ALT=family.alt
    ma,edges,angles,tight,steps=family.framework()
    for _,j,l,i,k,u,w,aj,al in family.templates:
        def g(b):return add(guide[family.ident[b]],offset(j,b))
        def put(b,x):X[b]=sub(x,offset(j,b))
        if family.wide:
            c=mul(arb(1)/4,add(g(i),g(j),g(k),g(l)))
            U=rescale(sub(add(g(i),g(l)),add(g(j),g(k))),arb(1))
            V=rescale(perp(sub(add(g(l),g(k)),add(g(i),g(j))),U),arb(1))
            for s,a,p,q in [(j,aj,-1,-1),(l,al,1,1),(i,u,1,-1),(k,w,-1,1)]:
                old=add(c,mul(Q(p*R/2),U),mul(Q(q*D/2),V))
                new=add(c,mul(Q(p*D/2),U),mul(Q(q*R/2),V))
                put(s,old);put(ALT[s],new)
                m=mul(arb(1)/2,add(old,new))
                ra2=Q(bar(a,s)**2-family.disp2/4)
                put(a,add(m,rescale(perp(sub(g(a),m),sub(new,old)),ra2)))
            continue
        t,y=ALT[i],ALT[k]
        c=mul(arb(1)/2,add(g(j),g(l)))
        U=rescale(sub(g(l),g(j)),Q(L2/4))
        V=rescale(perp(sub(g(i),g(k)),U),Q(H2))
        B=mul(Q(ALPHA),U)
        put(j,sub(c,U));put(l,add(c,U))
        for r,s,a,sig in [(i,t,u,1),(k,y,w,-1)]:
            m=add(c,mul(sig,V))
            put(r,sub(m,mul(sig,B)));put(s,add(m,mul(sig,B)))
            ra2=Q(bar(a,r)**2-ALPHA**2*L2/4)
            put(a,add(m,rescale(perp(sub(g(a),m),U),ra2)))
    for j,prev in steps:
        if not prev:X[j]=guide[j];continue
        i=prev[0]
        c=add(X[i],offset(j,i))
        r2=Q(bar(i,j)**2)
        if len(prev)==1:
            X[j]=add(c,rescale(sub(guide[j],c),r2))
        else:
            k=prev[1]
            z=sub(add(X[k],offset(j,k)),c)
            assert norm2(z)>0
            m=add(c,mul((norm2(z)+r2-Q(bar(k,j)**2))/(2*norm2(z)),z))
            rho2=r2-norm2(sub(m,c))
            assert rho2>0
            X[j]=add(m,rescale(perp(sub(guide[j],m),z),rho2))
    assert all(a.is_finite() and a.rad()<arb('1e-25') for row in X for a in row)
    def vec(i,j):return add(sub(X[j],X[i]),offset(i,j))
    def equal(y,t):assert (y-Q(t)).contains(0) and abs(y-Q(t))<arb('1e-22')
    for i,j in edges:equal(norm2(vec(i,j)),bar(i,j)**2)
    for i,j in tight:equal(norm2(vec(i,j)),D**2)
    for i,j in ALT.items():equal(norm2(vec(i,j)),family.disp2)
    # Conditions on the real open set. Exact tight equalities follow by construction.
    amax=(arb.pi()*144/180).cos()
    amin=(arb.pi()*77/180).cos()
    mc=1;Mc=-1
    for i,j,k in angles:
        val=dot(vec(i,j),vec(i,k))/Q(bar(i,j)*bar(i,k))
        assert amax<val<amin
        mc=min(mc,float(val));Mc=max(Mc,float(val))
    def volume(v1,v2,v3):
        return sum(v1[j]*(v2[j-2]*v3[j-1]-v2[j-1]*v3[j-2]) for j in range(3))
    for i,z in enumerate(adj(ex.bonds(family.names[0]))[:600]):
        for choices in product(*[(j,ALT[j]) if j in ALT else (j,) for j in z]):
            if not all(ma[j]&ma[k] for j,k in combinations(choices,2)):continue
            assert any(abs(volume(*(vec(i,j) for j in tri)))>arb('.01')
                       for tri in combinations(choices,3))
    # An integer cell list on rounded midpoints.  Each exact position is
    # within 1e-6 Angstrom in Euclidean norm of the indicated integer point.
    approx=[]
    for row in X:
        a=tuple(round(float(u)*v.U) for u in row)
        assert norm2(sub(mul(arb(v.U),row),a))<1
        approx.append(a)
    cells=defaultdict(list)
    seen=set()
    assert min(BOX)>15*3000000
    for i,row in enumerate(approx):
        key=tuple(((a%b)*15)//b for a,b in zip(row,BOX))
        for h in product((-1,0,1),repeat=3):
            k=tuple((a+b)%15 for a,b in zip(key,h))
            for j in cells[k]:
                if not ma[i]&ma[j]:continue
                d=sub(row,approx[j])
                z=tuple(u-((2*u+b)//(2*b))*b for u,b in zip(d,BOX))
                if (j,i) in edges or (j,i) in tight:
                    assert norm2(z)<2970002**2
                    seen.add((j,i))
                else:assert norm2(z)>(2980002)**2
        cells[key].append(i)
    assert seen==edges|tight
    rms=[]
    for name in family.names:
        z=family.slots(name)
        q=sum(norm2(sub(mul(arb(v.U),X[z[i]]),row)) for i,row in enumerate(v.centres()))
        r=(q/3000).sqrt()/v.U
        assert arb('2.1')<r<arb('2.5')
        rms.append(float(r))
    if return_points:return X
    from math import acos,degrees
    return (degrees(acos(Mc)),degrees(acos(mc))), (min(rms),max(rms))

def inv(x):
    assert x%P
    return pow(x,-1,P)

def residue(q):return q.numerator*inv(q.denominator)%P
def red(x):return tuple(a%P for a in x)
def off(family,i,j):return red(mul(inv(v.U),family.shift(i,j)))
def affine(x,*terms):return red(add(x,*(mul(t,y) for t,y in terms)))

@lru_cache(None)
def field_sample(family=CUBE,seed=4517):
    """A nonsingular point of the deposition tower. All divisions are checked."""
    rng=random.Random(seed)
    assert P%4==3 and all(P%k for k in range(2,isqrt(P)+1))
    def free():return tuple(rng.randrange(P) for _ in range(3))
    def sphere(t,d=None):
        assert t%P
        for step in range(1024):
            z=free()
            if d is not None:z=affine(z,(-dot(z,d)*inv(norm2(d)),d))
            if norm2(z)%P==0:continue
            f=pow(t*inv(norm2(z))%P,(P+1)//4,P)
            z=red(mul(f,z))
            if (norm2(z)-t)%P==0:
                if d is not None:assert dot(z,d)%P==0
                return z
        raise AssertionError("failed to sample a nonsingular circle")
    mask,edges,angles,tight,steps=family.framework()
    X=[None]*len(family.ident)
    ALT=family.alt
    for _,j,l,i,k,u,w,aj,al in family.templates:
        def put(b,x):X[b]=red(sub(x,off(family,j,b)))
        c=free()
        t,y=ALT[i],ALT[k]
        if family.wide:
            U=sphere(1)
            V=sphere(1,U)
            for s,a,p,q in [(j,aj,-1,-1),(l,al,1,1),(i,u,1,-1),(k,w,-1,1)]:
                old=affine(c,(residue(p*R/2),U),(residue(q*D/2),V))
                new=affine(c,(residue(p*D/2),U),(residue(q*R/2),V))
                put(s,old);put(ALT[s],new)
                m=red(mul(inv(2),add(old,new)))
                ra2=residue(bar(a,s)**2-family.disp2/4)
                put(a,add(m,sphere(ra2,sub(new,old))))
            continue
        U=sphere(residue(L2/4))
        V=sphere(residue(H2),U)
        B=red(mul(residue(ALPHA),U))
        put(j,sub(c,U));put(l,add(c,U))
        for r,s,a,sig in [(i,t,u,1),(k,y,w,-1)]:
            m=affine(c,(sig,V))
            put(r,affine(m,(-sig,B)));put(s,affine(m,(sig,B)))
            ra2=residue(bar(a,r)**2-ALPHA**2*L2/4)
            put(a,add(m,sphere(ra2,U)))
    for j,prev in steps:
        if not prev:X[j]=free();continue
        i=prev[0]
        c=red(add(X[i],off(family,j,i)))
        r2=residue(bar(i,j)**2)
        if len(prev)==1:
            X[j]=red(add(c,sphere(r2)))
        else:
            k=prev[1]
            z=red(sub(add(X[k],off(family,j,k)),c))
            f=(norm2(z)+r2-residue(bar(k,j)**2))*inv(2*norm2(z))%P
            m=affine(c,(f,z))
            rho2=(r2-norm2(sub(m,c)))%P
            X[j]=red(add(m,sphere(rho2,z)))
    def same(i,j,sq):
        return (norm2(add(sub(X[j],X[i]),off(family,i,j)))-residue(sq))%P==0
    assert all(same(i,j,bar(i,j)**2) for i,j in edges)
    assert all(same(i,j,D**2) for i,j in tight)
    assert all(same(i,j,family.disp2) for i,j in ALT.items())
    return tuple(X)

def solve_one(args):
    import numpy as np
    exe,family,key,seed=args
    g=ex.solver()
    assert g.P==P
    ij=ex.bonds(key)
    bb=ij+[e for n in adj(ij) for e in combinations(n,2)]
    assert len(bb)==9600
    z=family.slots(key)
    X=field_sample(family,seed)
    d=[red(add(sub(X[z[j]],X[z[i]]),off(family,i,j))) for i,j in bb]
    r,ra,H,_,_=g.lower(exe,v.N,np.asarray(bb,dtype=np.int64),np.asarray(d,dtype=np.int64))
    assert (r,ra-r)==ex.predicted(key),(key,r,ra-r)
    return family.key,key,[r,ra-r,ex.row_basis(H)]

def solve(exe,workers=1,seed=4517,cases=CASES):
    import multiprocessing as mp
    jobs=[(str(exe),f,key,seed) for f in cases for key in f.names]
    out={f.key:{} for f in cases}
    def read(items):
        for f,k,entry in items:out[f][k]=entry
    if workers>1:
        with mp.Pool(workers) as pool:read(pool.imap_unordered(solve_one,jobs))
    else:
        read(map(solve_one,jobs))
    return out

def full(workers=1,seed=4517,cases=CASES):
    with tempfile.TemporaryDirectory(prefix="ideal-specialization-") as tmp:
        source=Path(__file__).with_name('gese_md_rank.cpp')
        exe=Path(tmp)/'eliminate'
        subprocess.run(['c++','-std=c++17','-O3',str(source),'-o',str(exe)],check=True)
        return solve(exe,workers,seed,cases)

def restricted(table):
    """Any coordinate subspace in each of two bases, for any family of states."""
    positive=[n for n,(r,q,H) in table.items() if 0<q<6]
    counts=Counter()
    def visit(start,H):
        for j in range(start,len(positive)):
            name=positive[j]
            W=H+table[name][2]
            k=len(W)
            if k>=6:continue
            T=[[a-c,b-c,a+b+c,h,jj,l] for a,b,c,h,jj,l in W]
            for cols in combinations(range(6),k):
                for mat in (W,T):
                    small=[[v[t] for t in cols]+[0]*(6-k) for v in mat]
                    assert len(ex.row_basis(small))==k
                    counts[k]+=1
            visit(j+1,W)
    visit(0,[])
    return dict(sorted(counts.items()))

def joint(f,table):
    assert set(table)==set(f.names)
    if f.pair:
        for k,(r,q,H) in table.items():
            assert (r,q)==ex.predicted(k) and len(H)==q and ex.row_basis(H)==H
        return 'ranks 0 and 6'
    return ex.check_families(table,cube_only=True)

def main():
    if not __debug__:
        raise SystemExit("run without -O")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full',action='store_true',help='recompute 132 lower bounds')
    ap.add_argument('--workers',type=int,default=1)
    args=ap.parse_args()
    stored=json.loads(RECORD.read_text())
    for family in CASES:
        angle,rms=real_sample(family)
        print(family.key,'angle range and RMS ranges (approx.)',angle,rms)
        print('deposition counts',Counter(len(p) for i,p in family.framework()[-1]))
        print('finite sample at',P,'has',len(field_sample(family)),'slots')
        print('joint conditions',joint(family,stored[family.key]))
        print('smaller coordinate tests',restricted(stored[family.key]))
    if args.full:
        assert full(args.workers)==stored
        print('certified all 132 lower bounds; see exchange_cube.py --full for upper bounds')

if __name__=='__main__':main()
