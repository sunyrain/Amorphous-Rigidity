"""Integer witnesses for independent single-site Ge replacement in a 388-slot cell.

Use python3 -B research/composition_onset.py. No search or numerical tolerance
is involved. IDs are unwrapped atom slots, including unused alternative slots.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

if __package__:
    from . import layer_rows as lr
else:
    import layer_rows as lr

Z = (0,0,0)
AXES = ((1,0,0),(0,1,0),(0,0,1))
ROOT = Path(__file__).resolve().parent/'data'/'spatial'
BASE = ROOT/'composition_onset.json'


def neg(x):
    return tuple(-a for a in x)


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def triple(x,y,z):
    return (x[0]*(y[1]*z[2]-y[2]*z[1]) + x[1]*(y[2]*z[0]-y[0]*z[2])
            + x[2]*(y[0]*z[1]-y[1]*z[0]))


def volume(o,x,y,z):
    return abs(triple(sub(x,o),sub(y,o),sub(z,o)))


def norm2(d):
    return sum(a*a for a in d)


def pair(i,j):
    return (i,j) if i<j else (j,i)


def gateslots(k):
    t = 190+5*k
    return t,t+1,t+2,t+3,t+4,388+2*k,389+2*k


class Geometry:
    def __init__(self,path=BASE):
        data = json.loads(Path(path).read_text())
        self.side = data['L']
        self.pos = list(map(tuple,data['R']))
        assert (self.side, data['N'], data['scale']) == (22448700,388,1000000)
        assert all(len(x)==3 and all(type(r) is int for r in x) for x in self.pos)
        self.core = list(map(tuple,data['core']))
        self.gates = [(tuple(ids),tuple(g)) for ids,g in data['gates']]
        self.chains = [(i,j,tuple(g),m) for i,j,g,m in data['chains']]
        self.alts = data['alternates']
        self.bonds = {}
        self.adj = [[] for _ in self.pos]
        self.incompatible = set()
        self.routes = []
        self.bodies = []
        self.assemble()

    def at(self,i,g=Z):
        return tuple(a+self.side*b for a,b in zip(self.pos[i],g))

    def bond(self,i,j,g=Z):
        assert i!=j
        if i>j:
            i,j,g = j,i,neg(g)
        if (i,j) in self.bonds:
            assert self.bonds[i,j]==g
            return
        self.bonds[i,j] = g
        self.adj[i].append((j,g))
        self.adj[j].append((i,neg(g)))

    def exclude(self,choices):
        for s,t in combinations(choices,2):
            self.incompatible.update(pair(i,j) for i in s for j in t)

    def assemble(self):
        """Recover every named bond and every mutually exclusive pair."""
        q=len(self.gates)
        assert len(self.core)==114
        assert Counter(u for ij in self.core for u in ij)=={i:3 for i in range(76)}
        assert len({pair(i,j) for i,j in self.core})==114
        graph=[set()for _ in range(76)]
        for k,(i,j) in enumerate(self.core):
            graph[i].add(j)
            graph[j].add(i)
            self.bond(i,76+k)
            self.bond(j,76+k)
        unseen=set(range(76))
        while unseen:
            todo=[min(unseen)]
            comp=set()
            while todo:
                i=todo.pop()
                if i not in comp:
                    comp.add(i)
                    todo.extend(graph[i]-comp)
            unseen-=comp
            self.bodies.append(comp)
        ports=[]
        for k,(anchors,g) in enumerate(self.gates):
            assert len(anchors)==4
            ports.extend(anchors)
            a,b,c,d=anchors
            w,l,r,u,v,s,t=gateslots(k)
            self.exclude(((u,v),(s,t)))
            for i,j in ((a,l),(l,w),(w,r),(r,b),(u,v),(w,s),(w,t)):
                self.bond(i,j)
            for i,j in ((u,c),(v,d),(s,c),(t,d)):
                self.bond(i,j,g)
        at=190+5*q
        n_fixed=len(self.chains)-len(self.alts)
        for k,(i,j,g,m) in enumerate(self.chains):
            assert i!=j
            ports.extend((i,j))
            base=list(range(at,at+m))
            at+=m
            choices=[base] if k<n_fixed else self.alts[k-n_fixed]
            assert choices[0]==base
            assert all((r[0],r[-1])==(base[0],base[-1]) for r in choices)
            self.exclude([r[1:-1] for r in choices])
            for r in choices:
                assert len(r)>=5 and len(r)==len(set(r))
                for a,b in zip([i]+r,r):
                    self.bond(a,b)
                self.bond(r[-1],j,g)
            self.routes.append(choices)
        assert at==388 and sorted(ports)==list(range(76))
        extra=[u for choices in self.routes for r in choices[1:] for u in r[1:-1]]
        assert sorted(extra)==list(range(388+2*q,len(self.pos)))
        assert not self.incompatible.intersection(self.bonds)
        if q==8:
            assert len(self.alts)==19 and tuple(g for _,g in self.gates)==AXES+(Z,)*5
            assert tuple(g for _,_,g,_ in self.chains)==AXES+(Z,)*19
            assert [len(B) for B in self.bodies]==[76]
            assert all([len(r)-len(rows[0]) for r in rows]==[0,-1,1,-2,2]
                       for rows in self.alts)

    def distances(self):
        """All periodic lifts by exact nearest and second-nearest image."""
        L=self.side
        dmin=dnon=L*L
        dmax=0
        for j,(x,y,z) in enumerate(self.pos):
            for i in range(j):
                a,b,c=self.pos[i]
                p=(a-x+L//2)//L
                q=(b-y+L//2)//L
                r=(c-z+L//2)//L
                u,v,w=x+L*p-a,y+L*q-b,z+L*r-c
                closest=u*u+v*v+w*w
                if (i,j) in self.bonds:
                    assert self.bonds[i,j]==(p,q,r)
                    dmin=min(closest,dmin)
                    dmax=max(closest,dmax)
                elif (i,j) not in self.incompatible or (p,q,r)!=Z:
                    dnon=min(closest,dnon)
                    continue
                # The next image remains a possible nonbond. Ties are harmless.
                second=closest+L*(L-2*max(abs(u),abs(v),abs(w)))
                dnon=min(second,dnon)
        assert 2300000**2<dmin<=dmax<2430000**2<2750000**2<2890000**2<dnon
        return dmin,dmax,dnon

    def angles(self):
        """All co-present legs in all possible stars of the infinite sample."""
        values=[]
        for u,star in enumerate(self.adj):
            for (i,g),(j,h) in combinations(star,2):
                if g==h and pair(i,j) in self.incompatible:
                    continue
                a=sub(self.at(i,g),self.pos[u])
                b=sub(self.at(j,h),self.pos[u])
                dot=sum(c*d for c,d in zip(a,b))
                values.append(norm2(a)*norm2(b)-dot*dot)
        assert min(values)>0
        return len(values),min(values)

    def star_check(self):
        """Three fixed arms of every original Ge and the two locks of each gate."""
        starred=[]
        gates=[]
        for i in range(76):
            arms=[self.at(j,g) for j,g in self.adj[i] if 76<=j<190]
            assert len(arms)==3
            starred.append(volume(self.pos[i],*arms))
        for k,((a,b,c,d),g) in enumerate(self.gates):
            w,l,r,u,v,s,t=gateslots(k)
            W,A,B,C,D=(self.pos[j] for j in (w,l,r,s,t))
            gates.append((volume(W,A,B,C), volume(W,A,B,self.pos[a]),
                          volume(W,C,D,self.at(c,g))))
        result=min(starred),tuple(map(min,zip(*gates)))
        assert min([result[0],*result[1]])>0
        return result

    def blocks(self):
        """The free-core rod matrices and the chain interior matrices."""
        coords=self.side,self.pos
        for B in self.bodies:
            nodes={(i,Z) for i in B}
            nodes.update((76+k,Z) for k,(i,j) in enumerate(self.core) if i in B)
            edges=[]
            for u,g in sorted(nodes):
                neigh=[t for t in self.adj[u] if t in nodes]
                assert len(neigh)==(3 if u<76 else 2)
                edges.extend(((u,Z),v) for v in neigh if u<v[0])
                edges.extend(combinations(neigh,2))
            cols=lr.columns(nodes)
            assert len(edges)==3*len(nodes)
            yield 'body',3*len(nodes)-6,[lr.matrix_row(coords,a,b,cols) for a,b in edges]
        for (i,j,g,m), choices in zip(self.chains,self.routes):
            for r in choices:
                z=[(u,Z) for u in [i]+r]+[(j,g)]
                cols=lr.columns(z[2:-2])
                edges=list(zip(z[1:-2],z[2:-1]))+list(zip(z,z[2:]))
                assert len(cols)==3*(len(r)-2) and len(edges)==2*len(r)-1
                yield 'chain',len(edges),[lr.matrix_row(coords,a,b,cols) for a,b in edges]

    def ranks(self,prime=1000003):
        result=Counter()
        for kind,target,raw in self.blocks():
            value=len(list(lr.independent(raw,prime)))
            assert value==target
            result[kind,value]+=1
        return result

    def composition(self,N):
        """Choose a fixed chain length mask for each total atom count."""
        rem=N-388
        paths=[]
        for choices in self.routes:
            r=min(choices,key=lambda s: abs(len(s)-len(choices[0])-rem))
            rem-=len(r)-len(choices[0])
            paths.append(r)
        assert rem==0
        return paths

    def histogram(self,N,k):
        q=len(self.gates)
        assert 0<=k<=q
        h=Counter(len(r) for r in self.composition(N))
        h.update({1:114+4*k, 2:q-k, 3:q-k})
        assert sum(h.values())==2*(76+k)
        assert sum(l*a for l,a in h.items())==N-76-k
        return h


# Finite memory proof for the lower bound on cubic bond percolation.


def canon(path):
    trans={}
    out=[]
    for x in path:
        if x not in trans:
            trans[x]=len(trans)//2+1
            trans[-x]=-trans[x]
        out.append(trans[x])
    return tuple(out)

def contacts(path):
    dx=[0,0,0]
    k=0
    for i,x in enumerate(reversed(path)):
        dx[abs(x)-1]+=1 if x>0 else -1
        d=sum(map(abs,dx))
        if not d: return None
        if d==1 and i: k+=1
    return k

@lru_cache(None)
def transition(m):
    paths={()}
    dirs=(1,2,3,-1,-2,-3)
    for _ in range(m):
        paths={canon(z)for x in paths for a in dirs for z in [x+(a,)] if contacts(z)!=None}
    idx={p:i for i,p in enumerate(sorted(paths))}
    return [[(idx[canon(z[1:])],k)for a in dirs for z in [x+(a,)] for k in [contacts(z)] if k!=None]for x in idx]

def path_bound(m,num,den,steps):
    states=transition(m)
    h=max(k for row in states for j,k in row)
    w=[num*(den-num)**k*den**(h-k) for k in range(h+1)]
    target=den**(h+1)
    # Positive integer supersolution by propagation with rounding up.
    z=[10**12]*len(states)
    for i in range(steps):
        z=[(sum(z[j]*w[k]for j,k in row)+target-1)//target for row in states]
        if max(z)<10**12:break
    return len(z),i+1,max(z)


def bounds(m,N=388):
    """Conservative certified bounds in Ge atomic fractions."""
    low,high=F(216,1000),F(348,1000)
    # high follows from the triangular-lattice projection.
    assert path_bound(6,216,1000,116)==(402,116,998890222540)
    assert 3*high-high**3>1
    return (76+m*low)/N,(76+m*high)/N


if __name__=="__main__":
    f=Geometry()
    print('slots/bonds/incompatible',len(f.pos),len(f.bonds),len(f.incompatible))
    print('squared bounds',f.distances())
    print('distance bounds (A)',tuple(sqrt(u)/10**6 for u in f.distances()))
    print('angles',f.angles())
    print('star / gate determinants',f.star_check())
    print('ranks',sorted(f.ranks().items()))
    for m in [3,8]:
        print('m',m,'x bounds (%)',tuple(float(x*100) for x in bounds(m)))
