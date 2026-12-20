"""Exact audit for CHEMICAL_WINDOW.md and CHEMICAL_CUT.md: cubic field, polyhedral flux, finite cuts.

All certificate decisions use integer or rational arithmetic. No LP solver
is used by this checker. Running imports no dependencies outside Python.
"""
from itertools import product, combinations
from fractions import Fraction as F
from collections import defaultdict
from math import comb
from pathlib import Path
import runpy
import unittest


LO = F(705719639720958,10**15)
HI = F(705719639720959,10**15)
assert LO**3-9*LO+6>0>HI**3-9*HI+6


class Cubic:
    """Q[t]/(t^3-9t+6), using the root in (LO,HI)."""
    def __init__(self,a=0,b=0,c=0):
        self.c = (F(a),F(b),F(c))

    def __add__(self,y):
        if not isinstance(y,Cubic):
            y = Cubic(y)
        return Cubic(*(a+b for a,b in zip(self.c,y.c)))

    __radd__ = __add__

    def __neg__(self):
        return Cubic(*(-x for x in self.c))

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return y+(-self)

    def __mul__(self,y):
        if not isinstance(y,Cubic):
            y = Cubic(y)
        a,b,c=self.c
        d,e,f=y.c
        s,r=b*f+c*e,c*f
        return Cubic(a*d-6*s,a*e+b*d+9*s-6*r,a*f+b*e+c*d+9*r)

    __rmul__ = __mul__

    def __truediv__(self,y):
        return self*F(1,y)

    def __eq__(self,y):
        return not any((self-y).c)

    def sign(self):
        if not any(self.c):
            return 0
        a,b,c=self.c
        l=a+min(b*LO,b*HI)+min(c*LO**2,c*HI**2)
        u=a+max(b*LO,b*HI)+max(c*LO**2,c*HI**2)
        if l>0:return 1
        if u<0:return -1
        raise ArithmeticError(self.c)


t=Cubic(0,1)
one=Cubic(1)
q=one/2
a=(-t*t+4*t-3)/6
b=(-10*t*t+18*t-15)/66
c=(16*t*t-9*t-9)/66
d=-t*t/6
e=1-t*t/3

P = [(0,0,t),(0,t/2,t/2),(t/3,)*3,(0,0,1),
     (0,q,1),(0,3*one/4,3*one/4),(q,)*3,(one/4,one/4,1)]
U,V,Z = (-1,-1,1),(-1,0,0),(-one/3,)*3
W,J = (-1,0,1),(-q,-q,1)
fields = [
    {3:U,1:V,2:Z,0:U},
    {3:U,1:V,2:Z,6:(a,)*3},
    {3:U,1:V,5:(-1,3*one/4,3*one/4),6:(b,c,c)},
    {3:U,4:W,7:J,6:(d,d,-2*d)},
    {3:U,4:W,5:W,6:(e,d,-e-d)}
]
planes = [((1,0,0),0,-1),((0,0,1),1,1),
          ((1,-1,0),0,0),((0,1,-1),0,0),
          ((1,1,1),t,-1),((1,1,1),3*q,0)]


def sub(v,w):
    return tuple(x-y for x,y in zip(v,w))


def cross(v,w):
    return tuple(v[i-2]*w[i-1]-v[i-1]*w[i-2] for i in range(3))


def dot(v,w):
    return sum((x*y for x,y in zip(v,w)),Cubic())


def det3(rows):
    x,y,z=rows
    return dot(x,cross(y,z))


def allowed(y,strict=False):
    for z in (*y,sum(y)):
        if (Cubic(1)-z*z).sign()<int(strict):
            return False
    return True


def verify_flux():
    faces = defaultdict(list)
    total=Cubic()
    for j,field in enumerate(fields):
        i,*u=field
        vec=[sub(P[k],P[i]) for k in u]
        grad=[sub(field[k],field[i]) for k in u]
        vol=det3(vec)
        assert vol.sign()
        total+=vol.sign()*vol/6
        div=sum(det3(vec[:k]+[grad[k]]+vec[k+1:]) for k in range(3))
        assert t*div == 4*vol
        assert all(allowed(y) for y in field.values())
        if j:
            assert allowed(field[6],True)
        for ff in combinations(sorted(field),3):
            faces[ff].append(j)
    assert 12*total == 1-t*t*t/3
    interior=set()
    for face,js in faces.items():
        p,r,s=face
        normal=cross(sub(P[r],P[p]),sub(P[s],P[p]))
        if len(js)==2:
            j,k=js
            interior.add((j,k))
            for i in face:
                assert dot(normal,sub(fields[j][i],fields[k][i])) == 0
            other=[]
            for u in js:
                i=next(i for i in fields[u] if i not in face)
                other.append(dot(normal,sub(P[i],P[p])).sign())
            assert other[0]*other[1]==-1
        else:
            assert len(js)==1
            valid=[(n,z) for n,l,z in planes if all(dot(n,P[i])==l for i in face)]
            assert len(valid)==1
            nn,z=valid[0]
            for i in face:
                assert dot(nn,fields[js[0]][i])==z
    assert interior=={(0,1),(1,2),(2,4),(3,4)}
    assert t*(3-t*t)==2*(1-t*t*t/3)


def clipped(n,k):
    """k lower bound for A; the matching B indices shift by -1 in sum."""
    assert 0<=k<n
    v=n**3-k*(k+1)*(2*k+1)//6
    d=6*n*n-2*k*(k+1)
    return v,d


def explicit(n,k):
    A={z for z in product(range(n),repeat=3) if k<=sum(z)<=3*n-2-k}
    B={z for z in product(range(n),repeat=3) if k-1<=sum(z)<=3*n-3-k}
    d=len(A^B)
    for j in range(3):
        d+=len(A^{tuple(x+(i==j) for i,x in enumerate(z)) for z in B})
    return len(A),len(B),d


from collections import deque


class Cut:
    def __init__(self,n):
        self.g = [[] for _ in range(n)]

    def put(self,u,v,c,b=0):
        a, z = len(self.g[u]),len(self.g[v])
        self.g[u].append([v,c,z])
        self.g[v].append([u,b,a])

    def side(self,source,sink):
        g=self.g
        def augment(u,flow):
            if u==sink:
                return flow
            while current[u]<len(g[u]):
                w=g[u][current[u]]
                v,f,i=w
                if f and layer[v]==layer[u]+1:
                    q=augment(v,min(f,flow))
                    if q:
                        w[1]-=q
                        g[v][i][1]+=q
                        return q
                current[u]+=1
            return 0
        while True:
            layer=[-1]*len(g)
            layer[source]=0
            todo=deque([source])
            while todo:
                u=todo.popleft()
                for v,f,_ in g[u]:
                    if f and layer[v]<0:
                        layer[v]=layer[u]+1
                        todo.append(v)
            if layer[sink]<0:
                return {i for i,x in enumerate(layer) if x>=0}
            current=[0]*len(g)
            while augment(source,10**25):
                pass


def diamond(n):
    s=list(product(range(n),repeat=3))
    edges=[]
    for i,z in enumerate(s):
        edges.append((2*i,2*i+1))
        for k,a in enumerate(z):
            if a>0:
                edges.append((2*i,2*(i-n**(2-k))+1))
    return edges


def mincut(n):
    edges=diamond(n)
    N=2*n**3
    bnd=[4]*N
    for u,v in edges:
        bnd[u]-=1
        bnd[v]-=1
    best=F(3,n)
    record=set(range(N))
    while True:
        m=Cut(N+2)
        a,b=best.numerator,best.denominator
        for i,r in enumerate(bnd):
            m.put(N,i,a)
            if r:
                m.put(i,N+1,b*r)
        for u,v in edges:
            m.put(u,v,b,b)
        S=m.side(N,N+1)-{N}
        if not S:
            return best,record
        d=4*len(S)-2*sum(u in S and v in S for u,v in edges)
        assert F(d,len(S))<best
        best,record=F(d,len(S)),S


class Window(unittest.TestCase):
    def test_calibration(self):
        verify_flux()

    def test_count(self):
        for n in range(1,10):
            for k in range(n):
                v,d=clipped(n,k)
                self.assertEqual(explicit(n,k),(v,v,d))

    def test_small_min_cuts(self):
        # Only a finite regression comparison. The asymptotic proof in the
        # article does not presume this finite-size identity at untested n.
        for n in range(1,11):
            h, C = mincut(n)
            trial = min(F(d,2*v) for v,d in (clipped(n,k) for k in range(n)))
            self.assertEqual(h,trial)
            self.assertGreaterEqual((h*n*t-2).sign(),0)
            self.assertTrue(C)

    def test_integer_marginals(self):
        for n in range(3,101):
            best=min(F(d,2*v) for v,d in (clipped(n,k) for k in range(n)))
            for k in range(n-1):
                v,d=clipped(n,k)
                w,e=clipped(n,k+1)
                tau=F(4-2*best*(k+1),k+2)
                self.assertEqual(d-e-2*best*(v-w),2*comb(k+2,2)*tau)
            selected=(2*best.denominator-1)//best.numerator
            v,d=clipped(n,selected)
            self.assertEqual(F(d,2*v),best)

    def test_middle_transfer(self):
        # Audit coefficients of (F4) in units 1/(5*n*n). The proof only
        # needs the collar; witnesses below also include interior points.
        import random
        rng=random.Random(4820)
        for n in (4096,8192,12031,52035):
            R=n//4096
            def Dij(z,i,j):
                a=min(z[i],n-z[j],R)
                v=max(0,min(n,8*(z[j]-z[i]+1)-n))
                return 2*a*v
            def vec(z):
                g=[5*n*v for v in z]
                for i in range(3):
                    for j in range(3):
                        if i!=j:
                            d=Dij(z,i,j)
                            g[i]-=d
                            g[j]+=d
                self.assertEqual(sum(g),5*n*sum(z))
                for x,v in zip(z,g):
                    self.assertTrue(0<=v<=5*n*n)
                    if x in (0,n):
                        self.assertEqual(v,5*n*x)
                return g
            points=[(0,0,n-1),(n-1,n-2,0),(R-1,R,n-R),
                    (0,n//2,n//2),(n-1,R,R),(n-2,n-1-R,R)]
            for _ in range(500):
                y=[rng.randrange(n) for _ in range(3)]
                i=rng.randrange(3)
                y[i]=rng.choice((rng.randrange(R),n-1-rng.randrange(R)))
                points.append(tuple(y))
            for y in points:
                r=sum(y)+1
                if not n<=r<=2*n-2:
                    continue
                actual=0
                for i in range(3):
                    z=list(y)
                    z[i]+=1
                    actual+=vec(z)[i]
                if min(min(y),n-1-max(y))<R:
                    self.assertLess(actual,5*n*(r+2)-F(39,100)*5*n,(n,y))

    def test_first_trigger(self):
        # Independently locate the first changes by the rank oracle.
        import random
        mod=runpy.run_path(str(Path(__file__).with_name("chemical_closure.py")))
        for n in (3,4):
            edges=diamond(n)
            N=2*n**3
            bnd=[4]*N
            for u,v in edges:
                bnd[u]-=1
                bnd[v]-=1
            for wired in [False,True]:
                E=edges.copy()
                if wired:
                    E.extend((u,N) for u,b in enumerate(bnd) for _ in range(b))
                random.Random(740+3*n+wired).shuffle(E)
                def rank_test(k):
                    G=mod["SixForests"](N+int(wired))
                    for j,(u,v) in enumerate(E):
                        G.put(u,v,3+(j<k)*(-1 if wired else 1))
                    event=(G.rank<6*N if wired else any(
                            G.locked(u,v) for u,v in E))
                    return G,event
                a,b=0,len(E)
                self.assertFalse(rank_test(a)[1])
                self.assertTrue(rank_test(b)[1])
                while b-a>1:
                    h=(a+b)//2
                    if rank_test(h)[1]:
                        b=h
                    else:
                        a=h
                old,new=rank_test(a)[0],rank_test(b)[0]
                x,y=E[a]
                if wired:
                    self.assertEqual((old.rank,new.rank),(6*N,6*N-1))
                    A={u for u in range(N) if not new.locked(u,N)}
                    self.assertTrue(x in A or y in A)
                    total=sum(3-(j<b) for j,(u,v) in enumerate(E)
                              if u in A or v in A)
                    self.assertEqual(total,6*len(A)-1)
                else:
                    self.assertEqual((old.rank,new.rank),
                                     (3*len(E)+a,3*len(E)+b))
                    self.assertTrue(new.locked(x,y))
                    A={u for u in range(N) if new.locked(u,x)}
                    total=sum(3+(j<b) for j,(u,v) in enumerate(E)
                              if u in A and v in A)
                    self.assertEqual(total,6*(len(A)-1))
                    for u,v in E:
                        self.assertEqual(new.locked(u,v),u in A and v in A)

    def test_exhaustive_activation(self):
        # n=2 contains 16 sites and 20 edges. Test all subsets for
        # several deterministic markings using an independent forest rank.
        mod=runpy.run_path(str(Path(__file__).with_name("chemical_closure.py")))
        for n in [1,2]:
            e=diamond(n)
            N=2*n**3
            for labels in (set(),set(range(0,len(e),2)),set(range(len(e)))):
                high=mod["SixForests"](N)
                low=mod["SixForests"](N+1)
                bnd=[4]*N
                for i,(u,v) in enumerate(e):
                    high.put(u,v,3+(i in labels))
                    low.put(u,v,3-(i in labels))
                    bnd[u]-=1
                    bnd[v]-=1
                for u,k in enumerate(bnd):
                    low.put(u,N,3*k)
                active=any(high.locked(u,v) for u,v in combinations(range(N),2))
                loose=any(not low.locked(u,N) for u in range(N))
                inside=[((1<<u)|(1<<v),i in labels) for i,(u,v) in enumerate(e)]
                a=b=False
                for s in range(1,1<<N):
                    m=z=r=0
                    for e0,mark in inside:
                        if s&e0==e0:
                            m+=1
                            z+=mark
                        if s&e0:
                            r+=mark
                    d=4*bin(s).count("1")-2*m
                    a|=bin(s).count("1")>=2 and 2*z>=3*d-12
                    b|=2*r>3*d
                self.assertEqual((active,loose),(a,b))


if __name__=="__main__":
    unittest.main()
