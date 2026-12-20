"""Exact consequences of the archived two-sided enclosures (stdlib only).

Regenerate the actual enclosures with research/exchange_energy.py.
The rank checks are in research/exchange_cube.py --full.
Run without Python's -O option.
"""
from dataclasses import dataclass
from fractions import Fraction as F
import gzip
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import exchange_cube as ex

if not __debug__:
    raise SystemExit("Assertions are required.")
S=10**18
A,B,D="001000","001010","011000"
P,Q="100101","110101"
DATA=json.loads(gzip.decompress((ex.v.DATA/"exchange_energy.json.gz").read_bytes()))
R=DATA["tables"]
PROFILES=DATA["profiles"]
COORD=[tuple(int(i==j) for i in range(6)) for j in range(6)]


@dataclass(frozen=True)
class Bound:
    lo:int
    hi:int
    def __neg__(self):
        return Bound(-self.hi,-self.lo)
    def __add__(self,x):
        y=interval(x)
        return Bound(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __sub__(self,x):
        return self+(-x)
    def __rsub__(self,x):
        return -self+x
    def __mul__(self,x):
        y=interval(x)
        v=(self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return Bound(min(v),max(v))
    __rmul__=__mul__


def interval(x,r=0):
    return x if isinstance(x,Bound) else Bound(x-r,x+r)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1))]


def eng(a,n):
    return [a[j]*n[j] for j in range(3)]+[
        a[i]*n[j]+a[j]*n[i] for i,j in ((0,1),(1,2),(2,0))]


def unit(a,n):
    assert dot(a,n)==0
    return eng(a,n),dot(a,a)*dot(n,n)


E,NE=unit((3,-7,-9),(7,3,0))
F2,NF=unit((49,-124,5),(124,49,0))


def bounds(cell,affine=False):
    M,r=(cell["affine"],1) if affine else (cell["C"],cell["radius"])
    return [[interval(x,r) for x in row] for row in M]


def bilinear(M,x,y):
    return sum(t*dot(row,y) for t,row in zip(x,M))


def energy(i,k,e,affine=False):
    if isinstance(e,int): e=COORD[e]
    return bilinear(bounds(R[i][k],affine),e,e)


def mean(i,k):
    M=bounds(R[i][k])
    return 3*sum(M[j][j]*(1+(j>=3)) for j in range(6))-sum(
        sum(row[:3]) for row in M[:3])  # 30 times the rotational mean


def trace(i,k):
    M=bounds(R[i][k])
    return sum(M[j][j] for j in range(6))


def ratio(a,b):
    assert a.lo>0 and b.lo>0
    return Bound(F(a.lo,b.hi),F(a.hi,b.lo))


def tail(M,N,a,b):
    return [[a*x+b*y for x,y in zip(u,v)] for u,v in zip(M,N)]


def shifted(M,t):
    return [[x+(t if i==j else 0) for j,x in enumerate(row)] for i,row in enumerate(M)]


def inertia(M):
    """Number of strictly positive eigenvalues. Every pivot here is nonzero."""
    n=0
    while M:
        a=M[0][0]
        assert a!=0
        n+=int(a>0)
        sign=1 if a>0 else -1
        M=[[abs(a)*v-sign*row[0]*u for u,v in zip(M[0][1:],row[1:])] for row in M[1:]]
    return n


def attached(i,k,lam,high=False):
    z=R[i][k]
    t=6 if high else -6
    C=shifted(z["C"],t*z["radius"])
    G=shifted(z["affine"],-t)
    return inertia(tail(C,G,lam.denominator,-lam.numerator))


def deviatoric(M):
    basis=[(-1,1,0,0,0,0),(-1,0,1,0,0,0),*COORD[3:]]
    return [[bilinear(M,x,y) for y in basis] for x in basis]


def chord(indices,left,right,e):
    """A lower bound on the ratio for every intervening angular weight."""
    answers=[]
    for x,y in zip(indices,indices[1:]):
        u,v=(F(*PROFILES[k][-2:]) for k in (x,y))
        u0,u1=(energy(k,left,e).lo for k in (x,y))
        v0,v1=(energy(k,right,e).hi for k in (x,y))
        assert 0<u<v and min(u0,u1,v0,v1)>0
        for w in (u,v,u*v1/v0):
            if u<=w<=v:
                lo=((v-w)*u0+(w-u)*u1)/(v-u)
                hi=min(w*v0/u,v1)
                answers.append(lo/hi)
    return min(answers)


def stress(w):
    a,b,c,d,e,f=w
    return [[a,d,f],[d,b,e],[f,e,c]]


def oriented(i,t):
    M=bounds(R[i][B])
    n=(10**6,t,0)
    s,u=([dot(r,n) for r in stress(M[j])] for j in (1,2))
    a=cross(n,s)
    e=eng(a,n)
    return dot(a,u),dot(a,a)*dot(n,n),energy(i,A,e)


def local(i,k):
    H=bounds(DATA["joint"][i][k])
    W=[r[6:] for r in H[6:]]
    tr=sum(W[j][j] for j in range(6))
    det2=tr*tr-sum(dot(row,row) for row in W)
    assert det2.lo>0
    return H,tr,det2


def change(i,k,j,lam):
    """Return numerator and denominator in a common positive scale.
    lam=0 denotes the limiting Q(lam)/lam, not the zero energy Q(0)."""
    H,tr,det2=local(i,k)
    x,y=lam.numerator,lam.denominator-lam.numerator
    t=H[j][j]
    D=[r[j] for r in H[6:]]
    num=t*(x*S+y*tr)-y*dot(D,D)
    den=2*x*x*S*S+2*x*y*S*tr+y*y*det2
    return ratio(2*num,den)


def switch(i,j,lam):
    a,b=(change(i,k,j,lam) for k in (A,B))
    return Bound(b.lo/a.hi,b.hi/a.lo)


def support(key,idx):
    box=ex.v.BOXES[idx]
    edges=[]
    for i,j in ex.bonds(key):
        r,g=ex.v.length_gain(i,j,box)
        if r<=2750000**2:edges.append((i,j,g))
    return tuple(edges)


def forest(edges):
    assert len(edges)==1901
    adj=[[] for _ in range(3000)]
    for i,j,g in edges:
        adj[i].append((j,g))
        adj[j].append((i,tuple(-t for t in g)))
    labels={}
    sizes=[]
    for i in range(3000):
        if i in labels:continue
        todo=[i]
        labels[i]=(0,0,0)
        m=0
        while todo:
            v=todo.pop()
            m+=1
            for j,g in adj[v]:
                h=tuple(t+u for t,u in zip(labels[v],g))
                if j in labels: assert labels[j]==h
                else:
                    labels[j]=h
                    todo.append(j)
        sizes.append(m)
    return len(sizes),max(sizes)


class EnergyTests(unittest.TestCase):
    def test_sources_and_order(self):
        assert DATA["scale"]==S
        assert DATA["common_rank"]==[[8834,8834]]*2
        assert E==[21,-21,0,-40,-27,-63] and NE==8062
        assert F2==[6076,-6076,0,-12975,245,620] and NF==17777*17802
        assert len(R)==len(PROFILES)==16 and len(DATA["joint"])==4
        assert len(DATA["locked"])==2
        for i in range(2):
            assert PROFILES[i]==[i,"cos",1,1] and PROFILES[2+i]==[i,"rad",1,1]
            assert PROFILES[4+5*i]==[i,"cos",1,100]
            assert PROFILES[5+3*i]==[i,"cos",100,1]
            assert PROFILES[6+i]==[i,"cos",10,1]
            for j,d in ((10,100),(12,4),(14,16)):
                assert PROFILES[j+i]==[i,"weak",1,d]
            assert all(ex.stored()[i][k][:2]==[8838,k.count("1")] for k in ex.NAMES)
        for t in R:
            assert set(t)==set(ex.NAMES)
            for cell in t.values():
                assert 0<cell["radius"]<10**8
                for key in ("C","affine"):
                    M=cell[key]
                    assert len(M)==6 and all(len(v)==6 for v in M)
                    assert M==list(map(list,zip(*M)))
                assert inertia(shifted(cell["affine"],-6))==6
                assert inertia(shifted(cell["C"],6*cell["radius"]))==6
        for i,table in enumerate(DATA["joint"]):
            assert set(table)=={A,B}
            for k,r in table.items():
                assert len(r["indices"])==len(set(r["indices"]))==6
                assert len(r["C"])==12 and 0<r["radius"]<10**6
                assert r["C"]==list(map(list,zip(*r["C"])))
                for j in range(6):
                    for m in range(6):
                        assert abs(r["C"][j][m]-R[i][k]["C"][j][m])<=(
                            r["radius"]+R[i][k]["radius"])

    def test_spectrum(self):
        for i in range(4):
            low=F(6,10**10) if i<2 else F(13,10**10)
            high=F(42,10**6) if i<2 else F(221,10**6)
            for k in ex.NAMES:
                assert attached(i,k,low)==k.count("1")
                assert attached(i,k,high,True)==0
                if i<2 and k!="000000":
                    for j in (3,4,5):
                        v=ratio(energy(i,k,j),energy(i,k,j,True))
                        assert F(21,10**11)<v.lo<=v.hi<F(15,10**6)
            if i<2:
                assert attached(i,"110111",F(7,10**10),True)==4
                for j,(a,b) in enumerate(((15,17),(700,710),(3500,3540),
                                           (36400,36600),(53500,53900),(419000,420000))):
                    assert attached(i,"111111",F(a,10**10))==6-j
                    assert attached(i,"111111",F(b,10**10),True)==5-j

    def test_unbounded_angular_weights(self):
        for i in range(2):
            for k in ex.NAMES:
                t=R[i][k]
                G=t["affine"]
                H=R[6+i][k]["affine"]
                L=shifted(tail(G,H,10,-1),-66)  # 9 times lengths, lower envelope
                D0=shifted(tail(H,G,1,-1),-12)  # 9 times angles, lower envelope
                C=shifted(t["C"],6*t["radius"])
                assert inertia(tail(L,C,1,-90000))==6
                assert inertia(deviatoric(tail(D0,C,1,-90000)))==5

    def test_switch_statistics(self):
        for i,expected in enumerate((105,104,103,102)):
            drops=total=0
            for k in ex.NAMES:
                for j,d in enumerate(k):
                    if d!="0":continue
                    n=k[:j]+"1"+k[j+1:]
                    for f in (3,4,5):
                        v=energy(i,n,f)-energy(i,k,f)
                        assert v.hi<0 or v.lo>0
                        drops+=int(v.hi<0)
                        total+=1
            assert drops==expected and total==576
            u=ratio(energy(i,P,3),energy(i,Q,3))
            assert u.lo>135
            vals=[ratio(energy(i,B,f),energy(i,A,f)) for f in (3,4,5)]
            for v,b in zip(vals,(95,5,7)):
                assert v.hi<F(b,100)
            avg=ratio(mean(i,B),mean(i,A))
            if i<2:
                assert F(259,1000)<avg.lo<=avg.hi<F(260,1000)
                for v,b in zip(vals,(71,2,4)):
                    assert v.hi<F(b,100)
            else:
                assert F(367,1000)<avg.lo<=avg.hi<F(369,1000)

    def test_fraction_of_directions(self):
        # Cauchy on 1_{X>0} X, using exact second and fourth moments of
        # uniformly rotated engineering shear. H is 3 times the metric.
        H=[[3*(1+(j>=3))*int(j==k)-int(j<3 and k<3)
            for k in range(6)] for j in range(6)]
        for i in range(4):
            for mult,limit in ((1,34 if i<2 else 27),(2,17 if i<2 else 5)):
                W=tail(bounds(R[i][A]),bounds(R[i][B]),1,-mult)
                T=[[dot(r,col) for col in zip(*W)] for r in H]
                s=sum(T[j][j] for j in range(6))
                h=sum(dot(u,v) for u,v in zip(T,zip(*T)))
                assert s.lo>0 and 140*s.lo**2>limit*(s.hi**2+2*h.hi)

    def test_oriented_simple_shear(self):
        for i,k in enumerate((427285,423606)):
            M=bounds(R[i][B])
            assert (M[1][1]*M[2][2]-M[1][2]*M[2][1]).lo*10**9>27*S**2
            assert oriented(i,k)[0].lo>0 and oriented(i,k+2)[0].hi<0
            _,s,q=oriented(i,Bound(k,k+2))
            assert s.lo>0 and 10**4*q.lo>7*S*s.hi
        for i in range(4):
            u,v=energy(i,A,E),energy(i,B,E)
            assert u.lo>80000*v.hi and v.lo>0
            p,q=energy(i,A,F2),energy(i,D,F2)
            assert p.lo>10000000*q.hi and q.lo>0
            # A common rotation by at most one degree. sqrt(300) < 17.321.
            low=1000*isqrt(u.lo)-35*(1+isqrt(NE*trace(i,A).hi))
            high=1000*(1+isqrt(v.hi))+35*(1+isqrt(NE*trace(i,B).hi))
            assert low>0 and low**2>300*high**2

    def test_angular_range(self):
        for i,idx in enumerate(((4,0,6,5),(9,1,7,8))):
            assert chord(idx,A,B,E)>36000
            assert chord(idx,A,D,F2)>4000000
            assert chord(idx,P,Q,3)>28
            assert chord(idx,A,B,4)>9 and chord(idx,A,B,5)>5
            assert (energy(i,A,3)-energy(i,B,3)).lo>0
            assert (energy(i+6,A,3)-energy(i+6,B,3)).hi<0
            for pre,post,coord,delta in (("011010","011011",3,1),
                                         ("100110","100111",5,-1)):
                for j,eps in zip(idx[1:],(delta,-delta,delta)):
                    assert (eps*(energy(j,pre,coord)-energy(j,post,coord))).lo>0

    def test_local_switch(self):
        # The two positive roots of W lie above s for A and below s for B.
        for i in range(4):
            for k,t,sign in ((A,40,-1),(B,5,1)):
                _,tr,det2=local(i,k)
                s=S*t//10**6
                assert (sign*(2*s-tr)).lo>0 and (2*s*s-2*s*tr+det2).lo>0
            for j in (3,4,5):
                assert switch(i,j,F(1)).hi<1
            lim=switch(i,3,F(0))
            assert lim.lo>8 and lim.hi<19
            if i<2:
                assert switch(i,3,F(1153,10**7)).lo>1
                assert switch(i,3,F(1155,10**7)).hi<1
                assert switch(i,5,F(21,10**8)).lo>1
                assert switch(i,5,F(24,10**8)).hi<1
            else:
                assert switch(i,3,F(65,10**5)).lo>1
                assert switch(i,3,F(66,10**5)).hi<1
            if i==1:
                assert switch(i,4,F(0)).hi<F(9,10)
            else:
                assert switch(i,4,F(0)).lo>1
            assert switch(i,5,F(0)).lo>1

    def test_weak_components(self):
        for i in range(2):
            unique=set(support(k,i) for k in ex.NAMES)
            assert len(unique)==16
            assert {forest(v) for v in unique}=={(1116,51)}
            assert support(A,i)==support(B,i)
            changed=set(ex.bonds(A))^set(ex.bonds(B))
            assert len(changed)==4
            assert min(ex.v.length_gain(x,y,ex.v.BOXES[i])[0] for x,y in changed)>3080000**2

    def test_weak_bounds(self):
        for i in range(2):
            lock=DATA["locked"][i]
            assert set(lock)=={B,D} and all(len(t)==5 and min(t)>0 for t in lock.values())
            assert energy(i,A,E).lo>130000*lock[B][3]
            assert energy(i,A,F2).lo>15000000*lock[D][4]
            for j,r in ((4,F(3,100)),(5,F(64,1000))):
                assert lock[B][j-3]<r*energy(i,A,j).lo
            for left,right in ((i,12+i),(12+i,14+i),(14+i,None)):
                lower=PROFILES[left][3]*energy(left,A,3).lo
                upper=lock[B][0] if right is None else PROFILES[right][3]*energy(right,B,3).hi
                assert upper<F(99,100)*lower
            for j in (3,4,5):
                hi=lock[B][j-3]
                lo=100*energy(10+i,B,j).lo
                assert lo<=hi and lo>F(98,100)*hi


if __name__=="__main__":
    unittest.main()
