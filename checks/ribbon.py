"""Complete support checks on straight segments of a tetrahedral cage ribbon.
Distance squared is (2 a^2 + 2 b^2 + c^2)/3 in the integer coordinates.
"""
import unittest
from math import isclose
from collections import defaultdict,Counter
from itertools import combinations,product
U=((1,0,1),(-1,0,1),(0,1,-1),(0,-1,-1))
def plus(*ps):
    return tuple(sum(v) for v in zip(*ps))
def times(a,p):
    return tuple(a*v for v in p)
def mm(a,b):
    return 2*((a[0]-b[0])**2+(a[1]-b[1])**2)+(a[2]-b[2])**2
def center(i,j):return (4*i,4*j,0)
def neighbor(ij,t):
    return tuple(s+r for s,r in zip(ij,U[t][:2]))
def tip(ij,t):
    return plus(center(*ij),U[t])
class Arm:
    def __init__(self):
        self.e=defaultdict(set)
        self.s={}
    def point(self,p,s="Se"):
        assert p not in self.s,(p,self.s[p],s)
        self.s[p]=s
    def edge(self,a,b):
        assert a!=b and mm(a,b)==3,(a,b)
        assert a in self.s and b in self.s
        assert a not in self.e[b],(a,b)
        self.e[b].add(a)
        self.e[a].add(b)
    def bridge(self,a,b,p):
        self.point(p)
        self.edge(a,p);self.edge(b,p)
    def core(self,ij):
        for t in range(4):
            self.point(tip(ij,t),"Ge")
        for i,j in combinations(range(4),2):
            self.bridge(tip(ij,i),tip(ij,j),plus(tip(ij,i),U[j]))
    def walk(self,a,d,b):
        rev=False
        p=a
        for k,u in enumerate(d):
            q=plus(p,times(-1 if rev else 1,U[u]))
            if k<len(d)-1:
                self.point(q)
            else:
                assert b==q
            self.edge(p,q)
            p=q
            rev=not rev
        assert not rev
    def cap(self,ij,t,n):
        # positive direction of the other axis
        w=2 if t<2 else 0
        s=neighbor(ij,w)
        ds=[t]+[t^1,t]*n+[w^1,w]*2+[t,t^1]*n+[t]
        self.walk(tip(ij,t),ds,tip(s,t))
    def switch(self,i,j):
        self.walk(tip((i,j),2),[2,3]*5,tip((i,j+3),3))
    def check(self):
        for a,s in self.s.items():
            n=self.e[a]
            assert len(n)==(4 if s=="Ge" else 2),(a,s,n)
            assert all(mm(b,c)==8 for b,c in combinations(n,2))
            for t in U+tuple(times(-1,d) for d in U):
                p=plus(a,t)
                if p in self.s:
                    assert p in n,(a,s,p)
        return Counter(self.s.values())
def build(W,H,k,L,remove,capnum):
    # Width W height H, k strips in front origins x0 etc. L extra rows
    shape={(i,j) for i in range(W) for j in range(-H+1,1)}
    holes=set()
    for x in k:
        for i in range(x,x+4):
            for j in range(1,L+1):
                if x in remove and j in (5,6):
                    holes.add((i,j));continue
                shape.add((i,j))
    g=Arm()
    free=set()
    for s in sorted(shape):g.core(s)
    for s,t in product(sorted(shape),range(4)):
        nxt=neighbor(s,t)
        if nxt in shape:
            if t%2==0:
                g.bridge(tip(s,t),tip(nxt,t^1),plus(tip(s,t),U[t]))
        elif nxt in holes:
            if t==2:
                g.switch(*s)
            else:
                assert t==3
        else:
            free.add((s,t))
    nc=0
    for s,t in sorted(free):
        if (s,t) not in free:continue
        s2=neighbor(s,2 if t<2 else 0)
        assert (s2,t) in free,(s,t)
        free.remove((s,t));free.remove((s2,t))
        g.cap(s,t,capnum(nc))
        nc+=1
    assert not free
    return g,len(shape),nc


def below_octuple():
    return [t for t in product(range(-1,2),range(-1,2),range(-2,3))
            if 0<mm((0,0,0),t)<8]


def check_gap(g):
    offsets=below_octuple()
    sublat={}
    seed=next(iter(g.s))
    sublat[seed]=0
    stack=[seed]
    while stack:
        a=stack.pop()
        for b in g.e[a]:
            if b not in sublat:
                sublat[b]=1-sublat[a]
                stack.append(b)
            assert sublat[a]+sublat[b]==1
        for off in offsets:
            q=plus(a,off)
            if q in g.s:
                assert q in g.e[a],(a,q)
    assert set(sublat)==set(g.s)


def fullrod(R,n,cut):
    w=64
    shape={(i,j) for i in range(w) for j in range(-3,1)}
    shape.update((i,j) for i in range(w) for j in range(R+1,R+5))
    void=set()
    for i in range(30,34):
        for j in range(1,R+1):
            if cut and j in (R//2,R//2+1):
                void.add((i,j))
            else:
                shape.add((i,j))
    g=Arm()
    for s in sorted(shape):
        g.core(s)
    free=set()
    for s,t in product(sorted(shape),range(4)):
        nxt=neighbor(s,t)
        if nxt in shape:
            if t%2==0:
                g.bridge(tip(s,t),tip(nxt,t^1),plus(tip(s,t),U[t]))
        elif nxt in void:
            if t==2:
                g.switch(*s)
            else:
                assert t==3
        else:
            free.add((s,t))
    nc=0
    for s,t in sorted(free):
        if (s,t) not in free:
            continue
        s2=neighbor(s,2 if t<2 else 0)
        free.remove((s,t))
        free.remove((s2,t))
        g.cap(s,t,n)
        nc+=1
    return g,len(shape),nc


class Ribbon(unittest.TestCase):
    def test_three_trees(self):
        edges=[(0,3),(0,1),(1,4),(1,2),(2,5),(3,6),(3,4),(4,7),(4,5),(5,8),(6,7),(7,8)]
        deletes=[{0,2,5,8},{1,3,7,9},{4,6,10,11}]
        self.assertEqual(sorted(t for s in deletes for t in s),list(range(12)))
        for skip in deletes:
            group={0}
            for j in range(9):
                for i,e in enumerate(edges):
                    if i not in skip and group.intersection(e):
                        group.update(e)
            self.assertEqual(len(group),9)

    def test_fullrod(self):
        for mode,n in product([False,True],[5,10]):
            R=14
            g,N,c=fullrod(R,n,mode)
            counts=g.check()
            check_gap(g)
            self.assertEqual(N,512+4*R-8*int(mode))
            self.assertEqual(c,124+R+8-2*int(mode))
            self.assertEqual(counts['Ge'],4*N)
            self.assertEqual(counts['Se'],8*N+(4*n+4)*c+32*int(mode))

    def test_nonconvex_multiport_contacts(self):
        for remove in [set(),{30},{30,94}]:
            g,N,c=build(128,4,[30,94],12,remove,lambda j:[5,10][j%2])
            g.check()
            check_gap(g)

    def test_all_small_cap_turns(self):
        for n in range(11):
            g,N,c=build(4,4,[],0,set(),lambda k:n)
            counts=g.check()
            check_gap(g)
            self.assertEqual(counts['Se'],8*N+(4*n+4)*c)

    def test_tetrahedral_directions(self):
        for u,v in combinations(U,2):
            self.assertEqual(mm(u,v),8)
            self.assertEqual(mm(u,(0,0,0)),3)
            self.assertEqual(2*u[0]*v[0]+2*u[1]*v[1]+u[2]*v[2],-1)


if __name__=='__main__':
    unittest.main()
