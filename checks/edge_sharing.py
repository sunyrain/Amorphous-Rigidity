"""Geometric and algebraic checks for the switching edge-sharing (ES) strip."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import math, random, unittest
try:
    from .ladder import ladder
    from .selenium import rank
    from .shear_range import rates
except ImportError:
    from ladder import ladder
    from selenium import rank
    from shear_range import rates

H=math.sqrt(2/3)
C=math.sqrt(1/3)
A=1.5*H-C
B=math.sqrt(1-A*A)
Z=H/2-C
F=(1,0),(13/18,math.sqrt(155)/18)


class Cluster:
    def __init__(self):
        self.p={}
        self.s={}
        self.edges=defaultdict(set)
    def add(self,name,p,s='Se'):
        assert name not in self.p
        self.p[name]=p
        self.s[name]=s
        return name
    def link(self,x,y):
        assert x!=y and y not in self.edges[x]
        self.edges[x].add(y); self.edges[y].add(x)
    def walk(self,l,r,middle):
        for a in middle:
            self.link(l,a); l=a
        self.link(l,r)
    def check(self):
        data=Counter()
        for i,s in self.s.items():
            assert len(self.edges[i])==(4 if s=='Ge' else 2),(i,s,self.edges[i])
            data[s]+=1
            for j,k in combinations(self.edges[i],2):
                cosine=1-math.dist(self.p[j],self.p[k])**2/2
                ang=math.degrees(math.acos(cosine))
                assert 80<ang<116,(i,j,k,ang)
                data[(s,round(ang,3))]+=1
        # Any violating pair has to lie in two identical or adjacent boxes.
        boxes=defaultdict(list)
        sep=10.0
        closest=None
        for i,p in self.p.items():
            key=tuple(math.floor(x/2) for x in p)
            for a,b,c in product((-1,0,1),repeat=3):
                for j in boxes.get((key[0]+a,key[1]+b,key[2]+c),()):
                    d=math.dist(p,self.p[j])
                    if j in self.edges[i]:
                        assert abs(d-1)<1e-8,(i,j,d)
                    elif d<sep:
                        sep=d
                        closest=i,j
            boxes[key].append(i)
        for i,adj in self.edges.items():
            for j in adj:
                assert abs(math.dist(self.p[i],self.p[j])-1)<1e-8
        assert sep>1.29,(sep,closest,self.p[closest[0]],self.p[closest[1]])
        return sep,data

    def chain_counts(self):
        pairs=Counter()
        nn=Counter()
        for i,s in self.s.items():
            if s!='Ge':continue
            for j in self.edges[i]:
                prev=i
                ell=0
                while self.s[j]=='Se':
                    ell+=1
                    nex,=self.edges[j]-{prev}
                    prev,j=j,nex
                assert i!=j
                nn[ell]+=1
                if ell==1:pairs[i,j]+=1
        assert all(x%2==0 for x in nn.values())
        assert set(pairs.values())<={1,2}
        return Counter({l:v//2 for l,v in nn.items()}),sum(v for v in pairs.values() if v==2)//2

    def modes(self):
        # Generic square-graph rank with free boundary on the two boards.
        pairs=set()
        keys=list(self.p)
        rng=random.Random(56789)
        pts={i:[rng.randrange(0,99991) for _ in range(3)] for i in keys}
        for i,adj in self.edges.items():
            for j in adj:pairs.add(frozenset([i,j]))
            for j,k in combinations(adj,2):pairs.add(frozenset([j,k]))
        idx={x:i for i,x in enumerate(keys)}
        rows=[{3*idx[w]+j:t*(pts[u][j]-pts[v][j]) for w,t in [(u,1),(v,-1)]
              for j in range(3)} for u,v in pairs]
        return 3*len(keys)-rank(rows)


def construct(u,v,off=False):
    """u blocks of four dimers, v single-Se steps, two end transitions."""
    assert u>0 and v>=3
    R=5*u+v+2
    c=Cluster()
    # Use both actual four-row Ge headers from the ordinary narrow strip.
    ref,_=ladder([(0,0)],10)
    left=61
    for y0,side in [(0,0),(22,1)]:
        omit={(60,y0+1-2*side,-1),(62,y0+1-2*side,-1)}
        stack=[(60,y0,0)]
        while stack:
            p=stack.pop()
            if p in c.p or p in omit:continue
            a,b,t=p
            c.add(p,(H*(a-left),H*(b+2*(R-10)*side),C*t),ref.s[p])
            stack.extend(ref.e[p])
    for p in c.p:
        for q in ref.e[p]:
            if q in c.p and p<q:c.link(p,q)
    y=3*H
    orient=0
    def arr(r,ang,level,normal=False):
        cs,sn=F[ang]
        if normal:cs,sn=-sn,cs
        return (r*cs,level,Z+r*sn)
    def row(j,ang,y):
        for s in (-1,1):
            c.add(('g',j,s),arr(s*A,ang,y),'Ge')
        for s in (-1,1):
            b=c.add(('r',j,s),arr(s*B,ang,y,True))
            for i in (-1,1):c.link(b,('g',j,i))
    row(0,orient,y)
    seq=['d']*(2*u)+['s']*v+['d']*(2*u)
    if off:
        start=2*u+(v-3)//2
        seq[start:start+3]=['off']
    for j,kind in enumerate(seq):
        step={'off':6,'s':2,'d':2.5}[kind]
        out=orient^(kind=='d')
        row(j+1,out,y+step*H)
        for s in (-1,1):
            if kind=='d':
                m=[arr(s*1.5*H,orient,y+H),arr(s*1.5*H,out,y+1.5*H)]
            else:
                m=[arr(s*(A+(k%2)*C),orient,y+k*H) for k in range(1,step)]
            c.walk(('g',j,s),('g',j+1,s),
                   [c.add(('L',j,s,k),p) for k,p in enumerate(m)])
        orient=out
        y+=step*H
    assert not orient and abs(y-(2*(R+1)-3)*H)<1e-9
    for j,t,r,q in [(0,1,0,0),(len(seq),-1,22,2*H*(R+1))]:
        for s in (-1,1):
            m=[(s*H,q+t*H,-C),(s*1.5*H,q+t*2*H,Z)]
            c.walk((left+s,r,0),('g',j,s),
                   [c.add(('cap',s,j,k),p) for k,p in enumerate(m)])
    return c

def ledger(u,v,m,D,R0,h,e,i,es,wide):
    # es and wide are probabilities among real requests, not among all rods
    R=5*u+v+2
    H0,L=m*h,128*(D*m*m*e+m*h)
    t0=(m-1)*h
    n=m*m*e
    r=Q(i,e)
    tot=n+t0
    BE=es*n
    BW=wide*n
    BN=n-BE-BW
    N=R*BN-2*r*BN+R0*t0
    W=(R-2*r)*BW
    T=(4*u+v+1-2*r)*BE
    g=4*L+2*(N+W+T)
    U=N-4*(BN+t0)
    a=Counter({1:7*L-4*H0-8*BW,3:4*H0+L-2*tot+6*BW,9:2*BW})
    a[1]+=3*N+2*(BN+t0)-2*r*BN
    a[3]+=4*(BN+t0)
    a[1]+=2*W+2*BW-2*r*BW
    a[3]+=2*W
    a[1]+=2*T+(2*v-6*r)*BE
    a[2]+=2*(4*u+2)*BE
    a[5]+=2*r*n
    b5=sum(l*k for l,k in a.items())+5*U
    return g,a,2*T,U,b5


def calibrate(args,q=Q(347,1000),phi=Q(8,100)):
    u,v,m,D,R0,h,e,i=args
    r=Q(i,e)
    n=m*m*e
    t=4*u+v+1-2*r
    g0=ledger(*args,0,0)[0]
    es=2*phi*g0/(n*(t+4*phi*(u+1)))
    g,a,*_=ledger(*args,es,0)
    wide=(a[1]-4*q*g)/(n*(5*u+v+10-2*r))
    return es,wide


def dose(args,es,wide,x):
    g,a,nES,U,b5=ledger(*args,es,wide)
    J=g*(1/x-1)-b5
    L=5+J/U
    a[5]+=U-abs(J)/2
    a[7 if J>=0 else 3]+=abs(J)/2
    return g,a,nES,L,x/g*(max(J,0)+4*a[9])


class EdgeSharing(unittest.TestCase):
    def test_mixed_chains(self):
        for u,v,off in product([1,4,17],[3,5,12],[0,1]):
            c=construct(u,v,off)
            sep,d=c.check()
            self.assertAlmostEqual(sep,2*A)
            self.assertEqual(d['Ge',99.309],2*(4*u+v+1-2*off))
            self.assertEqual(d['Se',80.691],d['Ge',99.309])
            self.assertEqual(d['Se',97.869],16*u)
            self.assertEqual(d['Se',115.529],8)
            n,nes=c.chain_counts()
            ge,expected,nES,U,b5=ledger(u,v,1,1,10,2,1,off,Q(1),Q(0))
            # construct() uses a single port per end. A bundle also reserves
            # two unused blocks (128 columns) on each end for layer turns.
            self.assertEqual(ge-4*256,d['Ge'])
            expected[1]-=7*256
            expected[3]-=256
            self.assertEqual(n,+expected)
            self.assertEqual(nES,nes)
            self.assertEqual(U,0)

    def test_rank_at_break(self):
        for off in (0,1):
            c=construct(4,4,off)
            self.assertEqual(c.modes(),6+6*off)

    def test_targets(self):
        h,e,i=rates(Q(101,3),Q(383,7))
        for t,D in product([8000,40000,4000000],[1,11]):
            args=(17*t,12*t,501,D,1002,h,e,i)
            es,wide=calibrate(args)
            self.assertTrue(0<wide<1-es<1)
            for x in (Q(189,1000),Q(19,100),Q(1,5),Q(31,150),Q(11,50)):
                g,a,nES,L,f0=dose(args,es,wide,x)
                self.assertEqual(sum(a.values()),2*g)
                self.assertEqual(sum(l*v for l,v in a.items()),g*(1/x-1))
                self.assertEqual(x/g*sum(max(0,l-5)*v for l,v in a.items()),f0)
                self.assertGreaterEqual(f0+5*x-1,x/g*nES)
                self.assertTrue(3<L<7)
                self.assertTrue(min(a.values())>=0)
                if x==Q(1,5):
                    self.assertEqual(nES/(4*g),Q(8,100))
                    self.assertEqual(a[1]/(4*g),Q(347,1000))
                    if t>=4000000:
                        self.assertLess(abs(f0-Q(46,625)),Q(1,10000))
                        for k,v in [(1,694),(2,136),(3,0),(5,78),(7,92),(9,0)]:
                            self.assertLess(abs(a[k]/(2*g)-Q(v,1000)),Q(1,10000))


if __name__=='__main__':
    unittest.main()
