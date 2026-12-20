"""Reproducible outward-rounded proof of the mixed edge-sharing (ES) cells.

No optimization or external data are used in this certificate. The only arithmetic
primitives below are integer addition, multiplication, floor division and isqrt.
"""
from math import isqrt
from fractions import Fraction as Q
from itertools import combinations, product
from collections import Counter
import unittest
try:
    from .edge_sharing import Cluster
    from .ladder import ladder
    from .shear_range import rates
except ImportError:
    from edge_sharing import Cluster
    from ladder import ladder
    from shear_range import rates


S=10**24


class I:
    """Closed enclosure. Endpoints stored in units 1/S. Operators are outward."""
    __slots__=('lo','hi')
    def __init__(self,lo,hi):
        assert isinstance(lo,int) and isinstance(hi,int) and lo<=hi
        self.lo,self.hi=lo,hi
    def __repr__(self):
        return f"[{self.lo}/S,{self.hi}/S]"
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,b):
        b=wrap(b)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __sub__(self,b):
        return self+(-wrap(b))
    def __rsub__(self,b):
        return wrap(b)+(-self)
    def __mul__(self,b):
        b=wrap(b)
        p=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return I(min(p)//S,-((-max(p))//S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=wrap(b)
        assert b.lo>0
        return self*I(S*S//b.hi,-((-S*S)//b.lo))
    def __rtruediv__(self,b):
        return wrap(b)/self
    def inside(self,a,b):
        return self.lo>S*a and self.hi<S*b
    def midpoint(self):
        return (self.lo+self.hi)/(2*S)


def wrap(x):
    if isinstance(x,I):return x
    if isinstance(x,int):return I(S*x,S*x)
    if isinstance(x,Q):return I((S*x)//1,-((-S*x)//1))
    raise TypeError(type(x))


def root(x):
    x=wrap(x)
    assert x.lo>=0
    return I(isqrt(x.lo*S),isqrt(x.hi*S)+1)


def vec(*vs):
    return tuple(sum(t) for t in zip(*vs))


def mul(t,v):
    return tuple(t*x for x in v)


def sub(x,y):
    return vec(x,mul(-1,y))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def sq(x):
    return dot(x,x)


def reflect_y(p,height):
    return (p[0],height-p[1],p[2])


h=root(Q(2,3))
c=root(Q(1,3))
a=3*h/2-c
b=root(1-a*a)
z0=h/2-c
X=(1,0,0)
Y=(0,1,0)
Z=(0,0,1)
e=(Q(4,5),0,Q(3,5))
w=(Q(-3,5),0,Q(4,5))
hs,hl,hm,eta=Q(825,1000),Q(65,100),Q(735,1000),Q(-55,100)
cs,cl,cm=[root(1-t*t) for t in (hs,hl,hm)]
st=(hl+hm-hs)/(2*a)
ct=root(1-st*st)
d=hs+hl+hm
front={1:(Q(875,1000),Q(-225,1000)),-1:(Q(69,100),Q(-13,100))}
back={1:(Q(77,100),Q(7,100)),-1:(Q(825,1000),Q(0))}


def tilted_g(side,j):
    return vec(mul(side*a*ct,e),mul(d*j+side*(-1)**j*a*st,Y))


def end_points(side):
    l,z=front[side]
    P=(side*(a+root(1-l*l-z*z)),l,z)
    l,z=back[side]
    Qp=vec(tilted_g(side,0),mul(side*root(1-l*l-z*z),e),mul(-l,Y),mul(z,w))
    return P,Qp


def shift():
    t=[sub(q,p) for p,q in (end_points(1),end_points(-1))]
    r=mul(Q(1,2),vec(*t))
    delta=mul(Q(1,2),sub(*t))
    v=sub(Y,mul(dot(delta,Y)/sq(delta),delta))
    return sub(mul(root((1-sq(delta))/sq(v)),v),r)


O=shift()


def row(g,name,origin,ax,normal,tilt=None):
    for s in (-1,1):
        rel=mul(s*a,ax) if tilt is None else tilted_g(s,tilt)
        g.add((name,'g',s),vec(origin,rel),'Ge')
    for s in (-1,1):
        p=g.add((name,'r',s),vec(origin,mul(s*b,normal),
                                  mul(0 if tilt is None else d*tilt,Y)))
        for u in (-1,1):
            g.link(p,(name,'g',u))


def make(r=5,off=False):
    # Four single-Se steps at each end. A three-step segment on the left can
    # be replaced by two independent five-Se chains.
    assert r>=3 and r%2==1
    g=Cluster()
    base=(0,11*h,z0)
    origin=vec(base,O)
    height=2*origin[1]+r*d
    for j in range(r+1):
        row(g,j,origin,e,w,j)
        if j==0:continue
        s=(-1)**(j-1)
        short=vec(g.p[j-1,'g',s],mul(s*cs,e),mul(hs,Y))
        g.walk((j-1,'g',s),(j,'g',s),[g.add((j,'s'),short)])
        p=vec(g.p[j-1,'g',-s],mul(-s*cl,e),mul(hl,Y))
        q=vec(p,mul(-s*cm*eta,e),mul(hm,Y),mul(s*cm*root(1-eta*eta),w))
        t=vec(p,mul(2*hm,Y))
        g.walk((j-1,'g',-s),(j,'g',-s),[g.add((j,'l',i),p0)
                                            for i,p0 in enumerate((p,q,t))])

    return add_boards(g,height,off,base,origin,r)


def add_boards(g,height,off,base,origin,r,dimers=False):
    ref,_=ladder([(0,0)],10)
    for end in (0,1):
        y0=22*end
        def transform(p):
            return reflect_y(p,height) if end else p
        omit={(60,y0+1-2*end,-1),(62,y0+1-2*end,-1)}
        stack=[(60,y0,0)]
        # Actual two 64-column headers. Reached by a graph search terminating
        # at the two reserved ports. No ideal open valences remain afterwards.
        while stack:
            raw=stack.pop()
            if raw in g.p or raw in omit:continue
            x,y,z=raw
            g.add(raw,transform((h*(x-61),h*(y-y0)*(1-2*end),c*z)),ref.s[raw])
            stack.extend(ref.e[raw])
        for p in ref.s:
            if p not in g.p:continue
            for q in ref.e[p]:
                if q in g.p and p<q and q not in g.edges[p]:
                    g.link(p,q)
        indices=[0] if dimers else ([0,3,4] if off and not end else [0,1,2,3,4])
        if not dimers:
            for j in indices:
                row(g,(end,j),transform((0,(3+2*j)*h,z0)),X,Z)
        for s in (-1,1):
            if not dimers:
                P,Qp=end_points(s)
                g.walk(((end,4),'g',s),(r if end else 0,'g',s),
                       [g.add((end,'transfer',s,k),transform(p))
                        for k,p in enumerate((vec(base,P),vec(origin,Qp)))])
            g.walk((61+s,y0,0),((end,0),'g',s),
                   [g.add((end,'head',s,k),transform(p)) for k,p in enumerate(
                       [(s*h,h,-c),(s*3*h/2,2*h,z0)])])
            for i,j in zip(indices,indices[1:]):
                pts=[(s*(a+(k%2)*c),(3+2*i+k)*h,z0) for k in range(1,2*(j-i))]
                g.walk(((end,i),'g',s),((end,j),'g',s),
                       [g.add((end,'S',i,s,k),transform(p)) for k,p in enumerate(pts)])
    return g,height


def make_dimer(off=False):
    # A two-step period of alternating twist, then four straight steps,
    # then the same even number of twists leading into the other plate.
    g=Cluster()
    seq=['D']*4+(['off','S'] if off else ['S']*4)+['D']*4
    r=len(seq)
    ax=[X,(Q(13,18),0,root(155)/18)]
    normal=[Z,(-root(155)/18,0,Q(13,18))]
    y=3*h
    rot=0
    left=(0,0)
    row(g,left,(0,y,z0),X,Z)
    for j,m in enumerate(seq):
        turn=rot^(m=='D')
        right=(1,0) if j+1==r else j+1
        step={'S':2,'D':Q(5,2),'off':6}[m]
        row(g,right,(0,y+step*h,z0),ax[turn],normal[turn])
        for s in (-1,1):
            if m=='D':
                points=[vec((0,y+h,z0),mul(s*(a+c),ax[rot])),
                        vec((0,y+3*h/2,z0),mul(s*(a+c),ax[turn]))]
            else:
                assert rot==0
                points=[(s*(a+(k%2)*c),y+k*h,z0) for k in range(1,step)]
            g.walk((left,'g',s),(right,'g',s),
                   [g.add(('D',j,s,k),p) for k,p in enumerate(points)])
        y+=step*h
        left=right
        rot=turn
    assert rot==0
    return add_boards(g,y+3*h,off,None,None,r,True)


def certify(g):
    """Use outward enclosures before comparisons, including the spatial index."""
    boxes={}
    thresholds={'Ge':(Q(-57,100),Q(-8,100)),
                'ES':(Q(15,100),Q(17,100)),
                'Se':(Q(-46,100),Q(-6,100))}
    numbers=Counter()
    for i,position in g.p.items():
        pp=tuple(map(wrap,position))
        # A point is indexed by its lower endpoint with a proven width <1/100.
        # Cells with a missing index difference of at least two are separated
        # by at least 2 - 1/100 in one coordinate.
        assert all(t.hi-t.lo<S//100 for t in pp)
        key=tuple(t.lo//(2*S) for t in pp)
        for delta in product((-1,0,1),repeat=3):
            k=tuple(u+v for u,v in zip(key,delta))
            for j in boxes.get(k,()):
                if j in g.edges[i]:continue
                d2=sq(sub(pp,g.p[j]))
                assert d2.lo>Q(129,100)**2*S,(i,j,d2)
                numbers['nonbond']+=1
        boxes.setdefault(key,[]).append(i)
        adj=g.edges[i]
        assert len(adj)==(4 if g.s[i]=='Ge' else 2)
        for j in adj:
            d2=sq(sub(pp,g.p[j]))
            assert d2.inside(1-Q(1,10**14),1+Q(1,10**14)),(i,j,d2)
        for j,k in combinations(adj,2):
            s=g.s[i]
            if s=='Se' and g.s[j]==g.s[k]=='Ge' and len(g.edges[j]&g.edges[k])==2:
                s='ES'
            u,v=sub(g.p[j],pp),sub(g.p[k],pp)
            coeff=dot(u,v)/root(sq(u)*sq(v))
            assert coeff.inside(*thresholds[s]),(i,j,k,s,coeff)
            numbers[s]+=1
    return numbers


def schedule(multiple):
    # A rigorous odd choice up to one integer from the correct axial span.
    u=4*multiple
    R=5*u+6
    need=((R+1)*2*h-2*(11*h+O[1]))/d
    r=2*(need.lo//(2*S))+1
    assert (need-r).inside(-2,2)
    return R,4*u+5,r+11,r


def stats(t,m,D,R0,h0,e0,off,pD,pF):
    R,nd,nf,r=schedule(t)
    boards,L=m*h0,128*(D*m*m*e0+m*h0)
    b=m*m*e0
    u0=(m-1)*h0
    q=Q(off,e0)
    bd,bf=b*pD,b*pF
    bn=b-bd-bf
    tn=(R-2*q)*bn+R0*u0
    td=(nd-2*q)*bd
    tf=(nf-2*q)*bf
    g=4*L+2*(tn+td+tf)
    U=tn-4*(bn+u0)
    a=Counter({1:7*L-4*boards,3:4*boards+L-2*(b+u0)})
    a[1]+=3*tn+2*(bn+u0)-2*q*bn
    a[3]+=4*(bn+u0)
    a[1]+=2*(td+tf)+(8-6*q)*bd+(16+r-6*q)*bf
    a[2]+=2*(16*t+2)*bd+8*bf
    a[3]+=r*bf
    a[5]+=2*b*q
    b5=sum(k*j for j,k in a.items())+5*U
    return g,a,2*(td+tf),U,b5


def mark_probabilities(args,phi=Q(8,100),tri=Q(347,1000)):
    def eq(p1,p2):
        g,n,nes,_,_=stats(*args,p1,p2)
        return (nes-4*phi*g,n[1]-4*tri*g)
    x,y=eq(0,0)
    u,v=sub(eq(1,0),(x,y))
    w,z=sub(eq(0,1),(x,y))
    return ((w*y-x*z)/(u*z-v*w),(v*x-u*y)/(u*z-v*w))


def measured(args,labels,x):
    g,n,nes,U,b5=stats(*args,*labels)
    J=g*(1/x-1)-b5
    n[5]+=U-abs(J)/2
    n[7 if J>=0 else 3]+=abs(J)/2
    return g,n,nes,5+J/U,x*max(0,J)/g


class Mixed(unittest.TestCase):
    def test_algebraic_certificate(self):
        for off in (False,True):
            gd,span=make_dimer(off)
            self.assertEqual(certify(gd)["ES"],2*(13-2*off))
            self.assertTrue((span/(2*h)).inside(Q(1699,100),Q(1701,100)))
            g,height=make(5,off)
            info=certify(g)
            n,m=g.chain_counts()
            self.assertEqual(info['ES'],m)
            self.assertEqual(m,2*(16-2*off))
            self.assertEqual(n,Counter({1:941-10*off,2:8,3:139,5:2*off}) if off
                             else Counter({1:941,2:8,3:139}))
            self.assertGreater(info['nonbond'],10000)

    def test_rank(self):
        for off in (False,True):
            g,height=make(5,off)
            self.assertEqual(g.modes(),6+6*off)

    def test_counts_and_tightness(self):
        for t,D in product([10**5,10**6,10**8],[1,11,41]):
            h0,e0,i=rates(Q(4,7),Q(8,3))
            args=(t,1001,D,1002,h0,e0,i)
            p,q=mark_probabilities(args)
            self.assertTrue(p>0 and q>0 and p+q<1)
            for off,x in [(i,Q(1,5)),(0,Q(11,50)),(e0,Q(19,100)),(e0/2,Q(31,150))]:
                g,n,nes,L,f=measured(args[:-1]+(off,),(p,q),x)
                self.assertTrue(3<L<7 and min(n.values())>=0)
                self.assertEqual(sum(n.values()),2*g)
                self.assertEqual(sum(l*k for l,k in n.items()),g*(1/x-1))
                self.assertEqual(f,2*x*n.get(7,0)/g)
                self.assertGreater(f+5*x-1,x*nes/g)
                if x==Q(1,5):
                    self.assertEqual(n[1]/(4*g),Q(347,1000))
                    self.assertEqual(nes/(4*g),Q(8,100))
                    self.assertGreater(f,Q(64,1000))
                    if t==10**8:
                        self.assertLess(f-Q(64,1000),Q(1,100000))
                        for l,k in [(1,694),(2,112),(3,24),(5,90),(7,80)]:
                            self.assertLess(abs(n[l]/(2*g)-Q(k,1000)),Q(1,100000))


if __name__=='__main__':
    unittest.main()
