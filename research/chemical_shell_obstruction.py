"""Real-space lower certificate and the measured two-window upper bound.

The optimization is over any legal stacking of the four layer types, any
assignment of their seven states (even correlated), and three arbitrary
radial laws of pair displacements. Numerical search is unnecessary for
verification. All acceptance decisions use integers or fractions.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial,isqrt
if __package__:
    from . import chemical_shell_geometry as sg, chemical_shell as sh
else:
    import chemical_shell_geometry as sg, chemical_shell as sh
d=sg.d
A=sh.A
B,C,L=F('6.85'),F('7.45'),F('1.1')
GRID=2000
RAD=480
STEP=6
CUT=12
Q=10**10
W=10**15
E=270*Q//10**6
ST=sg.STATES
LET='DRUT'
IDS={a:tuple(i for i,k in enumerate(ST) if k.startswith(a)) for a in LET}
N=tuple(len(d.slot_names(s)) for s in ST)
REF={a:ST.index(s) for a,s in zip(LET,('D6','R6','U5','T3'))}
PRICES=(-420,-270,-305,-287)  # per type, tenths
ADJ=sg.ADJ


@lru_cache(None)
def data():
    p,w=sh.aperture(B)
    z,y=sh.aperture(C)
    co=tuple((a-L*u,r+L*v)for (a,r),(u,v)in zip(w,y))
    assert all(a+e<0 for a,e in co[:6])
    total,err,miss,dens=sh.data(p-L*z,co)
    assert total<F('-2.513009')
    assert err<F('.036412') and miss<F('.011981') and dens<F('.001900')
    demo=sh.cubic_contrast(B,C,L)
    assert demo<1295000
    return total,err,miss,dens,demo


def upper(tau=3,M=5*10**6):
    data()
    assert min(tau,M)>=0
    return (F('-2.513009')+F('.036412')*tau+F('.011981')+F('.001900')
            +F(M,sh.VOLUME))


def tail():
    v=F('11.75')
    u=L*(sh.packing(v,C)+sh.packing(v,-C))
    assert u<F('.007372')
    return u


def base(n):
    """Values of sinc^4(j A / GRID) in units of 1/W."""
    D=10**25
    y=A/GRID
    s=sum((-1)**i*y**(2*i+1)/factorial(2*i+1)for i in range(6))
    c=sum((-1)**i*y**(2*i)/factorial(2*i)for i in range(7))
    assert y**13/factorial(13)<F(1,100*D)
    s,c=round(s*D),round(c*D)
    a,b=0,D
    u=[W]
    assert n<=40000
    for j in range(1,n+1):
        a,b=(a*c+b*s)//D,(b*c-a*s)//D
        u.append(W*(a*y.denominator)**4//(D*y.numerator*j)**4)
    return tuple(u)


@lru_cache(None)
def grid():
    assert (GRID*B).denominator==(GRID*C).denominator==1
    i,j=int(B*GRID),int(C*GRID)
    last=CUT*GRID+RAD+1
    u=base(last+j)
    g=[]
    for k in range(last+1):
        g.append(10*(u[abs(k-i)]+u[k+i])-11*(u[abs(k-j)]+u[k+j]))
    # Six times the integral of x times the linear interpolant.
    p=[0]
    for k in range(last):
        p.append(p[-1]+(3*k+1)*g[k]+(3*k+2)*g[k+1])
    return g,p


def budget():
    assert F(RAD,GRID)==F('.24') and RAD%STEP==0
    assert (2*(1+L))**2*4*A*A/3<30**2
    assert 2*(1+L)*4*A*A/3<194
    assert 194+30/F('2.10')<210
    e=(F(194+210+210*STEP**2,8*GRID**2)+30*F('3.001e-7')
       +F('1e-12')+F(3,Q))
    assert e<F(E,Q)
    return e


def kernel(i,t,g,p):
    """Floor at grid radius i and displacement length t (grid units)."""
    if not t:
        return Q*g[i]//(10*W)
    return Q*(p[i+t]-p[i-t])//(12*i*t*10*W)


def interpolant(dists,t,g,p):
    step=sg.H//GRID
    out=[]
    for i,r in dists:
        a=kernel(i,t,g,p)
        b=kernel(i+1,t,g,p)
        out.append(((step-r)*a+r*b)//step-E)
    return out


def legal(h,a,b):
    if h==0:return a==b
    if h==1:return (a,b)in ADJ
    if h==-1:return (b,a)in ADJ
    return True


def box(T,X):
    vol=d.det3(*T)
    limits=[]
    for j in range(3):
        v=d.cross(T[j-2],T[j-1])
        w=[d.dot(v,q)for q in X.values()]
        span=max(w)-min(w)
        k=0
        while k*vol<=span or (k*vol-span)**2<=(sg.H*CUT)**2*d.dot(v,v):k+=1
        limits.append(k-1)
    return tuple(limits)


@lru_cache(None)
def geometry():
    T,X=sg.load()
    assert sg.H%GRID==0
    P={sg.canonical(k):v for k,v in X.items()}
    keys=sorted(P)
    slots=[sorted(keys.index(sg.canonical(k)) for k in d.slot_names(s)) for s in ST]
    assert tuple(map(len,slots))==N and N==(14,9,10,11,10,11,10)
    assert all(len(set(e))==len(e) for e in slots)
    diag=[[]for _ in range(3)]
    terms=[[]for _ in range(3)]
    dists={}
    rmax=box(T,X)
    assert max(rmax)<8
    # Avoid dependence on the floating point order of any distance.
    typ=[int(d.ge(k)) for k in keys]
    assert [sum(typ[j]for j in e)for e in slots]==[3,2,2,2,2,2,2]
    for a in product(*(range(-u,u+1)for u in rmax)):
        if a<d.ZERO:continue
        move=d.move(T,a)
        lookup={}
        for i,k in enumerate(keys):
            for j,l in enumerate(keys):
                if a==d.ZERO and i>=j:continue
                v=d.sub(d.add(P[l],move),P[k])
                q=d.dot(v,v)
                if q<=(CUT*sg.H)**2:
                    lookup[i,j]=q
        if not lookup:continue
        def ids(x,y):
            z=[[],[],[]]
            for i in x:
                for j in y:
                    if (i,j) not in lookup:continue
                    q=lookup[i,j]
                    assert q*10**6>(2349*sg.H)**2
                    key=divmod(isqrt(q),sg.H//GRID)
                    p=dists.setdefault(key,len(dists))
                    z[typ[i]+typ[j]].append(p)
            return z
        if a==d.ZERO:
            for x in slots:
                for k,q in enumerate(ids(x,x)):diag[k].append(q)
            continue
        h=a[1]
        for b,c in product(LET,repeat=2):
            if not legal(h,b,c):continue
            r,s=IDS[b],IDS[c]
            z={(i,j):ids(slots[i],slots[j])for i in r for j in s}
            for k in range(3):
                u={ij:v[k]for ij,v in z.items()}
                if not any(u.values()):continue
                assert abs(h)<=3
                terms[k].append((h,b,c,r,s,u))
    return tuple(dists),diag,terms,rmax


def split(values,diag,terms):
    """Pay twice each unordered pair to its two ends. Units of 1/Q."""
    p=defaultdict(int)
    for i,entries in enumerate(diag):
        p[0,i,ST[i][0]]+=2*sum(values[x] for x in entries)
    for h,b,c,r,s,u in terms:
        m={ij:sum(values[v]for v in z)for ij,z in u.items()}
        e,f=REF[b],REF[c]
        for i in r:
            p[h,i,c]+=m[i,f]+min(m[i,j]-m[e,j]for j in s)
        for j in s:
            p[-h,j,b]+=m[e,j]+min(m[i,j]-m[i,f]for i in r)
    return p


@lru_cache(None)
def words():
    seq=list(LET)
    for _ in range(6):
        seq=[w+c for w in seq for c in LET if(w[-1],c)in ADJ]
    assert len(seq)==388
    return tuple((w,i)for w in seq for i in IDS[w[3]])


def site_cost(tab):
    return [sum(tab[j-3,i,b]for j,b in enumerate(w)) for w,i in words()]


@lru_cache(None)
def minima():
    budget()
    dist,diag,terms,rmax=geometry()
    g,p=grid()
    opt=[]
    for t in range(0,RAD+1,STEP):
        v=interpolant(dist,t,g,p)
        new=[site_cost(split(v,di,te)) for di,te in zip(diag,terms)]
        if not opt:opt=new
        else:
            for a,row in zip(opt,new):
                for j,x in enumerate(row):
                    if x<a[j]:a[j]=x
    return tuple(map(sum,zip(*opt)))


def label(cost):
    """Shortest-path labels. A successful check proves every cycle bound."""
    adj={}
    assert len(words())==len(cost)
    for (w,i),u in zip(words(),cost):
        # P_a in tenths, price per atom 2; the units in cost are 2Q.
        v=u-2*Q*(20*N[i]+PRICES[LET.index(w[3])])//10
        key=(w[:-1],w[1:])
        adj[key]=min(adj.get(key,v),v)
    y={i:0 for e in adj for i in e}
    assert len(y)==176
    for _ in range(len(y)):
        change=False
        for (a,b),v in adj.items():
            if y[b]>y[a]+v:
                y[b]=y[a]+v
                change=True
        if not change:break
    assert not change
    assert all(v>=y[b]-y[a] for (a,b),v in adj.items())
    return y


def lower():
    label(minima())
    p=sum(Counter(sg.ORDER)[a]*v for a,v in zip(LET,PRICES))
    return 4+F(2*p,10*11250)-tail()


def report():
    print('geometry',sg.verify())
    print('data',list(map(float,data())))
    print('budget',float(budget()))
    r,z,e,k=geometry()
    print('box, radii, interactions, word-states',k,len(r),list(map(len,e)),len(words()))
    print('upper bounds',[(tau,M,float(upper(tau,M)))for tau,M in
          [(1,10**6),(3,5*10**6),(5,10**7),(10,2*10**7)]])
    print('model lower bound',float(lower()))


if __name__=='__main__':report()
