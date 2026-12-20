"""Rational checks for the two critical diamond networks (Theorem 82).

Four-branch equilibrium, compatibility, six-variable implicit solution,
Bloch determinant, cell stresses, nearly planar crossing planes.
"""
from fractions import Fraction as F
from itertools import product, combinations
from functools import lru_cache

if __package__:
    from . import diamond_geometry as d
else:
    import diamond_geometry as d

Z = (0,0,0)
E = d.OFF[1:]
TOL = F(1,10**6)
CSEED = ((179319895,119388018,98792087),
         (228225387,37311432,51865495),(421127502,128249910,150577031),
         (214980525,94439672,-32148440), (268920556,-29019630,160395772),
         (430522893,141217010,149030421))
COMBOS = ((1,2,3),(2,-1,3))


def scale(c,a):
    return tuple(c*x for x in a)


def matrix(a):
    return tuple(tuple(row) for row in a)


def T(a):
    return matrix(zip(*a))


def lin(a,b):
    return tuple(d.dot(r,b) for r in a)


def red(a):
    """Exact elimination; also return determinant when square."""
    m=[list(map(F,row)) for row in a]
    nrow,ncol=len(m),len(m[0])
    pivots=[]
    det=F(1)
    for j in range(ncol):
        i=len(pivots)
        if i==nrow:
            break
        h=next((s for s in range(i,nrow) if m[s][j]),None)
        if h is None:
            continue
        if h!=i:
            m[i],m[h]=m[h],m[i]
            det=-det
        v=m[i][j]
        det*=v
        m[i]=[a/v for a in m[i]]
        for k in range(nrow):
            if k==i or not m[k][j]:
                continue
            c=m[k][j]
            m[k]=[s-c*t for s,t in zip(m[k],m[i])]
        pivots.append(j)
    return matrix(m),tuple(pivots),det if len(pivots)==nrow==ncol else F(0)


def null(a):
    m,pivots,_=red(a)
    n=len(a[0])
    basis=[]
    for j in range(n):
        if j in pivots:
            continue
        y=[F(0)]*n
        y[j]=F(1)
        for i,h in enumerate(pivots):
            y[h]=-m[i][j]
        assert not any(lin(a,y))
        basis.append(tuple(y))
    return tuple(basis)


def hinges(legs):
    return tuple(d.cross(p,q)+d.sub(q,p) for p,q in zip(legs,legs[1:]))


def seedpath(i,m,seed=CSEED):
    start=m*(m-1)//2
    return [Z]+[d.transform(i,p) for p in seed[start:start+m]]+[d.transform(i,(d.D,)*3)]


def geom(i,seed=None):
    return tuple(scale(F(1,d.S),v) for v in seedpath(i,2,d.SEEDS['all'] if seed is None else seed))


def equilibria(seed=None):
    eq=[]
    for i in range(4):
        for h in hinges(geom(i,seed)):
            eq.append((0,)*(6*i)+h+(0,)*(18-6*i))
    eq.extend(tuple(int(k%6==j) for k in range(24)) for j in range(6))
    for j in range(3):
        eq.append(tuple(d.cross(geom(i)[-1],v)[j] if k<3 else 0
                        for i in range(4) for k,v in enumerate(E+E)))
    return matrix(eq)


def jacobian(legs,w):
    _,p,q,b=legs
    f,m=w[:3],w[3:]
    return (m+Z, d.sub(d.cross(q,f),m)+d.sub(m,d.cross(p,f)),
            Z+d.sub(d.cross(b,f),m))


def torque_about(w,origin):
    return w[:3]+d.sub(w[3:],d.cross(origin,w[:3]))


def bloch(z=(1,2,3,4),seed=None):
    rows=[]
    for i,b in enumerate(z):
        r=geom(i,seed)
        for w in null(hinges(r)):
            rows.append(scale(-1,w)+scale(b,torque_about(w,r[-1])))
    return tuple(rows)


def stresses(w):
    return matrix([[sum(w[6*i+j]*geom(i)[-1][k] for i in range(4))
                    for k in range(3)] for j in range(3)])


@lru_cache(maxsize=4)
def certificate(seed=None):
    eq=equilibria(seed)
    kernel=null(eq)
    assert len(kernel)==3
    assert tuple(j for j in range(24) if j not in red(eq)[1])==(20,22,23)
    loads=[]
    for v in COMBOS:
        w=lin(T(kernel),v)
        w=scale(1/max(map(abs,w)),w)
        assert not any(lin(eq,w))
        loads.append(w)
    bases=tuple(map(stresses,loads))
    assert all(s==T(s) for s in bases)
    resp=matrix([(s[0][0]-s[1][1],s[0][1]) for s in bases])
    shear=red(resp)[2]
    assert shear
    js=[]
    for i in range(4):
        j=tuple(row for w in loads for row in jacobian(geom(i,seed),w[6*i:6*i+6]))
        js.append(red(j)[2])
    assert all(js)
    if seed is None:
        assert abs(shear)>3 and min(map(abs,js))>F(1,1000)
    rank=len(red(bloch(seed=seed))[1])
    assert rank==12
    return tuple(loads),bases,shear,tuple(js),rank


def plane_data():
    n=d.cross((1,1,1),CSEED[1])
    n=scale(F(1,max(map(abs,n))),n)
    assert d.dot(n,(1,1,1))==d.dot(n,CSEED[1])==0
    assert abs(d.dot(n,CSEED[2]))<F(1,2)
    vs=tuple(tuple(d.add(d.transform(i,n),scale(TOL,k)) for k in E)
             for i in (1,2,3))
    assert all(abs(d.det(list(v)))>F(1,10**13) for v in vs)
    for selected in product(*vs):
        assert abs(d.det(list(selected)))>F(17,10)
        inverse=red(tuple(r+t for r,t in zip(selected,E)))[0]
        assert max(sum(map(abs,t[3:])) for t in inverse)<F(22,10)
    return n,vs


def planar_certificate():
    # Validate the nominal integer positions before adjusting the planes.
    xy={d.A:Z,d.B:(d.D,d.D,d.D)}
    for i,m in product(range(4),range(1,4)):
        for k,v in enumerate(seedpath(i,m)[1:-1]):
            xy[i,m,k]=v
    assert max(d.dot(v,v) for v in xy.values()) < (5*d.S)**2
    count=0
    nearest=(6*d.S)**2
    for g in product(range(-2,3),repeat=3):
        shift=d.lattice(g)
        for i,a in enumerate(xy):
            for b in list(xy)[i:]:
                if a==b and g<=Z:
                    continue
                length=d.bond_length(a,b,g,'all')
                if length is None:
                    continue
                dx=d.sub(d.add(xy[b],shift),xy[a])
                d2=d.dot(dx,dx)
                if length:
                    count+=1
                    assert (length-2)**2 < d2 < (length+2)**2
                else:
                    nearest=min(nearest,d2)
    assert nearest>285433700**2 and count==36
    least=(3*d.S)**3
    sine_sq=F(1)
    for i,l in product(range(4),range(1,4)):
        q=seedpath(i,l)
        assert d.hinge_bound(q,F(1,4))
        for a,b,c in zip(q,q[1:],q[2:]):
            t,u=d.sub(a,b),d.sub(c,b)
            sine_sq=min(sine_sq,1-F(d.dot(t,u)**2,d.dot(t,t)*d.dot(u,u)))
    for m in product((1,2,3),repeat=4):
        p=[seedpath(i,l) for i,l in enumerate(m)]
        for side in (0,1):
            vs=[d.sub(x[-2],x[-1]) if side else x[1] for x in p]
            for a,b in combinations(vs,2):
                sine_sq=min(sine_sq,1-F(d.dot(a,b)**2,d.dot(a,a)*d.dot(b,b)))
            for trip in combinations(vs,3):
                least=min(least,abs(d.det(list(trip))))
    assert least>F(1,5)*d.S**3 and sine_sq>F(1,16)
    return nearest,least,sine_sq


def near_certificate():
    seed=list(CSEED)
    seed[2]=d.add(seed[2],(0,0,10000))  # offset 0.0001 Angstrom
    _,_,s,j,r=certificate(tuple(seed))
    assert abs(s)>F(1,100000)
    assert min(map(abs,j))>F(1,10**25)
    return tuple(seed),s,j,r


def align(basis,gradients):
    """Offset at B for three incident plane normals; grad_i = X_m-X_{m+e_i}."""
    rhs=tuple(-d.dot(v,d.add(geom(i)[-1],g))
              for i,(v,g) in enumerate(zip(basis,gradients),1))
    y,piv,_=red(tuple(v+(b,) for v,b in zip(basis,rhs)))
    assert piv==(0,1,2)
    return tuple(row[-1] for row in y)


def project(v,x):
    """Orthogonal projection onto the plane with normal v through zero."""
    return d.sub(x,scale(F(d.dot(v,x),d.dot(v,v)),v))


if __name__=='__main__':
    loads,s,dual,ds,rank=certificate()
    print('Bloch rank',rank,'shear determinant',float(dual))
    for a in s:
        print('B',tuple(tuple(round(float(x),7) for x in row) for row in a))
    print('six-coordinate Jacobians',tuple(map(float,ds)))
    print('base normal',plane_data()[0])
    x,b,c=planar_certificate()
    print('soft seed',x**.5/d.S,b/d.S**3,float(c))
    _,dual,ds,rank=near_certificate()
    print('nearby hard seed',rank,float(dual),tuple(map(float,ds)))
