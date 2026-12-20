"""Checks for ONE_SELENIUM.md, one-atom changes at fixed bond lengths.

All local rank and distance/volume tests are exact. No implicit numerical
solution is used in a rank decision. The two wrenches use critical_shared.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

if __package__:
    from . import critical_shared as a, critical_mechanics as c, diamond_geometry as d
else:
    import critical_shared as a, critical_mechanics as c, diamond_geometry as d

DIRS=(1,2,3)
SQUARES=tuple(combinations(DIRS,2))
SIGN=(-1,1,1,-1)  # i low, i high, j low, j high, A to B convention


def unit_basis(j,n):
    return tuple(int(i==j) for i in range(n))


@lru_cache(maxsize=4)
def local(i):
    _,p,q,b=a.line(i,2)
    v=d.transform(i,a.normal())
    u=c.scale(1/a.norm2(p),p)
    _,w,z=a.equilibrium()
    m=w[6*i+3:6*i+6]
    r=z[6*i+3:6*i+6]
    assert d.dot(v,p)==d.dot(v,b)==d.dot(m,p)==d.dot(r,p)==0
    assert d.dot(u,p)==1
    assert abs(d.det([m,r,p]))>F(2,1000)
    factor=F(d.det([v,r,p]),d.det([m,r,p]))
    assert factor
    return p,q,b,v,u,m,r,factor


def ends(i,j):
    """Tail indices of the two i and two j edges along a lifted square."""
    t=d.add(d.OFF[i],d.OFF[j])
    return ((i,d.OFF[i]),(i,t),(j,d.OFF[j]),(j,t))


def offset(g):
    return c.scale(F(1,d.S),d.lattice(g))


def derivative(i,g):
    p,_,_,_,_,_,_,alpha=local(i)
    return c.scale(-alpha,d.cross(offset(g),p)+p)


def ring_matrix(i,j):
    return tuple(c.scale(s,derivative(k,g)) for s,(k,g) in zip(SIGN,ends(i,j)))


def height(i,m):
    """The direction of p is parallel to m cross r. v.p / (u.p) is homogeneous."""
    _,_,_,v,u,_,r,_=local(i)
    w=d.cross(m,r)
    return F(d.dot(v,w),d.dot(u,w))


def updated_moments(i,j,dx,initial=None):
    dx=tuple(dx)
    if initial is None:
        initial=tuple(local(k)[5] for k,g in ends(i,j))
    return tuple(d.add(m,c.scale(s,c.torque_about(dx,offset(g))[3:]))
                 for (k,g),s,m in zip(ends(i,j),SIGN,initial))


def retarget(i,j,moments,targets):
    """Change first four components on a square, solving four linear equations.

    Arguments here fix the second load and the Ge at base values. Independent
    small changes in either are allowed by the same nonzero minors.
    """
    rows=[]
    for (k,g),m,y,s in zip(ends(i,j),moments,targets,SIGN):
        _,_,_,v,u,_,r,_=local(k)
        nu=d.sub(v,c.scale(y,u))
        t=d.cross(r,nu)     # nu.(m cross r) = m.(r cross nu)
        row=c.scale(s,d.cross(offset(g),t)+t)
        rows.append(row[:4]+(-d.dot(t,m),))
    z,piv,_=c.red(rows)
    assert piv==(0,1,2,3)
    dx=tuple(v[-1] for v in z)+(F(0),F(0))
    new=updated_moments(i,j,dx,moments)
    assert tuple(height(k,m) for (k,g),m in zip(ends(i,j),new))==tuple(targets)
    return dx,new


def axis_data(i):
    """Line pB, circle centre and squared distance to the plane pAB."""
    p,q,b,v,*_=local(i)
    t=d.sub(b,p)
    x=d.sub(q,p)
    center=d.add(p,c.scale(F(d.dot(t,x),a.norm2(t)),t))
    radius_sq=a.norm2(d.sub(q,center))
    height_sq=F(d.dot(v,q)**2,a.norm2(v))
    return center,radius_sq,height_sq


def swing(i,y):
    """Exact rational parametrization of a circle; y = tan(angle/2)/|b-p|."""
    p,q,b,*_=local(i)
    o,_,_=axis_data(i)
    t=d.sub(b,p)
    z=d.sub(q,o)
    v=y*y*a.norm2(t)
    return d.add(o,c.scale(F(1,1+v),d.add(c.scale(1-v,z),c.scale(2*y,d.cross(t,z)))))


@lru_cache(maxsize=1)
def certificate():
    a.certificate()
    dets=[]
    for i,j in SQUARES:
        det=c.red(tuple(row[:4] for row in ring_matrix(i,j)))[2]
        dets.append(det)
        assert abs(det)>580
    for i in range(4):
        p,q,b,v,*_=local(i)
        center,r2,h2=axis_data(i)
        assert abs(d.det([p,q,b]))>F(4,10000)
        assert F(35,10)<r2<4 and F(69,10**6)**2<h2<F(70,10**6)**2
        assert abs(d.dot(v,q))<F(1,10000)
        # Squared chord to the closest in-plane point, compare after squaring.
        target=F(71,10**6)**2
        assert (2*r2-target)**2<4*r2*(r2-h2)
    return tuple(dets),r2,h2


if __name__=="__main__":
    dets,r2,h2=certificate()
    print("Four-edge minors",*(float(t) for t in dets))
    print("Circle radius and baseline height (A)",float(r2)**.5,float(h2)**.5)
    for i,j in SQUARES:
        data=tuple(local(k)[5] for k,g in ends(i,j))
        goals=tuple(F(z,10**12) for z in (1,2,-1,-2))
        x,_=retarget(i,j,data,goals)
        print("Retargeting",i,j,"max step",float(max(map(abs,x))))
