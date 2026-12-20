"""Exact local certificates for CR1 in CRITICAL_REVIEW.md.

Bridge and two-Se candidates carry the same non-hydrostatic equilibrium
load. Four orientations and every binary pair of incident lengths are
verified over the rationals.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if __package__:
    from . import critical_mechanics as c, diamond_geometry as d
else:
    import critical_mechanics as c, diamond_geometry as d

R=F(8347835841311,20_000_000_000_000)
X=F(112850385061391,100_000_000_000_000)
FREE=(0,1,1,0)


@lru_cache(maxsize=1)
def seed():
    eq=c.equilibria()
    w=c.lin(c.T(c.null(eq)),(0,R,1))
    assert (w[20],w[22],w[23])==(0,R,1)
    assert not any(c.lin(eq,w))
    b=c.geom(0)[-1]
    m=w[3:6]
    t=c.torque_about(w[:6],b)[3:]
    M=(m[1:]+(-m[0]*X,),t[1:]+(d.dot(t,b)-t[0]*X,))
    a,piv,_=c.red(M)
    assert piv==(0,1)
    return (X,a[0][-1],a[1][-1]),w


def chain(i,l):
    assert l in (1,2)
    if l==2:
        return c.geom(i)
    return d.Z,d.transform(i,seed()[0]),c.geom(i)[-1]


def pair_axes(side,l,k):
    axes=()
    for i,m in zip((0,1) if side==0 else (2,3),(l,k)):
        q=chain(i,m)
        if side==1:
            q=tuple(d.sub(x,q[-1]) for x in q)
        axes+=c.hinges(q)
    return axes


def pair_certificate():
    dets=[]
    for side,l,k in product((0,1),(1,2),(1,2)):
        a=pair_axes(side,l,k)
        n=len(a)
        G=tuple(tuple(d.dot(u,v) for u in a) for v in a)
        T=tuple(tuple(x-F(i==j,16) for j,x in enumerate(row))
                for i,row in enumerate(G))
        for j in range(1,n+1):
            assert c.red(tuple(row[:j] for row in T[:j]))[2]>0
        dets.append(c.red(G)[2])
    return tuple(dets)


@lru_cache(maxsize=1)
def certificate():
    p,w=seed()
    old=c.scale(F(1,d.S),d.SEEDS["all"][0])
    shift2=d.dot(d.sub(p,old),d.sub(p,old))
    assert shift2<F(53,100000)**2
    other=c.certificate()[0][0]
    wrenches=(w,other)
    stress=tuple(map(c.stresses,wrenches))
    S=stress[0]
    assert S[0][0]==-S[1][1] and S[0][0]<-2 and S[0][1]<-F(5,2)
    assert all(S[i][2]==S[2][i]==0 for i in range(3))
    assert all(s==c.T(s) for s in stress)
    resp=tuple((s[0][0]-s[1][1],s[0][1]) for s in stress)
    det=c.red(resp)[2]
    assert det>15
    js1=[]
    js2=[]
    for i in range(4):
        h=chain(i,1)
        t=w[6*i:6*i+6]
        for a,b in zip(h,h[1:]):
            v=d.sub(b,a)
            assert abs(d.dot(v,v)-F(237,100)**2)<F(7,10**13)
        assert not any(c.lin(c.hinges(h),t))
        tail=c.torque_about(t,h[-1])[3:]
        js1.append(abs(d.cross(t[3:],tail)[FREE[i]]))
        J=tuple(row for v in wrenches
                for row in c.jacobian(chain(i,2),v[6*i:6*i+6]))
        js2.append(abs(c.red(J)[2]))
    assert min(js1)>F(71,100)
    assert min(js2)>F(38,100)
    dets=pair_certificate()
    return wrenches,stress,det,tuple(js1),tuple(js2),dets


if __name__=="__main__":
    w,S,shear,j,k,g=certificate()
    print("p",tuple(float(x) for x in seed()[0]))
    print("S",tuple(tuple(float(x) for x in r) for r in S[0]))
    print("two shear determinant",float(shear))
    print("one- and two-Se min |Jac|",float(min(j)),float(min(k)))
    print("eight Gram determinants",tuple(round(float(x),3) for x in g))
