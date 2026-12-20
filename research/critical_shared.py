"""Exact certificates for the common-Ge composition paths, CR4.

Distances use the integer seed before the explicitly bounded displacements.
The one-Se bridge, the double-load inverse and the two outward arm pairs
are checked over Q at the actual hard seed.
"""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache

if __package__:
    from . import critical_mechanics as c, diamond_geometry as d
else:
    import critical_mechanics as c, diamond_geometry as d

SEED=((180791638,109385319,107323043),
      (218689669,66760794,62344405),
      (426350882,146387041,138248830), *c.CSEED[3:])
HARD=(*SEED[:2], d.add(SEED[2],(0,0,10000)), *SEED[3:])
R=F(1029316408662622579570099,10**24)
X=F(903958191976094377309181,5*10**23)
FREE=(0,1,1,0)


def position(i,l,seed=SEED):
    return tuple(c.scale(F(1,d.S),p) for p in c.seedpath(i,l,seed))


def norm2(x):
    return d.dot(x,x)


@lru_cache(maxsize=1)
def geometry():
    sites={d.A:d.Z,d.B:(d.D,)*3}
    for i,l in product(range(4),range(1,4)):
        for j,v in enumerate(c.seedpath(i,l,SEED)[1:-1]):
            sites[i,l,j]=v
    assert max(map(norm2,sites.values()))<(5*d.S)**2
    # For omitted gains, lattice norm >= 6d and pair spacing > 5.9 A.
    counts=[0,0]
    nearest=(6*d.S)**2
    for g in product(range(-2,3),repeat=3):
        shift=d.lattice(g)
        for j,a in enumerate(sites):
            for b in list(sites)[j:]:
                if a==b and g<=d.Z:
                    continue
                t=d.bond_length(a,b,g,"all")
                if t is None:
                    continue
                z=norm2(d.sub(d.add(sites[b],shift),sites[a]))
                counts[bool(t)]+=1
                if t:
                    assert (t-2)**2<z<(t+2)**2
                else:
                    nearest=min(nearest,z)
    assert counts==[42157,36]
    assert nearest>276670800**2
    min3=(4*d.S)**3
    s2=F(1)
    def sine2(a,b):
        return 1-F(d.dot(a,b)**2,norm2(a)*norm2(b))
    for i,l in product(range(4),range(1,4)):
        w=c.seedpath(i,l,SEED)
        assert d.hinge_bound(w,F(1,20))
        for x,y,z in zip(w,w[1:],w[2:]):
            s2=min(s2,sine2(d.sub(x,y),d.sub(z,y)))
    for letters in product((1,2,3),repeat=4):
        q=[c.seedpath(i,l,SEED) for i,l in enumerate(letters)]
        for side in (0,1):
            arms=[d.sub(w[-2],w[-1]) if side else w[1] for w in q]
            min3=min(min3,min(abs(d.det(list(t))) for t in combinations(arms,3)))
            s2=min(s2,min(sine2(a,b) for a,b in combinations(arms,2)))
    assert min3>F(79,100)*d.S**3 and s2>F(1,125)
    return nearest,min3,s2


@lru_cache(maxsize=1)
def normal():
    n=d.cross((1,1,1),SEED[1])
    n=c.scale(F(1,max(map(abs,n))),n)
    assert n==tuple(F(t,156345264) for t in (-4416389,156345264,-151928875))
    _,p,q,b=position(0,2)
    assert d.dot(n,p)==d.dot(n,b)==0
    assert abs(d.dot(n,q))<F(1,10**9)
    vs=tuple(d.transform(i,n) for i in (1,2,3))
    assert min(abs(sum(t)) for t in vs)>F(1,20)
    assert abs(d.det(list(vs)))>F(194,100)
    return n


@lru_cache(maxsize=1)
def equilibrium():
    eq=c.equilibria(HARD)
    w=c.lin(c.T(c.null(eq)),(0,R,1))
    assert (w[20],w[22],w[23])==(0,R,1)
    assert not any(c.lin(eq,w))
    b=position(0,2)[-1]
    m=w[3:6]
    mp=c.torque_about(w[:6],b)[3:]
    reduced,piv,_=c.red((m[1:]+(-X*m[0],),mp[1:]+(d.dot(mp,b)-X*mp[0],)))
    assert piv==(0,1)
    P=(X,reduced[0][-1],reduced[1][-1])
    assert norm2(d.sub(P,position(0,1)[1]))<F(1,10**16)
    return P,w,c.certificate(HARD)[0][0]


def line(i,l):
    if l==2:
        return position(i,2,HARD)
    assert l==1
    return d.Z,d.transform(i,equilibrium()[0]),position(i,1)[-1]


def axes(side,l,k):
    out=()
    for i,m in zip((0,1) if not side else (2,3),(l,k)):
        path=line(i,m)
        if side:
            path=tuple(d.sub(t,path[-1]) for t in path)
        out+=c.hinges(path)
    return out


@lru_cache(maxsize=1)
def certificate():
    geometry()
    normal()
    for i in range(4):
        _,x,y,b=position(i,2,HARD)
        assert abs(d.det([x,y,b]))>F(4,10**4)
        _,x,y,b=position(i,2)
        assert abs(d.det([x,y,b]))<F(4,10**9)
    P,w,z=equilibrium()
    S,T=map(c.stresses,(w,z))
    assert c.T(S)==S and c.T(T)==T
    assert S[0][0]==-S[1][1] and S[0][0]<-5 and S[0][1]<-6
    assert all(S[2][j]==S[j][2]==0 for j in range(3))
    shear=c.red(tuple((a[0][0]-a[1][1],a[0][1]) for a in (S,T)))[2]
    assert abs(shear)>F(3,100)
    j1=[]
    j2=[]
    for i in range(4):
        path=line(i,1)
        for u,v in zip(path,path[1:]):
            assert abs(norm2(d.sub(u,v))-F(237,100)**2)<F(1,10**21)
        f=w[6*i:6*i+6]
        assert not any(c.lin(c.hinges(path),f))
        mp=c.torque_about(f,path[-1])[3:]
        j1.append(abs(d.cross(f[3:],mp)[FREE[i]]))
        J=tuple(row for t in (w,z) for row in c.jacobian(line(i,2),t[6*i:6*i+6]))
        j2.append(abs(c.red(J)[2]))
    assert min(j1)>F(6,10**4) and min(j2)>F(2,10**14)
    gram=[]
    for side,l,k in product((0,1),(1,2),(1,2)):
        H=axes(side,l,k)
        G=tuple(tuple(d.dot(x,y) for x in H) for y in H)
        gram.append(c.red(G)[2])
    assert min(gram)>F(3,10**6)
    return S,T,shear,tuple(j1),tuple(j2),tuple(gram)


if __name__=="__main__":
    S,T,shear,J,K,G=certificate()
    sep,v,sine=geometry()
    print("min distance, Ge determinant, sine^2",sep**.5/d.S,v/d.S**3,float(sine))
    print("nominal bridge",tuple(float(t) for t in equilibrium()[0]))
    print("persistent stress",tuple(tuple(float(t) for t in row) for row in S))
    print("shear determinant, min single, double, pair Gram",
          *map(float,(shear,min(J),min(K),min(G))))
