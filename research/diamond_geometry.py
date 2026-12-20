"""Integer certificates for the two cubic diamond geometries in DIAMOND_GEOMETRY.

Unit 10^-8 Angstrom. Only the 6 possible interior coordinates on one edge
are needed for each family. No optimization package is used in validation.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt, acos, degrees

S=100_000_000
D=265_000_000
Z=(0,0,0)
A=('A',)
B=('B',)
OFF=(Z,(1,0,0),(0,1,0),(0,0,1))
SEEDS={
    'all': ((112889768,180537355,104072877),
            (9983478,217603887,93369580),(57703790,162443914,316764184),
            (71436424,220078482,51296189),(-77192868,305783419,211885719),
            (62772936,165097216,337750590)),
    'scan': ((94967153,177602503,124930344),
             (-81544081,159165086,155518611),(76407843,332304002,138223939),
             (-186248459,72144150,127576382),(-94036608,287139996,105243430),
             (102463305,403056246,161601278)),
}


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    x,y,z=a
    r,s,t=b
    return (y*t-z*s,z*r-x*t,x*s-y*r)


def det(m):
    if len(m)==1:
        return m[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in m[1:]])
               for j,x in enumerate(m[0]))


def transform(i,v):
    x,y,z=v
    for _ in range((0,3,1,2)[i]):
        x,y,z=-y,x,-z
    return x,y,z


def lattice(n):
    i,j,k=n
    return (2*D*(j+k),2*D*(i+k),2*D*(i+j))


def path(mode,i,m):
    start=m*(m-1)//2
    return [Z]+[transform(i,v) for v in SEEDS[mode][start:start+m]]+[transform(i,(D,D,D))]


def labels(mode):
    coords={A:Z,B:(D,D,D)}
    for i,m in product(range(4),range(1,4)):
        ps=path(mode,i,m)
        assert ps[-1]==sub(coords[B],lattice(OFF[i]))
        for k,v in enumerate(ps[1:-1]):
            coords[i,m,k]=v
    return coords


def bond_length(a,b,g,mode):
    # Ordered lexicographically by insertion in labels, g is the second cell.
    if len(b)==1:
        return 0
    i,m,k=b
    if a==A:
        return 237000000 if g==Z and k==0 else 0
    if a==B:
        return 237000000 if g==OFF[i] and k==m-1 else 0
    j,s,l=a
    if mode=='scan' and {s,m}=={1,3}:
        return None
    if g==Z and i==j:
        if s!=m:
            return None
        if abs(l-k)==1:
            return 235000000
    return 0


def distances(mode):
    coords=labels(mode)
    # max position < 5 A; lattice norm >= 2D |n|. For ||n||inf>=3,
    # pair separation exceeds 5.9 A even without a nearest-image assumption.
    assert max(dot(v,v) for v in coords.values()) < (5*S)**2
    assert 6*D-10*S > 5*S
    low=(291811700 if mode=='all' else 303315300)
    closest=None
    kinds=Counter()
    seen=list(coords)
    for g in product(range(-2,3),repeat=3):
        v=lattice(g)
        for k,a in enumerate(seen):
            for b in seen[k:]:
                if a==b and g<=Z:
                    continue
                t=bond_length(a,b,g,mode)
                if t is None:
                    continue
                delta=sub(add(coords[b],v),coords[a])
                d2=dot(delta,delta)
                kinds[t]+=1
                if t:
                    assert (t-2)**2<d2<(t+2)**2, (a,b,g,t,d2)
                else:
                    assert d2>low**2,(a,b,g,d2)
                    if closest is None or d2<closest[0]:
                        closest=d2,a,b,g
    assert kinds[237000000]==24 and kinds[235000000]==12
    return kinds,closest


def cosine(a,b):
    den=dot(a,a)*dot(b,b)
    num=dot(a,b)
    # Check exact dot product bounds. Degrees only for reporting.
    assert 10000*num*num < 8300*den
    assert num<=0 or 10000*num*num<625*den
    return num/sqrt(den)


def hinge_bound(v,c):
    # sigma_min([d, r cross d]) > c. The matrix has one row for each bond.
    rows=[]
    for p,q in zip(v,v[1:]):
        t=sub(q,p)
        rows.append(tuple(x*S for x in t)+cross(p,t))
    z=c.numerator**2*S**4
    g=[[c.denominator**2*dot(r,t)-(z if i==j else 0)
        for j,t in enumerate(rows)] for i,r in enumerate(rows)]
    return all(det([r[:k] for r in g[:k]])>0 for k in range(1,len(rows)+1))


def stars(mode):
    ge=[]
    se=[]
    minors=[]
    for i,m in product(range(4),range(1,4)):
        v=path(mode,i,m)
        assert hinge_bound(v,F(1))
        for x,y,z in zip(v,v[1:],v[2:]):
            se.append(cosine(sub(x,y),sub(z,y)))
    for side in (0,1):
        for ms in product((1,2,3),repeat=4):
            if mode=='scan' and min(ms)==1 and max(ms)==3:
                continue
            p=[path(mode,i,m) for i,m in enumerate(ms)]
            vs=[sub(v[-2],v[-1]) if side else v[1] for v in p]
            ge.extend(cosine(a,b) for a,b in combinations(vs,2))
            minors.extend(abs(det(list(t))) for t in combinations(vs,3))
    assert min(minors)>F(5,2)*S**3
    return ((len(ge),degrees(acos(max(ge))),degrees(acos(min(ge)))),
            (len(se),degrees(acos(max(se))),degrees(acos(min(se)))),
            F(min(minors),S**3))


def density_and_limits():
    d=F(D,S)
    V=16*d**3
    r=F(243,100)
    r2=3*d*d
    return 10/V, (r2-F(38,10)**2)/(4*r*r-F(38,10)**2),(r2-3*r*r)/(r*r)


if __name__=='__main__':
    for mode in SEEDS:
        kinds,nearest=distances(mode)
        g,s,j=stars(mode)
        print(mode,'pairs',kinds,'minimum',sqrt(nearest[0])/S,nearest[1:])
        print('Ge',g,'Se',s,'min triple',float(j))
    print('density and fractions',tuple(map(float,density_and_limits())))
