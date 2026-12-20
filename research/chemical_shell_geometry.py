"""Integer certificate for the seven-state common-angle Ge-Se template.

The numerical search for a right inverse is not trusted. All acceptance
conditions, including those on the matrix it returns, use integers.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
from math import sqrt,prod,acos,degrees
from pathlib import Path
import json

if __package__:
    from . import chemical_decorated_geometry as d
    from .chemical_angle_geometry import classes,canonical
else:
    import chemical_decorated_geometry as d
    from chemical_angle_geometry import classes,canonical

SOURCE = Path(__file__).with_name('data')/'chemical_shell_geometry.json'
H = 10**10
K = 10**9
Z = d.ZERO
STATES = ('D6','R4','R5','R6','U4','U5','T3')
ORDER = 'DRUT'*127+'DRU'*123+'R'*123
ADJ = set(zip(ORDER, ORDER[1:]+ORDER[0]))


def load():
    raw=json.loads(SOURCE.read_text())
    assert raw['unit']=='1e-10 angstrom'
    T=tuple(map(tuple,raw['T']))
    X={k:tuple(a) for k,a in raw['positions'].items()}
    assert set(X)==set().union(*(d.slot_names(s) for s in STATES))
    assert len(T)==3 and len(X)==56
    assert all(len(x)==3 and all(type(y)is int for y in x) for x in T+tuple(X.values()))
    assert all(d.dot(t,t)<(11*H)**2 for t in T)
    assert Counter(ORDER)==dict(D=250,R=373,T=127,U=250)
    return T,X


def distribution(delta):
    """Law on states for a random AB cell at 20% Ge. Returns counts per 1000."""
    s=F(delta)*2000
    assert -250<=s<=F(123,2)
    k=max(0,s)
    l=max(0,-s)
    return dict(D6=250,R4=k,R5=123-s-k,R6=250+s,U4=250-l,U5=l,T3=127)


def census(delta):
    n=Counter()
    vals=distribution(delta)
    assert min(vals.values())>=0 and sum(vals.values())==1000
    for st,u in vals.items():
        for path,gain in d.paths(st):n[len(path)-2]+=u
    assert sum(n.values())==4500 and sum(k*v for k,v in n.items())==9000
    assert n[1]==3123 and n[3]==254
    assert sum(max(k-5,0)*v for k,v in n.items())==500+2000*F(delta)
    return n


def links():
    owners=defaultdict(set);bonds={}
    for s in STATES:
        for path,end in d.paths(s):
            for h in path:owners[h].add(s)
            for a,b in zip(path,path[1:]):
                g=end if b==path[-1] else Z
                key=(a,b,g) if a<b else (b,a,d.mul(-1,g))
                bonds[key]=(237 if d.ge(a) or d.ge(b) else 235)*H//100
    return owners,bonds


def coexist(a,b,g,owners):
    if g==Z:return bool(owners[a]&owners[b])
    if 'B' in (a,b):return True
    if g[1]==0:return a[0]==b[0]
    assert abs(g[1])==1
    pair=(a[0],b[0]) if g[1]>0 else (b[0],a[0])
    return pair in ADJ


def pairs(T,X):
    owner,bonds=links()
    vol=d.det3(*T)
    assert vol>0
    slabs=[]
    for i in range(3):
        v=d.cross(T[i-2],T[i-1])
        proj=[d.dot(p,v) for p in X.values()]
        width=2*vol-max(proj)+min(proj)
        assert width>0 and (100*width)**2>(362*H)**2*d.dot(v,v)
        slabs.append(width/sqrt(d.dot(v,v))/H)
    names=sorted(X)
    nb=mb=gg=100*H**2
    found=set()
    count=0
    for g in product(range(-1,2),repeat=3):
        t=d.move(T,g)
        for i,a in enumerate(names):
            for b in names[i:]:
                if a==b and g<=Z:continue
                if not coexist(a,b,g,owner):continue
                u=d.sub(d.add(X[b],t),X[a])
                q=d.dot(u,u)
                count+=1
                if (a,b,g) in bonds:
                    p=bonds[a,b,g]
                    assert (p-3)**2<q<(p+3)**2
                    found.add((a,b,g))
                    continue
                nb=min(nb,q)
                if (d.ge(a) and d.mobile(b))or(d.ge(b)and d.mobile(a)):
                    mb=min(mb,q)
                if d.ge(a) and d.ge(b):gg=min(q,gg)
    assert found==set(bonds)
    assert 10**8*nb>(28039*H)**2
    assert 10**8*mb>(34079*H)**2
    assert 100*gg>(32*H)**2
    return dict(pairs=count,bonds=len(bonds),slab=min(slabs),nonbond=sqrt(nb)/H,
                mobile=sqrt(mb)/H,minimum_GG=sqrt(gg)/H)


def angular_eq():
    g=defaultdict(list)
    for s in STATES:
        if s[0]in 'DRU':
            path,end=next(d.paths(s))
            assert end==Z
            for k,a,b in zip(classes(s),path,path[2:]):
                g[k].append((canonical(a),canonical(b),Z))
    assert len(g)==13 and len(g['middle'])==6
    return g


def equations(T,X):
    P={canonical(a):x for a,x in X.items()}
    assert len(P)==50
    assert all(P[canonical(a)]==x for a,x in X.items())
    ix={k:3*i for i,k in enumerate(sorted(P))}
    def data(key):
        a,b,g=key
        v=d.sub(d.add(P[b],d.move(T,g)),P[a])
        row={ix[b]+i:c for i,c in enumerate(v)}
        row.update({ix[a]+i:-c for i,c in enumerate(v)})
        return d.dot(v,v), row
    _,bonds=links()
    fixed={}
    for (a,b,z),r in sorted(bonds.items()):
        key=(canonical(a),canonical(b),z)
        assert key not in fixed or fixed[key]==r
        fixed[key]=r
    f=[];jac=[]
    for k,r in fixed.items():
        s,o=data(k)
        f.append(s-r*r)
        jac.append(o)
    for g in angular_eq().values():
        s0,p0=data(g[0])
        for k in g[1:]:
            s,p=data(k)
            f.append(s-s0)
            jac.append({i:p.get(i,0)-p0.get(i,0)for i in set(p)|set(p0)})
    assert len(f)==len(jac)==82
    return f,jac


def right_inverse(jac):
    # Untrusted approximate inverse of J J^T by Gauss-Jordan elimination.
    n=len(jac)
    G=[[sum(t*v.get(k,0)for k,t in u.items())/(H*H) for v in jac]+
       [float(i==j)for j in range(n)]for i,u in enumerate(jac)]
    for i in range(n):
        q=G[i][i]
        a=G[i]=[t/q for t in G[i]]
        for j in range(n):
            if i==j:continue
            k=G[j][i]
            G[j]=[x-k*y for x,y in zip(G[j],a)]
    bycols=[[]for i in range(150)]
    for i,row in enumerate(jac):
        for j,x in row.items():bycols[j].append((i,x/H))
    return [[round(K*sum(x*G[i][n+t] for i,x in items))for t in range(n)]
            for items in bycols]


def certify(T,X):
    f,J=equations(T,X)
    B=right_inverse(J)
    assert all(len(row)==len(J) and all(type(x)is int for x in row)for row in B)
    norm=F(max(sum(map(abs,row))for row in B),K)
    err=F(max(sum(abs((H*K if i==j else 0)-sum(v*B[k][j]for k,v in row.items()))
                  for j in range(len(J)))for i,row in enumerate(J)),H*K)
    residual=F(max(map(abs,f)),2*H*H)
    v=F(d.det3(*T),H**3)
    e=F(1,10**10)
    assert (1-e)**3<F(45,4)/(d.RHO*v)<(1+e)**3
    r=F(1,10**8)
    drift=11*e
    lip=err+norm*(24*norm*r+6*drift)
    assert residual<F('3.87e-10') and err<F('1.7e-7')
    assert norm<F('5.902') and lip<F('8.57e-6')
    assert residual+3*drift+lip*r<r
    assert 3*(norm*r)**2<F('1.03e-7')**2
    return dict(norm=float(norm),err=float(err),residual=float(residual),lip=float(lip))


def stars(T,X):
    starB=defaultdict(set)
    for s in STATES:
        arms=defaultdict(set)
        for path,g in d.paths(s):
            arms[path[0]].add(path[1])
            if path[-1]=='B':
                starB[s[0],int(path[-2][1])].add((path[-2],d.mul(-1,g)))
            else:arms[path[-1]].add(path[-2])
        for k,v in arms.items():
            assert len(v)==4
            yield [d.sub(X[q],X[k])for q in sorted(v)]
    for a,b in sorted(ADJ):
        for arms in product(*(sorted(starB[b if i==2 else a,i])for i in range(4))):
            yield [d.sub(d.add(X[q],d.move(T,g)),X['B'])for q,g in arms]


def angles(T,X):
    gg=[];ss=[]
    def check(u,v):
        a,b=d.dot(u,v),d.dot(u,u)*d.dot(v,v)
        assert b>0 and (100*a)**2 < (23 if a>=0 else 83)**2*b
        return degrees(acos(a/sqrt(b)))
    for star in stars(T,X):
        co=[(-1)**i*d.det3(*(star[:i]+star[i+1:]))for i in range(4)]
        assert all(x*co[0]>0 for x in co)
        assert 100*min(map(abs,co))>8*abs(sum(co))
        for tri in combinations(star,3):
            assert (100*d.det3(*tri))**2>19**2*prod(d.dot(t,t)for t in tri)
        gg.extend(check(a,b)for a,b in combinations(star,2))
    variants={p for s in STATES for p in d.paths(s)}
    for path,z in variants:
        q=[X[k]for k in path]
        q[-1]=d.add(q[-1],d.move(T,z))
        ss.extend(check(d.sub(a,b),d.sub(c,b)) for a,b,c in zip(q,q[1:],q[2:]))
        axes=[]
        for a,b in zip(q,q[1:]):
            p,u=d.sub(a,q[0]),d.sub(b,a)
            axes.append(d.mul(237*H//100,u)+d.cross(p,u))
        gram=d.gram(list(zip(*axes)) if len(axes)>6 else axes)
        lo=F(11,100)*(F(237,100)*H)**2
        M=[[v-int(i==j)*lo**2 for j,v in enumerate(row)]for i,row in enumerate(gram)]
        assert d.pd(M)>0
    return dict(stars=len(gg)//6,chains=len(variants),
                Ge=(min(gg),max(gg)),Se=(min(ss),max(ss)))


def verify():
    T,X=load()
    for s in (F(-3,200),F(3,200)):census(s)
    return {**pairs(T,X),**certify(T,X),**angles(T,X)}


if __name__=='__main__':
    print(verify())
