"""Integer certificates for shear energies in explicitly specified cells.

Verification needs only the standard library. Generating trial corrections
also uses SciPy. The proof only needs a small force residual, regardless
of the procedure used to select the trial corrections.
"""
import argparse
from collections import deque
from fractions import Fraction as F
from functools import lru_cache
import gzip
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

if __package__:
    from . import periodic_geometry as pg
else:
    import periodic_geometry as pg
c=pg.c
U=pg.U
T=10**19
S=10**60
FILE=c.DATA/"shear_trials.json.gz"
# Twice the strain in xx,yy,zz,xy,yz,zx. Tensor shears are symmetric.
PROBES=((0,0,0,1,0,0),(0,0,0,0,1,0),(0,0,0,0,0,1),
        (1,-1,0,0,0,0),(1,1,-2,0,0,0))
CASES=[(code,n) for code in ("000000","000100") for n in (6,5,4,1)]
CASES+=[(code,n) for code in ("111000","222000") for n in (6,4,2)]


def cross(x,y):
    a,b,c=x
    d,e,f=y
    return (b*f-c*e,c*d-a*f,a*e-b*d)


def mul(k,v):
    return tuple(k*x for x in v)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]


def affine(e,x):
    a,b,c,d,f,h=e
    u,v,w=x
    return (a*u+d*v+h*w,d*u+b*v+f*w,h*u+f*v+c*w)


def terms(ge,bonds,coords):
    adj=c.adjacency(ge,bonds)
    def vec(i,j,g):
        return pg.distance_vector(*coords,i,j,g)
    for i,j,g in bonds:
        x=vec(i,j,g)
        yield [(i,j,x,x)],dot(x,x)**2,False
    for i,nb in enumerate(adj):
        for (j,g),(k,h) in combinations(nb,2):
            x=vec(i,j,g)
            y=vec(i,k,h)
            X,Y,R=dot(x,x),dot(y,y),dot(x,y)
            a=mul(Y,add(mul(R,x),mul(-X,y)))
            b=mul(X,add(mul(R,y),mul(-Y,x)))
            yield [(i,j,x,a),(i,k,y,b)],(X*Y)**2*(X*Y-R*R),False
    for j,k,g in bonds:
        h=vec(j,k,g)
        H=dot(h,h)
        for i,t in adj[j]:
            if i==k:continue
            x=vec(j,i,t)
            for l,u in adj[k]:
                if l==j:continue
                assert l!=i
                y=vec(k,l,u)
                a,b=cross(h,x),cross(h,y)
                X,Y=dot(a,a),dot(b,b)
                a,b=mul(-Y,a),mul(X,b)
                z=add(mul(-dot(h,x),a),mul(-dot(h,y),b))
                yield [(j,i,x,mul(H,a)),(j,k,h,z),(k,l,y,mul(H,b))],H*(X*Y)**2,True


def maximum_walk(adj,root=76):
    """Reach every quotient atom and two independent unit translates of root."""
    assert len(adj[root])==2
    stack=deque([(root,c.ZERO,0)])
    seen={(root,c.ZERO)}
    targets={(root,(1,0,0)),(root,(0,1,0))}
    missing=set(range(c.N))
    while stack:
        i,g,d=stack.popleft()
        missing.discard(i)
        targets.discard((i,g))
        if not missing and not targets:
            return d
        if d>=50:break
        for j,h in adj[i]:
            b=add(g,h)
            if (j,b) not in seen:
                seen.add((j,b))
                stack.append((j,b,d+1))
    raise ValueError("need longer walks")


@lru_cache(maxsize=6)
def build(code,source=pg.COORDS):
    ge,bonds=c.atom_graph(*pg.getrules(code))
    coords=pg.coordinates(code,source)
    assert coords[0]>=22*U
    pg.check_geometry(coords,ge,bonds)
    adj=c.adjacency(ge,bonds)
    length=maximum_walk(adj)
    rows=[]
    for vecs,den,weak in terms(ge,bonds,coords):
        assert den>0
        load=[sum(dot(affine(e,x),q) for i,j,x,q in vecs)*(T//2) for e in PROBES]
        co={}
        for i,j,x,a in vecs:
            for k,v in enumerate(a):
                l,r=3*i+k,3*j+k
                co[l]=co.get(l,0)-v
                co[r]=co.get(r,0)+v
        rows.append((list(co.items()),den,weak,load))
    return length,rows


def residual(code,n,probe,z):
    assert len(z)==3*c.N and all(type(v) is int for v in z)
    m,rows=build(code)
    floor=0
    grad=[0]*len(z)
    count=[0]*len(z)
    for co,den,weak,load in rows:
        r=load[probe]+sum(z[i]*x for i,x in co)
        w=den*10**(n if weak else 0)
        f=r*S
        floor+=f*r//(w*T*T)
        w*=T
        f*=U
        for i,x in co:
            grad[i]+=f*x//w
            count[i]+=1
    err=sum(abs(v)+t for v,t in zip(grad,count))
    q=1+isqrt(10**n)
    P=m*F(243,100)*(1+(m+1)*(1+q))
    C=P*(1+2*m*F(243,100)/22)
    lo=(F(floor,S)-(C*err/S)**2)/c.N
    hi=F(floor+len(rows),S*c.N)
    return lo,hi,grad


def generate(code,n):
    import numpy as np
    from scipy.sparse.linalg import splu
    if __package__:
        from . import periodic_energy as el
    else:
        import periodic_energy as el
    A,B,D,H,_=el.arrays(code)
    eps=10.**(-n)
    lu=splu((A.T@A+eps*(D.T@D)).tocsc())
    Y=lu.solve(-(A.T@B+eps*(D.T@H)))
    trials=[]
    for i,e in enumerate(PROBES):
        strain=np.array(e,float)/2
        strain[3:]*=np.sqrt(2.)
        z=[0]*3+[round(x*(T*U)) for x in (Y*strain[None,:]).sum(axis=1)]
        for it in range(4):
            lo,hi,g=residual(code,n,i,z)
            if hi-lo<F(1,10**22):
                break
            du=lu.solve(np.array([a/S for a in g[3:]]))
            for j,x in enumerate(du,3):
                z[j]-=round(x*(T*U))
        assert hi-lo<F(1,10**18) and lo>0,(code,n,i,float(lo),float(hi))
        trials.append(z)
    return trials


def verify(code,n,trials):
    assert len(trials)==5
    bounds=[residual(code,n,i,z)[:2] for i,z in enumerate(trials)]
    assert all(0<lo<=hi and hi-lo<F(1,10**18) for lo,hi in bounds)
    mean=[(sum(v[:4])+v[4]/3)/5 for v in zip(*bounds)]
    return tuple(mean),bounds


def writefile(dest=FILE):
    payload=[]
    for code,n in CASES:
        trials=generate(code,n)
        mean,_=verify(code,n,trials)
        print(code,n,build(code)[0],float(mean[0]),float(mean[1]-mean[0]),flush=True)
        payload.append([code,n,trials])
    raw=json.dumps(payload,separators=(',',':')).encode()
    Path(dest).write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))


def readfile(source=FILE,verbose=True):
    payload=json.loads(gzip.decompress(Path(source).read_bytes()))
    assert [(c,n) for c,n,z in payload]==CASES
    out={}
    for code,n,trials in payload:
        mean,individual=verify(code,n,trials)
        out[code,n]=(mean,individual)
        if verbose:
            print(code,n,build(code)[0],f"{float(mean[0]):.12g}",
                  f"{float(mean[1]-mean[0]):.3g}",flush=True)
    for n,larger in [(6,True),(5,False),(4,True),(1,False)]:
        lo,hi=out["000100",n][0]
        a,b=out["000000",n][0]
        assert lo>b if larger else a>hi
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate",type=Path)
    args=p.parse_args()
    if args.generate:
        writefile(args.generate)
    else:
        readfile()
