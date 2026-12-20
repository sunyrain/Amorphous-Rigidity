"""Numerical relaxed elasticity of the rational 380-atom examples.

Unit cost for relative stretch, unit cost per radian for an angle,
and adjustable cost per radian of torsion. No experimental force
constants or residual forces. Exact rank tests are in periodic_geometry.
"""
import argparse
import csv
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import linalg as la
from scipy import sparse as sp
from scipy.sparse.linalg import splu
if __package__:
    from . import periodic_geometry as pg
else:
    import periodic_geometry as pg
c=pg.c
M=3*(c.N-1)
PARAMETERS=(0.,1e-12,1e-10,1e-8,1e-6,1e-5,1e-4,1e-3,1e-2,1e-1,1.)
STATES=["000000","100000","200000","110000","220000","111000",
        "222000","000010","000001","000011","000100"]


def norm(x):
    return math.sqrt(x@x)


def mandel(d,u):
    # u dot E d for an orthonormal basis in the Frobenius inner product
    return np.r_[u*d,(u*np.roll(d,-1)+d*np.roll(u,-1))/math.sqrt(2)]


def d_bend(x,y):
    u=x/norm(x)
    v=y/norm(y)
    z=np.clip(u@v,-1.,1.)
    w=math.sqrt(1-z*z)
    return (z*u-v)/(norm(x)*w),(z*v-u)/(norm(y)*w)


def d_twist(x,h,y):
    # x=j->i, h=j->k, y=k->l. Oriented angle around h from x to y.
    t=h/norm(h)
    a,b=np.cross(t,x),np.cross(t,y)
    dx=-a/(a@a)
    dy=b/(b@b)
    dh=-((x@t)*dx+(y@t)*dy)/norm(h)
    return dx,dh,dy


def arrays(code,angle=1.,source=pg.COORDS):
    edits,swap=pg.getrules(code)
    ge,bonds=c.atom_graph(edits,swap)
    coords=pg.coordinates(code,source)
    L=coords[0]/pg.U
    p=np.asarray(coords[1],float)/pg.U
    adj=c.adjacency(ge,bonds)
    rows=[]
    ii=[]
    jj=[]
    vv=[]
    gauge=[]
    def delta(i,j,s):
        return p[j]-p[i]+L*np.asarray(s)
    def put(diffs,scale=1.):
        w=np.zeros(6)
        for i,j,x,q in diffs:
            w+=mandel(x,q)
            for a,y in [(i,-q),(j,q)]:
                if a:  # Fix the translation by setting u_0=0
                    for k in range(3):
                        ii.append(len(rows));jj.append(3*(a-1)+k);vv.append(scale*y[k])
        rows.append(scale*w)

    for i,j,g in bonds:
        x=delta(i,j,g)
        put([(i,j,x,x/(x@x))])
    for i,nb in enumerate(adj):
        for (j,a),(k,b) in combinations(nb,2):
            x=delta(i,j,a);y=delta(i,k,b)
            dx,dy=d_bend(x,y)
            put([(i,j,x,dx),(i,k,y,dy)],math.sqrt(angle))
    split=len(rows)
    for j,k,g in bonds:
        h=delta(j,k,g)
        for i,t in adj[j]:
            if i==k:continue
            x=delta(j,i,t)
            for l,u in adj[k]:
                if l==j or i==l:continue
                y=delta(k,l,u)
                a,b,d=d_twist(x,h,y)
                if all(v not in ge for v in (i,j,k,l)):
                    z=next(v for v,_ in adj[i] if v!=j)
                    w=next(v for v,_ in adj[l] if v!=k)
                    if z not in ge and w not in ge:
                        assert len({z,i,j,k,l,w})==6
                        gauge.append(len(rows)-split)
                put([(j,i,x,a),(j,k,h,b),(k,l,y,d)])
    assert len(gauge)==27-3*sum(k!="0" for k in code[:3])
    A=sp.coo_matrix((vv,(ii,jj)),shape=(len(rows),M)).tocsr()
    B=np.array(rows)
    return A[:split],B[:split],A[split:],B[split:],np.array(gauge)


def lsq(A,B,method="sparse"):
    """Compute minimized Gram matrix, residual and displacements."""
    if method=="qr":
        u,_,rank,_=la.lstsq(A.toarray(),-B,lapack_driver='gelsy',cond=1e-13)
        if rank!=M:raise ValueError("unresolved numerical rank")
    else:
        lu=splu((A.T@A).tocsc())
        u=lu.solve(-A.T@B)
        for _ in range(3):u-=lu.solve(A.T@(B+A@u))
    r=B+A@u
    return r.T@r,r,u


def calculate(data,eps,method="sparse"):
    A,B,D,H,gauge=data
    if eps>0:
        scale=math.sqrt(eps)
        X=sp.vstack([A,D*scale],format='csr')
        Y=np.vstack([B,H*scale])
    elif eps==0:
        # Pin exactly the chain-internal mechanisms at no extra energy.
        X=sp.vstack([A,D[gauge]],format='csr')
        Y=np.vstack([B,H[gauge]])
    else:
        raise ValueError("negative torsion")
    C,r,u=lsq(X,Y,method)
    if eps==0:
        assert np.linalg.norm(r[len(B):])<2e-6
    return C/c.N,np.linalg.norm(X.T@r),u


def averages(C):
    K=sum(C[i,j] for i in range(3) for j in range(3))/9
    G=(np.trace(C)-3*K)/10
    return [G,K,*list(np.diag(C)[3:]/2)]


def export(path,states=STATES,angle=1.,qr=False):
    with Path(path).open("w",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(["code","angular","torsion","Gmean","K","Gxy","Gyz","Gzx",
                         *(f"eig{i}" for i in range(1,7)),"force_norm"])
        for code in states:
            data=arrays(code,angle)
            for eps in PARAMETERS:
                C,r,_=calculate(data,eps,"qr" if qr else "sparse")
                values=[*averages(C),*np.linalg.eigvalsh(C),r]
                assert np.isfinite(values).all() and r<1e-6
                writer.writerow([code,angle,eps,*[f"{v:.12g}" for v in values]])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--states",nargs="+",default=STATES)
    p.add_argument("--angle",type=float,default=1.)
    p.add_argument("--qr",action="store_true")
    args=p.parse_args()
    if not args.angle>0:p.error("positive angle cost required")
    export(args.output,args.states,args.angle,args.qr)
