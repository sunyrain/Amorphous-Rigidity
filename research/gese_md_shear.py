"""Certified upper bounds on normalized relaxed xy response in one RMC box.

The sparse solve proposes a field. Integer postprocessing evaluates the
original stretch and cosine rows, not the bars used only in the rank tests.
"""
from itertools import combinations
from math import isfinite
from pathlib import Path
import argparse
import gzip

import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import splu

from gese_md_elastic import PairTable,REPORTED,centres,certificate

MICRO=10**6
SCALE=10**10
PREC=10**24


def arms(pool,m):
    nbr=[[] for _ in pool.x]
    for i,j in pool.ij[:m]:
        a=pool.x[j]-pool.x[i]
        a=a-(2*a+pool.box)//(2*pool.box)*pool.box
        nbr[i].append((j,tuple(map(int,a))))
        nbr[j].append((i,tuple(map(int,-a))))
    return nbr


def proposal(nbr):
    rows=[]
    cols=[]
    vals=[]
    f=[]
    def emit(j,v):
        rows.extend([len(f)]*3)
        cols.extend([3*j,3*j+1,3*j+2])
        vals.extend(v)
    for i,t in enumerate(nbr):
        q=[]
        for j,d in t:
            a=np.array(d,dtype=float)/MICRO
            aa=a@a
            q.append((j,a,aa))
            if j<=i:continue
            u=a/np.sqrt(aa)
            emit(j,u)
            emit(i,-u)
            f.append(u[0]*a[1])
        for (j,a,aa),(k,b,bb) in combinations(q,2):
            c=a@b
            u=(b-a*(c/aa))/np.sqrt(aa*bb)
            w=(a-b*(c/bb))/np.sqrt(aa*bb)
            emit(j,u)
            emit(k,w)
            emit(i,-u-w)
            f.append(u[0]*a[1]+w[0]*b[1])
    A=coo_matrix((vals,(rows,cols)),shape=(len(f),3*len(nbr))).tocsr()
    f=np.array(f)
    H=(A.T@A).tocsc()
    trial=np.zeros(A.shape[1])
    base=float(np.sum(f*f))
    best=base
    for shift in (1e-9,1e-11,1e-13):
        try:
            lu=splu(H+shift*eye(H.shape[0],format='csc'),
                     permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.)
        except RuntimeError:continue
        w=np.zeros(A.shape[1])
        for _ in range(4):
            res=A@w+f
            obj=float(np.sum(res*res))
            if isfinite(obj) and obj<best:
                trial=w.copy()
                best=obj
            w-=lu.solve(A.T@res)
    out=trial
    assert np.abs(out).max()*SCALE < 2**62
    return np.rint(out.reshape(-1,3)*SCALE).astype(np.int64).tolist(),best/base


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def exact_terms(nbr,c):
    """Every output is a pair (numerator, denominator) of Python integers."""
    for i,t in enumerate(nbr):
        q=[]
        for j,a in t:
            v=[s-r for s,r in zip(c[j],c[i])]
            v[0]+=a[1]*(SCALE//MICRO)
            aa=dot(a,a)
            av=dot(a,v)
            if i<j:yield av*av,SCALE*SCALE*aa
            q.append((a,v,aa,av))
        for (a,v,aa,av),(b,w,bb,bw) in combinations(q,2):
            z=(dot(a,w)+dot(b,v))*aa*bb-dot(a,b)*(av*bb+bw*aa)
            yield (MICRO*z)**2,SCALE*SCALE*(aa*bb)**3


def bound(nbr,c):
    """Ceil each trial term and floor each affine one at 10^-24."""
    hi=sum((p*PREC+q-1)//q for p,q in exact_terms(nbr,c))
    lo=sum(p*PREC//q for p,q in exact_terms(nbr,[[0,0,0]]*len(c)))
    assert lo>0
    return hi,lo


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('solver',type=Path)
    ap.add_argument('--store',type=Path,help='write a compressed file of integer witnesses')
    args=ap.parse_args()
    out=['m,id,ux,uy,uz']
    x,ge=centres()
    pool=PairTable(x,REPORTED,3_250_000)
    for m in (3500,3509,3518,3600,3666,3734,3954):
        row,_=certificate(args.solver.resolve(),pool,ge,m)
        nbr=arms(pool,m)
        c,approx=proposal(nbr)
        hi,lo=bound(nbr,c)
        assert row['xy_lower']==1 and abs(approx-hi/lo)<1e-10
        out.extend(','.join(map(str,(m,i,*w))) for i,w in enumerate(c,1))
        print(m,row['q'],row['xy_lower'],max(abs(v) for z in c for v in z)/SCALE,
              hi,lo,hi/lo,approx,flush=True)
    if args.store:
        raw=('\n'.join(out)+'\n').encode('ascii')
        args.store.write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))


if __name__=='__main__':main()
