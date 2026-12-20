"""Rigorous upper bound for the weak-row endpoint in exchange_energy.py.

Pick trial velocities with every short length and included angle exactly
locked. Floating point choices are not trusted. The final strong equations
are checked over the rationals. Each weak-row energy is rounded upward.
"""
from fractions import Fraction
from math import gcd
from collections import defaultdict
import numpy as np
import scipy.linalg as la
from scipy import sparse as sp
from scipy.sparse.linalg import splu
if __package__:
    from . import exchange_energy as ee
else:
    import exchange_energy as ee

LOADS = ((0,0,0,1,0,0),(0,0,0,0,1,0),(0,0,0,0,0,1),
         (21,-21,0,-40,-27,-63), (6076,-6076,0,-12975,245,620))
S = 10**25
OUT = 10**18


def locked_components(key, box):
    """Strong components with integer local positions. Zero periods are mandatory."""
    d = ee.arms(box)
    strong = []
    weak = []
    adj = [[] for _ in range(3000)]
    for row in sorted(ee.actual_rows(key),key=lambda t:(len(t),t)):
        i,j = row[:2]
        arms = ((i,j),) if len(row)==2 else ((row[2],i),(row[2],j))
        if any(ee.dot(d[a],d[a])>2750000**2 for a in arms):
            weak.append(row)
            continue
        if len(row)==2:
            adj[i].append(j)
            adj[j].append(i)
        strong.append(row)
    ids = {}
    p = {}
    parts = []
    for i in range(3000):
        if i in p:
            continue
        todo=[i]
        p[i]=(0,0,0)
        part=[]
        while todo:
            j=todo.pop()
            ids[j]=len(parts)
            part.append(j)
            for t in adj[j]:
                r=tuple(x+y for x,y in zip(p[j],d[j,t]))
                if t in p:
                    assert p[t]==r
                else:
                    p[t]=r
                    todo.append(t)
        parts.append((sorted(part),[]))
    assert len(parts)==1116 and max(len(v) for v,_ in parts)==51
    for row in strong:
        i,j=row[:2]
        assert ids[i]==ids[j]
        v=tuple(b-a for a,b in zip(p[i],p[j]))
        assert any(v)
        # A locked angle and its two locked arms give a locked third side.
        eq={3*t+k:s*v[k] for k in range(3) for t,s in ((i,-1),(j,1))}
        parts[ids[i]][1].append(eq)
    return weak,parts,p


def proposal(weak,parts,p,box):
    """Numerically approximate the constrained minimum. Two extra pins
    remove a two-dimensional kernel. Feasibility is checked separately."""
    jj=[];ii=[];vv=[]
    pin=set(ee.OMIT)
    size=0
    for part,rows in parts:
        cols=[3*i+k for i in part for k in range(3) if 3*i+k not in pin]
        if not cols:
            continue
        a=np.array([[row.get(j,0) for j in cols] for row in rows],float)
        if rows:
            basis=la.null_space(a,rcond=1e-11)
        else:
            basis=np.eye(len(cols))
        j,k=np.nonzero(basis)
        ii.extend(cols[t] for t in j)
        jj.extend(size+k)
        vv.extend(basis[j,k])
        size+=basis.shape[1]
    T=sp.csr_matrix((vv,(ii,jj)),shape=(9000,size))
    ii=[];jj=[];vv=[];b=[]
    for m,t in enumerate(weak):
        a,f,den=ee.terms(t,box,"cos",1,1)
        den=den**.5
        b.append(np.array(f,float)/den/ee.U)
        for j,x in a.items():
            ii.append(m);jj.append(j);vv.append(x/den)
    M=sp.csr_matrix((vv,(ii,jj)),shape=(len(weak),9000))
    shift=np.zeros((9000,6),float)
    for j in range(9000):
        i,k=divmod(j,3)
        shift[j,k]=p[i][k]/ee.U
        shift[j,k+3]=p[i][(k+1)%3]/ee.U
    rhs=(M@shift-np.array(b))
    A=(M@T).tocsr()
    H=(A.T@A).tocsc()
    lu=splu(H+sp.eye(size,format="csc")*1e-14,permc_spec="MMD_AT_PLUS_A",
            diag_pivot_thresh=0.)
    v=lu.solve(np.random.default_rng(357).standard_normal((size,2)))
    hit=la.qr(v.T,pivoting=True,mode="economic")[2][:2]
    keep=np.setdiff1d(np.arange(size),hit)
    A=A[:,keep]
    H=(A.T@A).tocsc()
    lu=splu(H,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.)
    y=lu.solve(A.T@rhs)
    for _ in range(4):
        y+=lu.solve(A.T@(rhs-A@y))
    return T[:,keep]@y


def correct(part, rows, v):
    """Project dyadic guesses onto the exact nullspace of each component.
    Bareiss-style integer row subtraction with primitive normalization.
    """
    cols=[3*i+j for i in part for j in range(3)]
    if rows:
        a=np.array([[row.get(j,0) for j in cols] for row in rows],float)
        cols=[cols[k] for k in la.qr(a,pivoting=True,mode="economic")[2]]
    piv={}
    for row in rows:
        h={j:x for j,x in row.items() if x}
        for col in cols:
            if col not in h:
                continue
            if col not in piv:
                piv[col]=h
                break
            r=piv[col]
            x,y=r[col],h[col]
            h={j:x*h.get(j,0)-y*r.get(j,0) for j in h.keys()|r.keys()}
            d=gcd(*h.values())
            h={j:z//d for j,z in h.items() if z}
    z={}
    for j in reversed(cols):
        if j in piv:
            row=piv[j]
            z[j]=[-sum((x*z[k][l] for k,x in row.items() if k!=j),Fraction(0))/row[j]
                  for l in range(6)]
        else:
            z[j]=[Fraction(float(x)) for x in v[j]]
    for row in rows:
        assert all(sum(x*z[j][l] for j,x in row.items())==0 for l in range(6))
    return z


def evaluate(key, box, verbose=False):
    weak,parts,p=locked_components(key,box)
    trial=proposal(weak,parts,p,box)
    z={}
    for part,rows in parts:
        z.update(correct(part,rows,trial))
    assert len(z)==9000
    vel={}
    for j,r in z.items():
        i,k=divmod(j,3)
        r[k]-=Fraction(p[i][k],ee.U)
        r[k+3]-=Fraction(p[i][(k+1)%3],ee.U)
        vel[j]=[int(S*ee.dot(r,e)) for e in LOADS]
    ans=[0]*len(LOADS)
    for row in weak:
        c,b,den=ee.terms(row,box,"cos",1,1)
        for f,e in enumerate(LOADS):
            num=ee.dot(b,e)*(S//ee.U)+sum(y*vel[j][f] for j,y in c.items())
            # Each velocity component has truncation error <1/S.
            bound=abs(num)+sum(abs(y) for y in c.values())
            ans[f]+=ee.ceil(OUT*bound**2,S*S*den)
    if verbose: print("fixed short rows",box,key, [x/OUT for x in ans],flush=True)
    return ans
