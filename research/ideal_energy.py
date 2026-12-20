"""Certified ranks and finite-weight responses at actual algebraic coordinates."""
from itertools import combinations
from pathlib import Path
import argparse
import ctypes
import json
from math import isqrt
import subprocess
import sys
import tempfile
import numpy as np
from scipy import sparse as sp, linalg as la
from scipy.sparse.linalg import splu
from flint import arb, ctx
if __package__:
    from . import exchange_energy as ee, ideal_exchange as ie
else:
    import exchange_energy as ee, ideal_exchange as ie

M,N,D=9600,8839,6
Q=118
S=1<<Q
OUT=10**18
CONTACT_SCALE=10**22
FAMILIES=(ie.Family(True,False),ie.Family(True,True))
RECORD=ie.v.DATA/"ideal_energy.json"


def dyad(x):
    z=x*S
    a=int(z.mid().floor().unique_fmpz())
    assert abs(z-a)<2
    return a


def rows(f,key,pts,mode):
    # The radian rows use -delta(theta). The sign is shared by the
    # internal and strain columns and drops out of the energy.
    assert mode in ("cos","rad")
    slots=f.slots(key)
    def arm(i,j):
        a,b=slots[i],slots[j]
        return ie.add(ie.sub(pts[b],pts[a]),ie.mul(arb(1)/ie.v.U,f.shift(a,b)))
    bonds=ie.ex.bonds(key)
    ds={}
    for i,j in bonds:
        x=arm(i,j)
        X=ie.norm2(x)
        assert X>4 and X<6
        norm=X.sqrt()
        ds[i,j]=(x,norm)
        ds[j,i]=(ie.mul(-1,x),norm)
        g=ie.mul(1/(norm if mode=="cos" else X),x)
        yield ((i,j,x,g),)
    for i,nb in enumerate(ie.adj(bonds)):
        for j,k in combinations(nb,2):
            x,h=ds[i,j]
            y,t=ds[i,k]
            u=ie.dot(x,y)
            d=h*t if mode=="cos" else ((h*t)**2-u*u).sqrt()
            assert d>3
            a=ie.mul(1/d,ie.sub(y,ie.mul(u/(h*h),x)))
            b=ie.mul(1/d,ie.sub(x,ie.mul(u/(t*t),y)))
            yield ((i,j,x,a),(i,k,y,b))


def matrix(f,key,pts,mode):
    values=[];loads=[];col=[];p=[0]
    with ctx.workprec(300):
        for blocks in rows(f,key,pts,mode):
            c={}
            b=[arb(0)]*6
            for i,j,x,g in blocks:
                for l in range(3):
                    for t,a in ((i,-g[l]),(j,g[l])):
                        u=3*t+l
                        c[u]=c.get(u,0)+a
                    b[l]+=x[l]*g[l]
                    b[3+l]+=x[(l+1)%3]*g[l]
            for h in sorted(c):
                col.append(h)
                values.append(dyad(c[h]))
            p.append(len(col))
            loads.extend(map(dyad,b))
    assert len(p)==M+1 and len(loads)==M*D
    assert max(map(abs,values))<=2*S and max(map(abs,loads))<=3*S
    p=np.array(p,dtype=np.int32)
    col=np.array(col,dtype=np.int32)
    assert max(np.diff(p))<=9 and max(np.bincount(col))<=20
    A=sp.csr_matrix((np.ldexp(np.asarray(values,float),-Q),col,p),shape=(M,9000))
    B=np.ldexp(np.asarray(loads,float),-Q).reshape(M,D)
    return A,B,p,col,values,loads


def guess(A):
    """Propose an independent column set. The proposal is not trusted."""
    H=(A.T@A).tocsc()+sp.eye(A.shape[1],format='csc')*1e-11
    lu=splu(H,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.)
    y=np.random.default_rng(17).standard_normal((9000,180))
    with np.errstate(all="ignore"):
        for _ in range(2):
            x=lu.solve(y)*1e-11
            y,_,_=la.svd(x,full_matrices=False)
        I=la.qr(y[:,:161].T,pivoting=True,mode="economic")[2][:161]
    return sorted(map(int,I))


def restrict(data,omit):
    A,B,p,col,c,b=data
    cols=np.setdiff1d(np.arange(9000),omit)
    assert len(cols)==N and len(omit)==161
    ren=np.full(9000,-1,dtype=np.int32)
    ren[cols]=np.arange(N,dtype=np.int32)
    take=np.flatnonzero(ren[col]>=0)
    p0=np.searchsorted(take,p).astype(np.int32)
    col0=np.ascontiguousarray(ren[col[take]])
    c0=[c[i] for i in take]
    J=A[:,cols].tocsr()
    assert np.array_equal(J.indptr,p0) and np.array_equal(J.indices,col0)
    return J,B,p0,col0,c0,b


def compile_lib(tmp,compiler="c++"):
    assert sys.byteorder=="little"
    src=Path(__file__).resolve().with_suffix(".cpp")
    dest=Path(tmp)/"verify-ideal.so"
    subprocess.run([compiler,"-std=c++17","-O3","-fPIC","-shared",str(src),"-o",str(dest)],
                   check=True)
    lib=ctypes.CDLL(str(dest.resolve()))
    lib.verify.argtypes=[ctypes.c_void_p]*4+[ctypes.c_int]*2+[ctypes.c_void_p]*3+[ctypes.c_int]
    lib.propose_solve.argtypes=[ctypes.c_void_p]*4+[ctypes.c_int]
    lib.propose_solve.restype=None
    lib.verify.restype=ctypes.c_int64
    return lib


class Trial:
    def __init__(self,lib,perm,p,i,x):
        self.lib=lib
        self.perm=perm
        self.order=np.argsort(perm)
        self.arrays=p,i,x
    def solve(self,b):
        t=np.ascontiguousarray(b[self.order],dtype=np.float64)
        assert t.shape[0]==N and t.ndim==2
        self.lib.propose_solve(*ee.ptrs(*self.arrays,t),t.shape[1])
        return t[self.perm]


def verify(lib,data,lu,exp=80):
    _,_,p,col,c,b=data
    perm=np.ascontiguousarray(lu.perm_c,dtype=np.int32)
    assert np.array_equal(np.sort(perm),np.arange(N))
    assert len(c)==len(col)==p[-1] and max(col)<N and min(col)>=0
    assert max(map(abs,c))<=2*S and max(map(abs,b))<=3*S
    a=ee.pack(c)
    cap=4000000
    arrays=(np.empty(N+1,np.int32),np.empty(cap,np.int32),np.empty(cap,np.float64))
    nnz=lib.verify(*ee.ptrs(p,col,a,perm),exp,len(p)-1,*ee.ptrs(*arrays),cap)
    assert nnz>0,(nnz,exp)
    assert S>>exp > 2*N*(N+20+13)
    return Trial(lib,perm,*arrays)


def affine(b):
    B=np.array(b,dtype=object).reshape(M,D)
    T=B.T@B
    assert 2*OUT*M*(12*S+4)<S*S
    return ((T*OUT+(S*S)//2)//(S*S)).tolist()


def solve(data,lu,verbose=False,scale=OUT):
    A,B,p,col,c,b=data
    # Row/column indices for exact sparse products. All object-array
    # entries are Python integers. Repeated indices implement summation.
    ix=np.repeat(np.arange(A.shape[0]),np.diff(p))
    ord0=np.argsort(col,kind="stable")
    tr=ix[ord0]
    val=np.array(c,dtype=object)[:,None]
    tval=val[ord0]
    assert np.all(np.diff(p)>0) and np.all(np.bincount(col)>0)
    ptr=np.r_[0,np.cumsum(np.bincount(col))]
    assert A.shape[0]<10000 and all(np.bincount(col)<=20)
    assert max(map(abs,c))<=2*S and max(map(abs,b))<=3*S
    base=np.array(b,dtype=object).reshape(B.shape)*S
    y=np.zeros((N,B.shape[1]),dtype=object)
    force=A.T@B
    for j in range(22):
        trial=lu.solve(force)
        y+=np.array([int(float(t)*S) for t in trial.flat],dtype=object).reshape(N,B.shape[1])
        R=base-np.add.reduceat(val*y[col],p[:-1],axis=0)
        F=np.add.reduceat(tval*R[tr],ptr[:-1],axis=0)
        force=np.ldexp(np.asarray(F,float),-3*Q)
        if verbose: print("force",j,float(np.max(abs(force))),flush=True)
        if abs(F).max() < S**3//10**27:
            break
    U=S*S
    T=R.T@R
    dy=abs(y).max()
    dr=2*S+18*dy
    df=abs(F).max()+20*(2*abs(R).max()+(2*S+2)*dr)
    L=1+isqrt(max(T.diagonal())//(U*U))
    # Common sigma_min > 2^-43 includes the radian normalization.
    err=2*L*100*dr*U+(100*dr)**2+ee.ceil(((1<<43)*100*df)**2,U)
    out=((scale*T+U*U//2)//(U*U)).tolist()
    radius=1+ee.ceil(scale*err,U*U)
    assert radius<10**8,(radius,dy/S,df/(U*S))
    if verbose: print("trial size",dy/S,"force bound",df/(U*S),"radius",radius,flush=True)
    return out,radius


def calculate(tmp,gauge=None,compiler="c++",verbose=False):
    lib=compile_lib(tmp,compiler)
    result={}
    for f in FAMILIES:
        x=ie.real_sample(f,return_points=True,prec=300)
        result[f.key]={}
        for k in f.names:
            print(f.key,k,flush=True)
            item=result[f.key][k]={}
            for mode in ("cos","rad"):
                system=matrix(f,k,x,mode)
                if mode=="cos":
                    omit=guess(system[0]) if gauge is None else gauge[f.key+k]
                    item["omit"]=omit
                data=restrict(system,omit)
                A=data[0]
                if mode=="cos" or k=="pair6":
                    lu=splu((A.T@A).tocsc(),permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.)
                    if mode=="cos":
                        lu=verify(lib,data,lu,80)
                        if verbose: print("verified triangular factor entries",lu.arrays[0][-1],flush=True)
                item[mode]=z={"affine":affine(data[-1])}
                if k=="pair6":
                    z["C"],z["radius"]=solve(data,lu,verbose)
                if mode=="cos":
                    extra=restrict(append_contacts(f,k,x,system),omit)
                    A=extra[0]
                    lu=splu((A.T@A).tocsc(),permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.)
                    lu=verify(lib,extra,lu)
                    J,r=solve(extra,lu,verbose,CONTACT_SCALE)
                    item["joint"]={"C":J,"radius":r,"pairs":list(map(list,contacts(f,k)))}
    return {"scale":OUT,"contact_scale":CONTACT_SCALE,"data":result}


def contacts(f,k):
    z=set(f.slots(k))
    pairs=[(f.ident[i],f.ident[j]) for i,j in sorted(f.framework()[3]) if i in z and j in z]
    assert len(pairs)==(4 if f.wide else 6)
    return pairs


def append_contacts(f,key,pts,data):
    """Add only the lengths of all active tight nonbonded pairs and load
    probes on these rows. Do not change the chemical graph or its angles."""
    A,B,p,col,c,b=data
    offset=list(p); columns=list(col); val=list(c)
    loads=list(b)
    z=f.slots(key)
    pairs=contacts(f,key)
    h=len(pairs)
    with ctx.workprec(300):
        for i,j in pairs:
            d=ie.add(ie.sub(pts[z[j]],pts[z[i]]),ie.mul(arb(1)/ie.v.U,f.shift(z[i],z[j])))
            L=ie.norm2(d).sqrt()
            assert abs(L-arb(297)/100)<arb("1e-40")
            v=ie.mul(1/L,d)
            terms={3*a+l:s*v[l] for a,s in ((i,-1),(j,1)) for l in range(3)}
            for a in sorted(terms):
                columns.append(a)
                val.append(dyad(terms[a]))
            offset.append(len(columns))
            loads.extend(dyad(v[l]*d[l]) for l in range(3))
            loads.extend(dyad(v[l]*d[(l+1)%3]) for l in range(3))
    p=np.array(offset,dtype=np.int32)
    col=np.array(columns,dtype=np.int32)
    assert max(np.diff(p))<=9 and max(np.bincount(col))<=20
    A=sp.csr_matrix((np.ldexp(np.asarray(val,float),-Q),col,p),shape=(M+h,9000))
    b=np.zeros((M+h,D+h),dtype=object)
    b[:,:D]=np.array(loads,dtype=object).reshape(M+h,D)
    b[-h:,D:]=np.eye(h,dtype=object)*S
    return A,np.ldexp(b.astype(float),-Q),p,col,val,b.reshape(-1).tolist()


def upper(tmp,compiler="c++"):
    """Verify both rank upper bounds at the fixed gains. Also check that
    a winding patch with h=3 contains the endpoints of all extra springs.
    The generic upper bounds hold on all specializations by continuity
    of the relevant polynomial minors in squared rod coordinates.
    """
    src=Path(__file__).resolve().with_name("gese_md_rank.cpp")
    exe=Path(tmp)/"eliminate"
    subprocess.run([compiler,"-std=c++17","-O3",str(src),"-o",str(exe)],check=True)
    g=ie.ex.solver()
    for key in ("pair0","pair6"):
        E=np.array(ie.ex.bonds(key),dtype=np.int64)
        mask=np.ones(3000,bool)
        pool=g.PairTable.__new__(g.PairTable)
        pool.box=np.array(ie.BOX,dtype=np.int64)
        pool.x=np.array(ie.v.centres(),dtype=np.int64)%pool.box
        pool.ij=E
        pool.ds=np.array([ie.v.length_gain(i,j,ie.BOX)[0] for i,j in E]+[ie.ex.LIM2+1])
        stars,bars,d=pool.graph(len(E),mask)
        _,_,_,motions,_=g.lower(exe,3000,bars,d)
        fixed,augmented=map(min,zip(*(g.upper(pool.x,pool.box,stars,mask,m)[:2]
                                      for m in motions)))
        assert fixed==N and augmented==(N if key=="pair0" else N+6)
        assert g.upper(pool.x,pool.box,stars,mask,motions[0])[0]==N
        groups=g.partition(pool.x,pool.box,stars,mask,motions[0])
        inside=max(groups,key=len)
        links={tuple(sorted((i,j))) for i in inside for j in stars[i]}
        members={i for pair in links for i in pair}
        n,h,_=g.winding(links,pool.x,pool.box)
        assert (n,h)==(2591,3)
        for f in FAMILIES:
            assert all(i in members and j in members for i,j in contacts(f,key))


def reserve(result):
    for family in result["data"].values():
        for key,item in family.items():
            for kind in ("cos","rad","joint"):
                if "radius" in item[kind]:
                    z=item[kind]
                    z["radius"]=max(100,4*z["radius"])
    return result


def compare(result,reference):
    assert result["scale"]==reference["scale"]==OUT
    assert result["contact_scale"]==reference["contact_scale"]==CONTACT_SCALE
    assert result["data"].keys()==reference["data"].keys()
    for family,group in result["data"].items():
        for key,item in group.items():
            old=reference["data"][family][key]
            assert item["omit"]==old["omit"]
            for mode in ("cos","rad","joint"):
                left,right=item[mode],old[mode]
                assert left.get("affine")==right.get("affine")
                assert left.get("pairs")==right.get("pairs")
                if "C" in left:
                    d=np.array(left["C"],dtype=object)-np.array(right["C"],dtype=object)
                    assert abs(d).max()+left["radius"]<=right["radius"],(family,key,mode)


def main():
    if not __debug__:
        raise SystemExit("Run without -O to verify each assertion.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--compiler",default="c++")
    ap.add_argument("--verbose",action="store_true")
    ap.add_argument("--output",type=Path,help="regenerate independent column choices and save")
    opt=ap.parse_args()
    if opt.output:
        gauge=None
    else:
        ref=json.loads(RECORD.read_text())
        gauge={f+k:r["omit"] for f,group in ref["data"].items() for k,r in group.items()}
    with tempfile.TemporaryDirectory(prefix="ideal-energy-") as tmp:
        upper(tmp,opt.compiler)
        result=calculate(tmp,gauge,opt.compiler,opt.verbose)
    if opt.output:
        opt.output.write_text(json.dumps(reserve(result),separators=(",",":"))+"\n")
        print("Saved",opt.output)
    else:
        compare(result,ref)
        print("All four real algebraic samples and their load bounds were verified.")


if __name__=="__main__":
    main()
