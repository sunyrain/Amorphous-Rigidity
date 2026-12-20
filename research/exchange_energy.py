"""Finite-weight, two-sided enclosures for the 64 exchange graphs.

The archived coordinates and the six move groups come from exchange_cube.py.
Only the exact internal rank upper bound 8838 is imported from that work.
The rank of every restricted matrix used here is proved in the calculation.
Run with Python, NumPy, SciPy and a C++17 compiler supporting __int128.
"""
import argparse
import ctypes as ct
import gzip
from functools import lru_cache
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy import sparse as sp
from scipy.linalg import qr
from scipy.sparse.linalg import splu
if __package__:
    from . import exchange_cube as ex
else:
    import exchange_cube as ex

DATA = ex.v.DATA
U = 10**6
D = 102
M = 9648
N = 8840
Q = 100
S = 1 << Q
OUT = 10**18
PROFILES = ((0,"cos",1,1), (1,"cos",1,1), (0,"rad",1,1), (1,"rad",1,1),
            (0,"cos",1,100), (0,"cos",100,1), (0,"cos",10,1),
            (1,"cos",10,1), (1,"cos",100,1), (1,"cos",1,100),
            (0,"weak",1,100), (1,"weak",1,100), (0,"weak",1,4), (1,"weak",1,4),
            (0,"weak",1,16), (1,"weak",1,16))
# Columns omitted from the union (found by pivoting on approximate null vectors).
# Integers are Cartesian velocity indices, zero-based and atom-major.
OMIT = (1831,1845,1854,1989,2006,2040,2041,2118,2137,2139,2200,2352,2361,2410,
        2449,2501,2510,2519,2568,2577,2639,2807,2875,2876,2907,2908,2975,2994,
        3118,3133,3135,3149,3232,3303,3326,3359,3387,3459,3607,3648,3718,3931,
        3951,3953,3985,3993,4032,4092,4094,4123,4135,4152,4161,4180,4181,4202,
        4259,4271,4364,4479,4569,4579,4580,4639,4672,4756,4873,4929,4996,5007,
        5010,5025,5043,5044,5083,5087,5094,5107,5108,5116,5191,5307,5326,5357,
        5402,5443,5452,5491,5498,5569,5622,5680,5742,5782,5861,5899,6036,6040,
        6123,6166,6232,6246,6289,6326,6328,6384,6388,6394,6411,6416,6512,6514,
        6565,6578,6581,6586,6641,6728,6830,6868,6881,6991,6997,7015,7054,7087,
        7101,7164,7208,7213,7256,7318,7466,7589,7599,7601,7618,7664,7673,7712,
        7783,7784,7846,7850,7878,7898,7915,7985,8045,8097,8192,8301,8354,8442,
        8618,8624,8672,8825,8875,8975)


def actual_rows(key):
    bonds = ex.bonds(key)
    adj = [[] for _ in range(3000)]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    assert tuple(map(len, adj)) == ex.v.CAP
    result = bonds+[(j, k, i) for i, nb in enumerate(adj) for j, k in combinations(nb, 2)]
    assert len(result) == len(set(result)) == 9600
    return frozenset(result)


@lru_cache(None)
def row_table():
    base, end = actual_rows("000000"), actual_rows("111111")
    fixed, optional = base & end, base ^ end
    assert (len(fixed),len(optional)) == (9552, 96)
    order = lambda a: (len(a),a)
    table = sorted(fixed,key=order)+sorted(optional,key=order)
    deleted = {}
    for key in ex.NAMES:
        rows = actual_rows(key)
        assert fixed <= rows <= (base|end)
        deleted[key] = [i+6 for i, r in enumerate(table[-96:]) if r not in rows]
        assert len(deleted[key]) == 48
    return table, deleted


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


@lru_cache(2)
def arms(box):
    p = ex.v.centres()
    L = ex.v.BOXES[box]
    out = {}
    for edge in row_table()[0]:
        if len(edge) != 2:
            continue
        i, j = edge
        r, h = ex.v.length_gain(i, j, L)
        d = tuple(y-x+k*s for x,y,k,s in zip(p[i],p[j],h,L))
        assert dot(d, d) == r <= ex.LIM2
        out[i,j], out[j,i] = d,tuple(-x for x in d)
    return out


def scaled(n, den):
    """Truncate S*n/sqrt(den) toward zero, to within one unit."""
    r = isqrt(((n*n) << (2*Q))//den)
    return r if n >= 0 else -r


def terms(key, box, mode, weight, denom):
    """Integer vector / sqrt(positive integer) for each actual physical row.

    'cos': length in angstroms and cosine change times one angstrom.
    'rad': fractional length and angle change in radians. Angle sign is
    immaterial since both displacement and strain derivatives are negated.
    """
    d = arms(box)
    if mode=="weak":
        a,b,n = terms(key,box,"cos",1,1)
        parts = (key,) if len(key)==2 else ((key[2],key[0]),(key[2],key[1]))
        if max(dot(d[p],d[p]) for p in parts) > 2750000**2:
            assert weight==1
            n *= denom
        return a,b,n
    coeff = {}
    b = [0]*6
    def put(i, j, x, a):
        for k in range(3):
            for z, f in ((i,-a[k]), (j,a[k])):
                col = 3*z+k
                coeff[col] = coeff.get(col,0)+f
            b[k] += a[k]*x[k]
            b[k+3] += a[k]*x[(k+1)%3]
    if len(key) == 2:
        i,j = key
        x = d[i,j]
        X = dot(x,x)
        if mode == "cos":
            put(i,j,x,x)
            den = X
        else:
            put(i,j,x,[U*t for t in x])
            den = X*X
    else:
        j,k,i = key
        x,y = d[i,j],d[i,k]
        X,Y,C = dot(x,x),dot(y,y),dot(x,y)
        assert X*Y > C*C
        put(i,j,x,[U*weight*Y*(X*v-C*u) for u,v in zip(x,y)])
        put(i,k,y,[U*weight*X*(Y*u-C*v) for u,v in zip(x,y)])
        den = (X*Y)**2*(X*Y if mode == "cos" else X*Y-C*C)*weight*denom
    return coeff,b,den


def pack(words):
    return np.frombuffer(b''.join(j.to_bytes(16,"little",signed=True) for j in words),
                         dtype=np.uint64).copy()


def build(profile):
    box,mode,w,d = profile
    assert mode in ("cos", "rad", "weak") and w>0 and d>0 and 4*isqrt(ex.LIM2)<min(ex.v.BOXES[box])
    table, deleted = row_table()
    keep = sorted(set(range(9000))-set(OMIT))
    assert len(keep) == N
    address = {i:j for j,i in enumerate(keep)}
    ptr,cols,values,loads = [0],[],[],[]
    affine = np.zeros((6,6),dtype=object)
    move = []
    for t,key in enumerate(table):
        c,b,den = terms(key,*profile)
        for j,v in sorted(c.items()):
            if j in address:
                cols.append(address[j])
                values.append(scaled(v,den))
        ptr.append(len(cols))
        loads.extend(scaled(v,den*U**2) for v in b)
        # Use a common floor for all affine products, even if negative.
        T = np.array([[(x*y*S)//(den*U**2) for y in b] for x in b],dtype=object)
        affine += T
        if t>=M-96:
            move.append(T)
    lo = {key:affine-sum((move[j-6] for j in D0)) for key,D0 in deleted.items()}
    ptr = np.array(ptr,dtype=np.int32)
    cols = np.array(cols,dtype=np.int32)
    A = sp.csr_matrix((np.ldexp(np.asarray(values,float),-Q),cols,ptr),shape=(M,N))
    B = np.ldexp(np.asarray(loads,float),-Q).reshape(M,6)
    assert np.max(np.diff(ptr))<=9 and np.max(np.bincount(cols))<=20
    assert len(ptr) == M+1 and np.all((cols>=0)&(cols<N))
    return A,B,ptr,cols,pack(values),pack(loads),lo


def compile_check(folder, compiler="c++"):
    src = Path(__file__).resolve().with_suffix(".cpp")
    dest = Path(folder)/"energy-check.so"
    subprocess.run([compiler,"-std=c++17","-O3","-fPIC","-shared",str(src),"-o",str(dest)],
                   check=True)
    return library(dest)


def library(path):
    assert sys.byteorder=="little"
    lib = ct.CDLL(str(Path(path).resolve()))
    lib.energy_condition.argtypes = [ct.c_void_p]*4
    lib.energy_condition.restype = ct.c_int64
    lib.energy_step.argtypes = [ct.c_void_p]*8
    lib.energy_step.restype = None
    return lib


def ptrs(*args):
    for a in args:
        if a is not None:
            assert a.flags.c_contiguous
        yield None if a is None else a.ctypes.data


def unpack(a):
    assert a.dtype==np.uint64
    u = a.tobytes()
    return [int.from_bytes(u[i:i+16],"little",signed=True) for i in range(0,len(u),16)]


def check_condition(lib, arrays, lu):
    # The stored ordering may vary with SciPy. It affects speed only.
    _,_,p,c,v,_,_ = arrays
    perm = np.ascontiguousarray(lu.perm_c,dtype=np.int32)
    assert np.array_equal(np.sort(perm),np.arange(N))
    nnz = lib.energy_condition(*ptrs(p,c,v,perm))
    assert 0<nnz<=N*N
    return nnz


def ceil(n,d):
    return -((-n)//d)


def projected(lib, profile, condition=False, verbose=False):
    """Enclose every entry of [B,U]' P [B,U] for the union matrix."""
    assert profile in PROFILES
    data = build(profile)
    A,B,p,c,v,w,lo = data
    H = (A.T@A).tocsc()
    lu = splu(H,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.)
    if condition:
        assert profile[1:] == ("cos",1,1)
        nz = check_condition(lib,data,lu)
        if verbose: print("verified lower factor off-diagonal entries",nz,flush=True)
    rhs = np.zeros((M,D))
    rhs[:,:6]=B
    rhs[-96:,6:]=np.eye(96)
    cur = np.zeros(2*N*D,dtype=np.uint64)
    grad = np.empty((N,D),float)
    record = np.empty(2*(3+D*D),dtype=np.uint64)
    f = A.T@rhs
    for k in range(5):
        step = np.ascontiguousarray(lu.solve(f),dtype=np.float64)
        final = k==4
        lib.energy_step(*ptrs(p,c,v,w,step,cur,grad,record if final else None))
        if verbose: print("refinement",k,"dyadic gradient proposal",abs(grad).max(),flush=True)
        f=grad
    y,r,g,*entries = unpack(record)
    G = np.array(entries,dtype=object).reshape(D,D)
    G += np.triu(G,1).T
    # At input and for every fixed-point product the absolute truncation
    # error is <1/S. Errors below are integer multiples of 1/S.
    dy = ceil(y,S)
    dr = 1+9*(1+dy)
    df = g+20*(1+ceil(r,S)+33*dr)
    # All columns of trial R have norm at most L. Bound G by diagonal data.
    L = 1+isqrt(max(0,max(G.diagonal())+M)//S)
    exp = 25 if profile[1]=="weak" else 22
    err = M+2*L*100*dr+ceil((100*dr)**2,S)+ceil(((1<<exp)*100*df)**2,S)
    if verbose: print("max dyadic y,r,f /S",y/S,r/S,g/S,"L",L,"Gram err",err/S,flush=True)
    assert min(G.diagonal())>=-err
    return G,err,lo


def integer_matrix(A, multiplier):
    return np.array([[int(round(float(v)*multiplier)) for v in row] for row in A],
                    dtype=object)


def inf_norm(A):
    return int(abs(A).sum(axis=1).max())


def compact(G, err, deleted, additional=()):
    """Choose 46 out of 48 deleted-row directions, verify their inverse,
    then enclose the 6x6 Schur complement. All postprocessing is integer.
    """
    u = [*range(6),*additional]
    assert set(u).isdisjoint(deleted)
    d0 = np.ix_(deleted,deleted)
    with np.errstate(all="ignore"):
        w = np.ldexp(G[d0].astype(float),-Q)
        _,v = np.linalg.eigh(w)
        pick = qr(v[:,2:].T,pivoting=True,mode="economic")[2][:46]
        d = [deleted[i] for i in pick]
        assert len(set(d))==46 and min(d)>=6
        W = G[np.ix_(d,d)]
        b = G[np.ix_(d,u)]
        inv = np.linalg.inv(np.ldexp(W.astype(float),-Q))
    # E probes in the deleted rows have rank <=46 after projection by the
    # internal rank upper bound. A nonsingular principal block proves equality.
    P = 1<<64
    Z = integer_matrix(inv,P)
    unit = P*S
    norm = inf_norm(Z)
    eye = np.eye(46,dtype=object)*unit
    defect = inf_norm(eye-Z@W)+46*err*norm
    assert 2*defect < unit, (defect/unit,norm/P)
    invbound = ceil(norm*S,unit-defect)
    # Y/P approximates W^(-1)b. The three dimensional scales S,P,OUT
    # respectively belong to the Gram, trial coefficients, printed output.
    Y = (Z@b + S//2)//S
    for _ in range(10):
        R = b*P-W@Y
        if abs(R).max() < unit >> 57:
            break
        Y += (Z@R + unit//2)//unit
    R = b*P-W@Y
    scale = S*P*P
    C = G[np.ix_(u,u)]*(P*P)-(Y.T@b)*P-b.T@Y*P+Y.T@W@Y
    ell = P+inf_norm(Y.T)
    residual = int(abs(R).max())+err*ell
    error = err*ell*ell + ceil(46*invbound*residual*residual,S)
    out = (OUT*C+scale//2)//scale
    radius = 1+ceil(OUT*error,scale)
    assert np.array_equal(out,out.T)
    return out.tolist(),radius,invbound,defect/unit


def enclosure(data):
    G,err,affine = data
    _,deleted = row_table()
    result = {}
    for key in ex.NAMES:
        C,rad,L,_ = compact(G,err,deleted[key])
        lo = affine[key]
        baseline = (OUT*(lo+4800)+S//2)//S
        assert 4800*OUT*2<S  # one last-digit error for every affine entry
        result[key] = {"C":C, "radius":rad, "affine":baseline.tolist(),
                       "inverse_bound":L}
    return result

PAIR = ("001000","001010")
ARCHIVE = DATA/"exchange_energy.json.gz"


def common_rank(exe):
    """After deleting the six changed rows, every strain can relax."""
    g=ex.solver()
    a,b=PAIR
    edges=np.asarray(sorted(set(ex.bonds(a))&set(ex.bonds(b))),dtype=np.int64)
    out=[]
    for box in ex.v.BOXES:
        pool=g.PairTable.__new__(g.PairTable)
        pool.box=np.array(box,dtype=np.int64)
        pool.x=np.array(ex.v.centres(),dtype=np.int64)%pool.box
        pool.ij=edges
        pool.ds=np.array([ex.v.length_gain(i,j,box)[0] for i,j in edges]+[ex.LIM2+1])
        mask=np.ones(3000,bool)
        stars,bars,d=pool.graph(len(edges),mask)
        assert len(bars)==len(actual_rows(a)&actual_rows(b))==9594
        r,ra,_,motions,_=g.lower(exe,3000,bars,d)
        bounds=[g.upper(pool.x,pool.box,stars,mask,m)[:2] for m in motions]
        assert (r,ra)==tuple(map(min,zip(*bounds)))==(8834,8834)
        out.append([r,ra])
    return out


def check_derivatives(box):
    """Differentiate the three squared sides independently. Also check the
    transposed simple shear gives the very same affine column."""
    d=arms(box)
    def square(i,j,x,v,e):
        # Return half the variation in squared length.
        return sum(x[k]*(v.get(3*j+k,0)-v.get(3*i+k,0)+
                         sum(e.get((k,r),0)*x[r] for r in range(3))) for k in range(3))
    for row in row_table()[0]:
        a,b,den=terms(row,box,"cos",1,1)
        i,j=row[:2]
        if len(row)==2:
            x=d[i,j]
            X=dot(x,x)
            assert den==X
        else:
            h=row[2]
            x,y=d[h,i],d[h,j]
            z=tuple(r-s for r,s in zip(y,x))
            X,Y,Z=dot(x,x),dot(y,y),dot(z,z)
            C=(X+Y-Z)//2
            assert den==(X*Y)**3 and 2*C==X+Y-Z
        def deriv(v,e):
            if len(row)==2:
                return square(i,j,x,v,e)
            xx=square(h,i,x,v,e)
            yy=square(h,j,y,v,e)
            zz=square(i,j,z,v,e)
            return U*((xx+yy-zz)*X*Y-C*(xx*Y+yy*X))
        for atom in row:
            for k in range(3):
                j0=3*atom+k
                assert a[j0]==deriv({j0:1},{})
        for k in range(3):
            h1=(k+1)%3
            assert b[k]==deriv({},{(k,k):1})
            assert b[k+3]==deriv({},{(k,h1):1})==deriv({},{(h1,k):1})
        a2,b2,den2=terms(row,box,"rad",1,1)
        scale=U if len(row)==2 else 1
        assert a2=={k:v*scale for k,v in a.items()} and b2==[v*scale for v in b]
        assert den2==(X*X if len(row)==2 else (X*Y)**2*(X*Y-C*C))


def joint(data):
    G,err,_=data
    _,deleted=row_table()
    result={}
    for a,b in (PAIR,PAIR[::-1]):
        probes=sorted(set(deleted[b])-set(deleted[a]))
        assert len(probes)==6
        C,r,_,_=compact(G,err,deleted[a],probes)
        result[a]={"C":C,"radius":r,"indices":probes}
    return result


def results(folder,verbose=False,compiler="c++"):
    if __package__:
        from . import exchange_energy_locked as locked
    else:
        import exchange_energy_locked as locked
    lib=compile_check(folder,compiler)
    exe=Path(folder)/"rank-check"
    src=Path(__file__).resolve().with_name("gese_md_rank.cpp")
    subprocess.run([compiler,"-std=c++17","-O3",str(src),"-o",str(exe)],check=True)
    ex.verify_all()
    for box in range(2):
        check_derivatives(box)
    rank=common_rank(exe)
    print("Verified the angle derivatives and the six-row deletion",rank,flush=True)
    table=[]
    pairs=[]
    for i,profile in enumerate(PROFILES):
        print("Profile",i,profile,flush=True)
        data=projected(lib,profile,condition=i<2,verbose=verbose)
        table.append(enclosure(data))
        if i<4:
            pairs.append(joint(data))
    endpoints=[{key:locked.evaluate(key,box,verbose) for key in ("001010","011000")}
               for box in range(2)]
    return {"scale":OUT,"profiles":list(map(list,PROFILES)),"common_rank":rank,
            "tables":table,"joint":pairs,"locked":endpoints}


def reserve(data):
    """Permit other sparse orderings to reproduce the archived inequalities."""
    for section in ("tables","joint"):
        for grid in data[section]:
            for z in grid.values():
                z.pop("inverse_bound",None)
                z["radius"]+=max(20,ceil(z["radius"],2))
    for row in data["locked"]:
        for k,v in row.items():
            row[k]=[a+ceil(a,10000)+100 for a in v]
    return data


def archive(data,path=ARCHIVE):
    payload=json.dumps(reserve(data),sort_keys=True,separators=(",",":")).encode()
    Path(path).write_bytes(gzip.compress(payload,compresslevel=9,mtime=0))


def compare(data,path=ARCHIVE):
    ref=json.loads(gzip.decompress(Path(path).read_bytes()))
    for key in ("scale","profiles","common_rank"):
        assert data[key]==ref[key]
    for section in ("tables","joint"):
        assert len(data[section])==len(ref[section])
        for grid,other in zip(data[section],ref[section]):
            assert set(grid)==set(other)
            for key,c in grid.items():
                z=other[key]
                U=np.array(c["C"],dtype=object)
                V=np.array(z["C"],dtype=object)
                assert U.shape==V.shape
                assert abs(U-V).max()+c["radius"]<=z["radius"], (section,key)
                for tag in ("indices","affine"):
                    assert z.get(tag)==c.get(tag)
    assert len(data["locked"])==len(ref["locked"])==2
    for row,other in zip(data["locked"],ref["locked"]):
        assert set(row)==set(other)
        for key,v in row.items():
            assert len(v)==len(other[key])==5
            assert all(x<=y for x,y in zip(v,other[key])),key


def main():
    if not __debug__:
        raise SystemExit("Assertions are required. Please run without -O.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,help="write a new compressed table instead of checking")
    ap.add_argument("--compiler",default="c++")
    ap.add_argument("--verbose",action="store_true")
    arg=ap.parse_args()
    with tempfile.TemporaryDirectory(prefix="exchange-energy-") as folder:
        data=results(folder,arg.verbose,arg.compiler)
    if arg.output:
        archive(data,arg.output)
        print("Saved enclosed energies to",arg.output)
    else:
        compare(data)
        print("All computed intervals and locked-row upper bounds lie inside the archive.")


if __name__=="__main__":
    main()
