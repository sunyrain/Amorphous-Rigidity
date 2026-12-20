"""Quantitative stability of the matched pair under all-site disorder.

A numerical proposal is followed by exact integer checks of a Laurent
product and a Bernstein subdivision on a few small real parameter cubes.
See MATCHED_TORUS.md. Run with Python, NumPy, SciPy and C++17.
"""
import argparse
from collections import Counter
from itertools import product,combinations_with_replacement
import gzip
import json
from pathlib import Path
import subprocess
import tempfile

if __package__:
    from . import torus_rank as tr
else:
    import torus_rank as tr
mr,pg,lr,c = tr.mr,tr.pg,tr.lr,tr.c
ROOT = Path(__file__).resolve().parent
D = 10**16
PLAIN = 10**11
AUX = 10**15
INDEX = tuple(product(range(3),range(2),range(2)))


def shifted(code):
    """Normalize Laurent shifts. For the hard lower bound keep an active subgraph."""
    data = json.loads(gzip.decompress((tr.DATA/("torus_"+code+".json.gz")).read_bytes()))
    dual = {(x,y,z):(a,b) for x,y,z,cap,a,b in data["dual"]}
    r,s,rs,ss = [],[],[],[]
    for h in ((1,0,0),(0,1,0),(0,0,1)):
        u,v = dual[h]
        w,q = dual[c.neg(h)]
        r.append([a+b for a,b in zip(u,w)])
        s.append([-a-b for a,b in zip(v,q)])
        rs.append(w)
        ss.append(q)
    r,s,rs,ss = [list(zip(*v)) for v in (r,s,rs,ss)]
    assert all(type(x) is int for v in (r,s,rs,ss) for t in v for x in t)
    soft = code=="000000"
    edges = lr.rows(code,pg.MATCH)
    order = c.order(edges)
    keys = sorted(set(range(3*c.N))-set(lr.pins(code,pg.MATCH)),
                  key=lambda j:order[j//3]+j%3)
    cols = {v:k for k,v in enumerate(keys)}
    assert (len(r),len(s))==((len(keys),len(edges)) if soft else (len(edges),len(keys)))
    active = [i for i,t in enumerate(r) if max(t)<1000]
    free = [j for j,t in enumerate(s) if max(t)<1000]
    a,b = ({x:i for i,x in enumerate(ls)} for ls in (active,free))
    if soft:
        assert len(active)==len(r) and len(free)==len(s)
    assert len(active)==len(free)+3
    (L,p),_ = mr.center(code)
    factor = 10**24//D
    assert L%factor==0
    coords = (L//factor,[tuple((x+factor//2)//factor for x in u) for u in p])
    incidence = Counter()
    terms = []
    for k,(u,v,g) in enumerate(edges):
        if not soft and k not in a:
            continue
        assert all(abs(x)<=1 for x in g)
        incidence.update((u,v))
        d = pg.distance_vector(*coords,u,v,g)
        for atom,h,sign in ((u,c.ZERO,-1),(v,g,1)):
            for coord,x in enumerate(d):
                if 3*atom+coord not in cols:
                    assert soft
                    continue
                index = cols[3*atom+coord]
                i,j = (index,k) if soft else (k,index)
                t = c.add(h,c.add(rs[i],ss[j]))
                assert t in INDEX[:8] and sum(t)<=2 and i in a and j in b
                terms.append((a[i],b[j],INDEX.index(t),sign*x))
    assert max(incidence.values())<=8
    if not soft:
        assert {keys[j] for j in free}=={3*i+h for i in incidence for h in range(3)}
    axes = None if soft else [keys[j]%3 for j in free]
    return [r[i] for i in active],[s[j] for j in free],terms,axes,active,coords


def proposal(code,search=False):
    """Untrusted proposal of the two borders and an approximate inverse."""
    import numpy as np
    from scipy import linalg
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu
    r,s,terms,axes,_,_ = shifted(code)
    m,n = len(r),len(s)
    C = np.zeros((8,m,n))
    for i,j,h,x in terms:
        C[h,i,j] = x/D
    p,q = (10,7) if axes is None else (9,6)

    def factor(A,B):
        W = np.zeros((m+q,m+q))
        W[:m,:n],W[:m,n:],W[m:,:n] = C[0],A,B
        return splu(csc_matrix(W))

    def series(lu,k):
        T = [csc_matrix(v) for v in C]
        arr = [lu.solve(np.eye(m+q)[:,-k:])]
        for h in INDEX[1:]:
            Y = np.zeros_like(arr[0])
            for j,v in enumerate(INDEX[1:8],1):
                d = tuple(x-y for x,y in zip(h,v))
                if min(d)>=0:
                    Y[:m] -= T[j]@arr[INDEX.index(d)][:n]
            arr.append(lu.solve(Y))
        return arr

    if search:
        left,right = [],[]
        for g in sorted(set(r+s)):
            I = [i for i,h in enumerate(r) if h==g]
            J = [j for j,h in enumerate(s) if h==g]
            diag = C[0][np.ix_(I,J)]
            u,t,v = linalg.svd(diag)
            rank = int((t>1e-10).sum())
            l = np.zeros((m,len(I)-rank))
            l[I] = u[:,rank:]
            left.append(l)
            rr = np.zeros((n,len(J)-rank))
            rr[J] = v.T[:,rank:]
            right.append(rr)
        A = np.hstack(left)
        B = np.hstack(right).T
        assert (A.shape[1],B.shape[0])==(p,q)

        G = np.array([X[n:] for X in series(factor(A,B),q)[:8]])
        for step in range(8):
            u,t,_ = linalg.svd(np.hstack(G),full_matrices=False)
            Y = (u/t)@u.T
            G = Y@G
            A = A@np.linalg.inv(Y)
            _,t,v = linalg.svd(np.vstack(G),full_matrices=False)
            Z = (v.T/t)@v
            G = G@Z
            B = np.linalg.inv(Z)@B
        if axes is not None:
            T = np.eye(3)[axes]
            u,_,_ = linalg.svd(B@T)
            B = u[:,[3,4,5,0,1,2]].T@B
        A = [[round(x*D) for x in row] for row in A]
        B = [[round(x*D) for x in row] for row in B]
        if axes is not None:
            for k in range(3):
                idx = [i for i,x in enumerate(axes) if x==k]
                for row in B[:3]:
                    row[idx[0]] -= sum(row[j] for j in idx)
    else:
        path = tr.DATA/("matched_"+code+"_border.json.gz")
        data = json.loads(gzip.decompress(path.read_bytes()))
        A,B = data["a"],data["b"]
    lu = factor(np.array(A,float)/D,np.array(B,float)/D)
    coeffs = series(lu,m+q)
    for X in coeffs:
        X[:,:m] *= PLAIN
        X[:,m:] *= AUX
        assert float(np.max(abs(X)))<5e18
    return A,B,[np.ascontiguousarray(np.rint(X),dtype=np.int64) for X in coeffs]


def record(code,A,B):
    """Verify borders, including the exact translational null coordinates."""
    r,s,body,axes,_,_ = shifted(code)
    m,n = len(r),len(s)
    p,q = (10,7) if axes is None else (9,6)
    assert len(A)==m and len(B)==q
    for i,row in enumerate(A):
        assert len(row)==p and all(type(x) is int for x in row)
        body.extend((i,n+j,0,x) for j,x in enumerate(row) if x)
    for i,row in enumerate(B):
        assert len(row)==n and all(type(x) is int for x in row)
        body.extend((m+i,j,0,x) for j,x in enumerate(row) if x)
    if axes is not None:
        T = [[sum(x for x,a in zip(row,axes) if a==k) for k in range(3)] for row in B]
        assert T[:3]==[[0]*3]*3
        x,y,z = T[3:]
        assert sum(x[k]*(y[k-2]*z[k-1]-y[k-1]*z[k-2]) for k in range(3))
    assert m+q==n+p and len({(i,j) for i,j,h,x in body})==len(body)
    lines = [f"{m} {n} {p} {q} {len(body)}"]
    lines.extend(" ".join(map(str,row)) for row in body)
    return ("\n".join(lines)+"\n").encode("ascii")


def static_loading():
    """All six symmetric loads on the 282 active atoms at z=1."""
    import numpy as np
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu
    edges = lr.rows("000100",pg.MATCH)
    _,_,_,_,active,coords = shifted("000100")
    vertices = sorted({i for e in active for i in edges[e][:2]})
    assert len(vertices)==282 and vertices[0]==0
    pos = {i:3*k for k,i in enumerate(vertices[1:])}
    n = len(active)
    load = {ab:n-6+k for k,ab in enumerate(combinations_with_replacement(range(3),2))}
    M = []
    for e in active:
        i,j,g = edges[e]
        assert all(abs(x)<=1 for x in g)
        v = pg.distance_vector(*coords,i,j,g)
        row = {}
        for k,x in enumerate(v):
            if i:
                row[pos[i]+k] = -x
            row[pos[j]+k] = x
            for h,y in enumerate(g):
                key = load[min(h,k),max(h,k)]
                row[key] = row.get(key,0)+x*y
        M.append([(k,x) for k,x in row.items() if x])
    A = np.zeros((n,n))
    for i,row in enumerate(M):
        for j,x in row:
            A[i,j] = x/D
    den = 10**9
    B = splu(csc_matrix(A)).solve(np.eye(n))
    X = [[round(x*den) for x in row] for row in B]
    assert sum(x*x for row in X for x in row)<(10**8*den)**2
    total = 0
    for i,row in enumerate(M):
        err = [0]*n
        err[i] = -D*den
        for j,x in row:
            err = [a+x*b for a,b in zip(err,X[j])]
        total += sum(x*x for x in err)
    assert total*4<(D*den)**2
    return n


def build(tmp,compiler="c++"):
    exe = (Path(tmp)/"matched_torus").resolve()
    subprocess.run([compiler,"-std=c++17","-O3",str(ROOT/"matched_torus.cpp"),
                    "-o",str(exe)],check=True)
    return exe


def verify(exe,code,search=False):
    if not __debug__:
        raise RuntimeError("Python assertions required")
    mr.geometry(code)
    if code=="000100":
        static_loading()
    A,B,coeffs = proposal(code,search)
    with subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as p:
        p.stdin.write(record(code,A,B))
        for X in coeffs:
            p.stdin.write(X.tobytes())
        p.stdin.close()
        results = p.stdout.read().decode()
        if p.wait():
            raise RuntimeError("Integer verification failed")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="c++")
    parser.add_argument("--codes",choices=pg.DUO,nargs="+")
    parser.add_argument("--search",action="store_true",help="propose fresh borders")
    opt = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="matched-torus-") as tmp:
        exe = build(tmp,opt.compiler)
        for code in opt.codes or pg.DUO:
            print(code,verify(exe,code,opt.search),flush=True)


if __name__=="__main__":
    main()
