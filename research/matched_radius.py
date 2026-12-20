"""Uniform layer certificates around the rounded matched 20% cells.

NumPy and SciPy propose an approximate inverse. All bounds on the
result are verified with integers in matched_radius.cpp. Python also
rechecks the relation to the high precision center, all chain gauges
and geometry margins. See MATCHED_RADIUS.md.
"""
import argparse
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path
import subprocess
import tempfile

if __package__:
    from . import layer_radius as r
else:
    import layer_radius as r

lr,pg,c,U = r.lr,r.pg,r.c,r.U
ROOT = Path(__file__).resolve().parent
CENTER = c.DATA/"matched_center.json"
S = 10**11
ATOM = 5           # componentwise bounds, in microangstroms
LOADED_ATOM = 1
LAYER = 200
SUPPORT = {"000000":(-27,6),"000100":(-11,17)}


def center(code):
    raw = json.loads(CENTER.read_text())
    s = raw["scale"]
    assert s==10**24 and len(raw["xyz"])==390
    side,p = pg.coordinates(code,pg.MATCH)
    assert raw["side"]==side*(s//U)
    assert len(raw["moved"])==len(set(raw["moved"]))==10
    assert all(0<=a<380 for a in raw["moved"])
    q = list(map(tuple,raw["xyz"][:380]))
    if code=="000100":
        for i,v in zip(raw["moved"],raw["xyz"][380:]):
            q[i] = tuple(v)
    else:
        assert code=="000000"
    assert all(len(v)==3 and all(type(x) is int for x in v) for v in q)
    worst = max(abs(x*(s//U)-y) for u,v in zip(p,q) for x,y in zip(u,v))
    assert worst<=50001*(s//10**11)
    return (raw["side"],q),worst


def geometry(code):
    coords = pg.coordinates(code,pg.MATCH)
    pg.check(code,pg.MATCH)
    ge,bonds = c.atom_graph(*pg.getrules(code))
    adj = c.adjacency(ge,bonds)
    assert coords[0]==22448700
    assert max(v[0] for v in coords[1])-min(v[0] for v in coords[1])<=30000000
    for i,arms in enumerate(adj):
        d = [pg.distance_vector(*coords,i,j,g) for j,g in arms]
        for x,y in combinations(d,2):
            assert pg.dot(x,x)*pg.dot(y,y)-pg.dot(x,y)**2>12*U**4
    bounds = []
    for seq in lr.chains(ge,adj):
        if len(seq)<8:
            continue
        inside,fixed,edges = lr.chain_block(seq)
        cols = lr.columns(inside,fixed)
        M = [lr.matrix_row(coords,a,b,cols) for a,b in edges]
        assert len(cols)==len(edges)==len(M)
        # Every node may move. 2 exceeds sqrt(3).
        bounds.append(r.bridge_test(M,cols,edges,set(),2*LAYER,extra=2*ATOM))
    return len(bounds),max(bounds)


def system(code,load=False):
    """Each row records d, uncertainty, and three sparse jump expressions."""
    edges = lr.rows(code,pg.MATCH)
    pins = set(lr.pins(code,pg.MATCH))
    order = c.order(edges)
    keys = sorted(set(range(3,3*c.N))-pins,key=lambda j:order[j//3]+j%3)
    a = {v:k for k,v in enumerate(keys)}
    k0 = len(a)
    soft = code=="000000"
    assert not (soft and load)
    strain = {ij:k0+i for i,ij in enumerate(combinations_with_replacement(range(3),2))}
    coords = pg.coordinates(code,pg.MATCH)
    rows = []
    for t,(i,j,g) in enumerate(edges):
        if not load and t in r.OMIT[code]:
            continue
        if g[0]<0:
            i,j,g = j,i,c.neg(g)
        assert g[0] in (0,1) and all(abs(x)<=1 for x in g)
        lag = 0 if load else g[0]
        d = pg.distance_vector(*coords,i,j,g)
        jump = []
        for k in range(3):
            v = []
            if 3*i+k in a:
                v.append((a[3*i+k],0,-1))
            if 3*j+k in a:
                v.append((a[3*j+k],lag,1))
            if load:
                for b,x in enumerate(g):
                    if x:
                        v.append((strain[(min(k,b),max(k,b))],0,x))
            elif not soft and lag:
                v.append((k0+k,0,1))
            jump.append(v)
        rows.append((d,2*LOADED_ATOM if load else 2*ATOM+LAYER*lag,jump))
    assert len(rows)==k0+(6 if load else 0 if soft else 3)
    return rows


def propose(rows,lo,hi):
    import numpy as np
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu
    from scipy.linalg.blas import dgemm
    n = len(rows)
    M = np.zeros((n,n))
    V = np.zeros_like(M)
    for e,(d,_,jump) in enumerate(rows):
        for x,v in zip(d,jump):
            for j,lag,sign in v:
                M[e,j] += x*sign/U
                V[e,j] += x*sign*lag/U
    Y = splu(csc_matrix(M)).solve(np.eye(n))
    cross = np.flatnonzero((V!=0).any(axis=1))
    if len(cross):
        B = Y[:,cross]
        # Use one real BLAS product at a time, with explicit finiteness
        # checks. These are only proposed inverses. The product residuals
        # after rounding are independently verified by integer arithmetic.
        assert np.isfinite(Y).all()
        W = dgemm(1.0,V[cross],Y)
        assert np.isfinite(W).all()
        T = W[:,cross]
        z = np.exp(-2j*np.pi*np.arange(80)/80)[:,None,None]
        Q = -(z-1)*np.linalg.inv(np.eye(len(T))+(z-1)*T[None])
        H = np.fft.ifft(Q,axis=0).real
    for k in range(lo,hi+1):
        X = (Y if k==0 else 0)+(dgemm(1.0,dgemm(1.0,B,H[k]),W) if len(cross) else 0)
        assert np.isfinite(X).all()
        assert float(np.max(abs(X)))<1e6
        yield np.ascontiguousarray(np.rint(S*X),dtype=np.int64).tobytes()


def header(rows,lo,hi):
    lines = [f"{len(rows)} {lo} {hi}"]
    for d,radius,jump in rows:
        line = [*d,radius]
        for v in jump:
            line.append(len(v))
            for t in v:
                line.extend(t)
        lines.append(" ".join(map(str,line)))
    return ("\n".join(lines)+"\n").encode("ascii")


def build(tmp,compiler="c++"):
    exe = (Path(tmp)/"matched_radius").resolve()
    subprocess.run([compiler,"-std=c++17","-O3",str(ROOT/"matched_radius.cpp"),
                    "-o",str(exe)],check=True)
    return exe


def verify(exe,code,load=False):
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    rows = system(code,load)
    lo,hi = (0,0) if load else SUPPORT[code]
    with subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as p:
        p.stdin.write(header(rows,lo,hi))
        for block in propose(rows,lo,hi):
            p.stdin.write(block)
        p.stdin.close()
        data = p.stdout.read()
        if p.wait():
            raise RuntimeError("Integer verification failed")
    q = int(data)
    assert 0<=q<10**9
    return dict(code=code,loaded=load,dimension=len(rows),lo=lo,hi=hi,
                atom_micro=LOADED_ATOM if load else ATOM,increment_micro=0 if load else LAYER,q_ppb=q)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="c++")
    opt = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="matched-radius-") as tmp:
        exe = build(tmp,opt.compiler)
        for code in pg.DUO:
            result = verify(exe,code)
            result["center_deviation_1e24"] = center(code)[1]
            result["chains"],result["local_ppm"] = geometry(code)
            print(json.dumps(result,sort_keys=True),flush=True)
        print(json.dumps(verify(exe,pg.DUO[1],True),sort_keys=True),flush=True)


if __name__=="__main__":
    main()
