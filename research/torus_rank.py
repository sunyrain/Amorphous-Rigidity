"""Three-variable Laurent determinant certificates for the 380-atom cells.

Run: python3 -B research/torus_rank.py. Requires a C++17 compiler.
See TORUS_RANK.md. All rank and support tests use integer arithmetic.
"""
import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess
import tempfile

if __package__:
    from . import layer_rows as lr, matched_radius as mr
else:
    import layer_rows as lr, matched_radius as mr

pg,c = lr.pg,lr.c
ROOT = Path(__file__).resolve().parent
DATA = ROOT/"data"/"layer_radius"
# Reflection exponent, point count, determinant count, terms per column.
CASES = {
    "000000":((5,-16,0),610,555,17),
    "111000":((-3,-17,0),586,550,23),
    "000100":(None,1102,1140,17),
    "222000":(None,1280,1300,17),
    "000011":(None,800,820,17),
}
ZERO = (0,0,0)


def bars(code,source,omit):
    """Here the indicated Cartesian coordinates are set to zero, not tied."""
    base = pg.MATCH if source==mr.CENTER else source
    edges = lr.rows(code,base)
    pins = set(lr.pins(code,base))
    chosen = [e for j,e in enumerate(edges) if j not in omit]
    order = c.order(edges)
    keys = sorted(set(range(3*c.N))-pins,key=lambda j:order[j//3]+j%3)
    cols = {v:k for k,v in enumerate(keys)}
    if source==mr.CENTER:
        coords = mr.center(code)[0]
        ge,bonds = c.atom_graph(*pg.getrules(code))
        adj = c.adjacency(ge,bonds)
        assert pins==set(lr.chain_pins(ge,adj,coords))
        kept,selected = lr.stars(ge,adj,bonds,coords)
        assert set(edges)==kept-lr.core_cuts(code)
        if code=="000000":
            lifted = lr.core_rows(code,selected,kept)
            patch = [lr.ends(e,h) for e,h in lifted.items() if e in edges]
            vertices = {v for e in patch for v in e}
            assert len(lr.lift_rank(coords,patch))==len(patch)==3*len(vertices)-6
    else:
        coords = pg.coordinates(code,source)
    lines = [f"{len(cols)} {len(chosen)}"]
    soft = len(chosen)<len(cols)
    assert soft==(CASES[code][0] is not None)
    assert abs(len(cols)-len(chosen))==3
    incidence = []
    for i,(a,b,g) in enumerate(chosen):
        assert a<b and all(abs(x)<=1 for x in g)
        d = [x%1000003 for x in pg.distance_vector(*coords,a,b,g)]
        u = [cols.get(3*a+k,-1) for k in range(3)]
        v = [cols.get(3*b+k,-1) for k in range(3)]
        lines.append(" ".join(str(x) for x in (*u,*v,*g,*d)))
        for vertex,h in ((u,ZERO),(v,g)):
            for j in vertex:
                if j>=0:
                    incidence.append((j,i,h) if soft else (i,j,h))
    return lines,incidence,max(len(cols),len(chosen))


def checked_support(code,incidence,m,record):
    """Verify a Laurent support bound by dual row and column prices."""
    facets = {}
    for x,y,z,cap,a,b in record["dual"]:
        d = (x,y,z)
        assert d not in facets and d!=ZERO
        assert all(type(v) is int for v in (*d,cap,*a,*b))
        assert len(a)==m and len(b)==m-3 and min(a)>=0
        assert sum(a)+sum(b)==cap
        assert all(a[i]+b[j]>=pg.dot(d,h) for i,j,h in incidence)
        facets[d] = (cap,a)
    axes = [(1,0,0),(0,1,0),(0,0,1)]
    ranges = [range(-facets[c.neg(v)][0],facets[v][0]+1) for v in axes]
    support = {h for h in product(*ranges)
               if all(pg.dot(d,h)<=cap for d,(cap,a) in facets.items())}
    assert len(support)==record["size"]
    reflection = CASES[code][0]
    if reflection is not None:
        target = len(support | {c.add(reflection,c.neg(h)) for h in support})
    else:
        corner = tuple(record["corner"])
        assert all(c.add(corner,h) in support
                   for h in product(range(4),repeat=3) if sum(h)<=3)
        target = len(support)-10
    groups = [(ZERO,[i for i in range(m) for _ in range(5)])]
    for h in product(range(-2,3),repeat=3):
        if h==ZERO:
            continue
        valid = [(pg.dot(d,h),a) for d,(cap,a) in facets.items()]
        rows = [i for i in range(m) if all(v<=a[i] for v,a in valid)]
        if rows:
            groups.append((h,rows))
    return target,groups


def payload(code,source=pg.COORDS):
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    path = DATA/("torus_"+code+".json.gz")
    record = json.loads(gzip.decompress(path.read_bytes()))
    assert record["code"]==code
    omit = record["omit"]
    assert omit==([501,505,635,636] if code=="000011" else [])
    if source==mr.CENTER:
        mr.geometry(code)
        periodic = c.verify(code,*pg.getrules(code),coords=mr.center(code)[0])
    else:
        periodic,_ = pg.check(code,source)
    reflect,samples,count,draws = CASES[code]
    assert periodic[6]==(0 if reflect else 6)
    lines,incidence,m = bars(code,source,omit)
    target,groups = checked_support(code,incidence,m,record)
    assert target<=samples and target<=(2 if reflect else 1)*count
    lines.append(" ".join(map(str,(samples,count,draws,*(reflect or ZERO),len(groups)))))
    for h,rows in groups:
        lines.append(" ".join(map(str,(*h,len(rows),*rows))))
    return "\n".join(lines)+"\n",target,record["size"]


def build(destination,compiler="c++"):
    exe = (Path(destination)/"torus_rank").resolve()
    subprocess.run([compiler,"-std=c++17","-O3",str(ROOT/"torus_rank.cpp"),
                    "-o",str(exe)],check=True)
    return exe


def verify(exe,code,source=pg.COORDS):
    text,target,size = payload(code,source)
    run = subprocess.run([str(exe)],input=text,capture_output=True,text=True,check=True)
    rank,attempts,candidates = map(int,run.stdout.split())
    assert rank==target,(code,rank,target)
    return dict(code=code,source=Path(source).name,support=size,
                target=target,rank=rank,attempts=attempts,terms=candidates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="c++")
    parser.add_argument("--exe",type=Path)
    parser.add_argument("--codes",choices=tuple(CASES),nargs="+")
    parser.add_argument("--family",choices=("base","refined","matched","center","all"),default="all")
    opts = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="torus-rank-") as tmp:
        exe = opts.exe.resolve() if opts.exe else build(tmp,opts.compiler)
        for name,source,codes in (("base",pg.COORDS,CASES),
                                  ("refined",pg.PAIR,pg.DUO),
                                  ("matched",pg.MATCH,pg.DUO),
                                  ("center",mr.CENTER,pg.DUO)):
            if opts.family not in ("all",name):
                continue
            for code in codes:
                if opts.codes is None or code in opts.codes:
                    print(json.dumps(verify(exe,code,source),sort_keys=True),flush=True)


if __name__=="__main__":
    main()
