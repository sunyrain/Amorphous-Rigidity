"""Shared load-bearing subnetwork in arbitrary Q/P mixtures.

The only extra *physical* rows are in record['add']. The two comparison
rows in VIRTUAL follow from strong local star constraints in every mixture.
Requires Python standard library and a C++17 compiler. Run without -O.
"""
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import argparse
import gzip
import json
import subprocess
import tempfile

if __package__:
    from . import weak_gese as w, weak_gese_periodic as pure, torus_rank as tr
else:
    import weak_gese as w, weak_gese_periodic as pure, torus_rank as tr

lr=tr.lr
VIRTUAL={(0,22,(0,-1,0)),(0,53,(-1,-1,0))}
AXIAL=((0,-1,0),(-1,0,1))
SUPPORT=Path(__file__).with_name("weak_gese_torus.json.gz")


def coarse(left,right):
    """One finite free star union. The switches are in distinct cells."""
    centers=lr.core_centers("000000")
    reads=w.hc.local_stars(w.MOVED)
    state=dict(zip(AXIAL,(left,right)))
    edges=set()
    for i,n in centers.items():
        key=w.c.add(n,reads[i]) if i in reads else None
        if key is not None:assert key in state
        phase=state.get(key,"Q")
        star=[(i,n)]+[(j,w.c.add(n,g)) for j,g in w.graph(phase)[2][i]]
        edges.update(tuple(sorted(e)) for e in combinations(star,2))
    for u,v in [(i,j) for i,j in combinations(centers,2)]:
        a,b=centers[u],centers[v]
        # Opposite Ge pair of a shared Se in this same lift.
        def neighbors(i,n):
            phase=state[w.c.add(n,reads[i])] if i in reads else "Q"
            return {(j,w.c.add(n,g)) for j,g in w.graph(phase)[2][i]}
        if neighbors(u,a)&neighbors(v,b):
            edges.add(tuple(sorted(((u,a),(v,b)))))
    for n,k,j in zip(AXIAL,(73,90),(25,95)):
        row=w.c.SPEC["edges"][k]
        u,v=row[5:7]
        a,b=centers[u],centers[v]
        assert a==n and b==w.c.add(n,row[2:5])
        chain=w.CHAINS[k if state[n]=="Q" else j]
        seq=[(u,a)]+[(i,n) for i in chain]+[(v,b)]
        for length in (1,2):
            for t,x in enumerate(seq[length:]):
                y=seq[t]
                i,g=y
                i2,h=x
                assert w.rod(i,i2,w.sub(h,g)) in w.graph(state[n])[0]
                edges.add(tuple(sorted((x,y))))
    V={v for e in edges for v in e}
    assert len(V)==132+3*((left=="P")+(right=="P"))
    for i,j,g in VIRTUAL:
        assert (i,w.ZERO) in V and (j,g) in V
    def point(v):
        i,g=v
        X=w.P if i in w.MOVED and state[g]=="P" else w.Q
        return tuple(x+h*w.L for x,h in zip(X[i],g))
    pin={0:3,1:2,2:1}
    d,e=(w.sub(point((i,centers[i])),w.Q[0]) for i in (1,2))
    assert abs(d[2])>w.S//100 and abs(w.cross(d,e)[0])>w.S*w.S//100
    cols=[(v,k) for v in sorted(V) for k in range(pin.get(v[0],0),3)]
    index={v:j for j,v in enumerate(cols)}
    E=[]
    for a,b in sorted(edges):
        z=w.sub(point(b),point(a))
        E.append([(index[v,k],sg*x) for v,sg in ((a,-1),(b,1))
                  for k,x in enumerate(z) if (v,k) in index and x])
    n=3*len(V)-6
    assert n==len(cols)
    w.singular_bound(E,n)
    return len(V),len(E),n


@lru_cache(None)
def baseline():
    """A subset of common rows plus two consequences of local rigidity."""
    base={e for e in w.graph("common")[0] if set(e[:2])<=w.BACK}
    rows=sorted(base|VIRTUAL)
    idx={i:k*3 for k,i in enumerate(sorted(w.BACK))}
    vec=({idx[u]+k:sg*x for u,sg in ((i,-1),(j,1))
          for k,x in enumerate(w.distance(i,j,g))} for i,j,g in rows)
    selected={rows[h] for h in lr.independent(vec)}
    assert len(selected)==898 and VIRTUAL<=selected
    return selected


def load(rows):
    """Three translation columns dropped, plus six homogeneous strains."""
    order=w.c.order(rows)
    v=[(i,k) for i in sorted(w.BACK-{0},key=order.get) for k in range(3)]
    cols={a:j for j,a in enumerate(v)}
    E=pure.matrix(rows,cols,True)
    assert len(cols)==900 and len(E)==906
    w.singular_bound(E,906,True)


def rows_check(name,add):
    assert len(set(add))==8
    if name=="GSSG":
        assert set(add)=={e for e,_,_ in w.graph("common")[1][name]}
    else:
        for i,j,g in add:
            assert {i,j}<=w.BACK and i<j
            assert name.startswith("A") or w.kind((i,j))==name[:2]
            # In P, two GG contacts are also opposite edges of angles.
            # These are nonbonded. Even if skipped there, strong rows imply them.
            assert (i,j,g) not in w.hc.bond_set(False)|w.hc.bond_set(True)
            if name.endswith("4"):assert (i,j,g) not in w.forbidden()
            assert w.norm2(w.distance(i,j,g))<(CUTOFF[name]*w.S//10**6-w.S//10**10)**2
    rows=sorted(baseline()|set(add))
    assert len(rows)==906
    load(rows)
    return rows


def payload(name,record):
    add=[(i,j,tuple(g)) for i,j,g in record["add"]]
    rows=rows_check(name,add)
    order={i:3*j for j,i in enumerate(sorted(w.BACK,key=w.c.order(rows).get))}
    lines=["903 906"]
    incidence=[]
    for r,(i,j,g) in enumerate(rows):
        d=w.distance(i,j,g)
        x=tuple(order[i]+k for k in range(3))
        y=tuple(order[j]+k for k in range(3))
        assert max(map(abs,g))<=1
        lines.append(" ".join(map(str,(*x,*y,*g,*(v%1000003 for v in d)))))
        incidence.extend((r,col,t) for t,idx in ((w.ZERO,x),(g,y)) for col in idx)
    # Use the existing hard-case price/jet checks. Compute the additional
    # reflected support and its target directly, with no floating arithmetic.
    target,groups=tr.checked_support("000100",incidence,906,record)
    caps={tuple(v[:3]):v[3] for v in record["dual"]}
    box=[range(-caps[w.c.neg(d)],caps[d]+1) for d in w.AXES]
    U={h for h in product(*box) if all(w.pg.dot(h,d)<=p for d,p in caps.items())}
    assert target==len(U)-10
    t=tuple(record["t"])
    assert len(t)==3 and all(type(v) is int and abs(v)<100 for v in t)
    n=len(U|{w.sub(t,x) for x in U})
    assert n==record["n"]
    lines.append(" ".join(map(str,(n+10,n//2+160,29,*t,len(groups)))))
    for h,rs in groups:
        lines.append(" ".join(map(str,(*h,len(rs),*rs))))
    return "\n".join(lines)+"\n",len(U),n


def build(folder,compiler="c++"):
    """Use both the determinant and its reciprocal in the hard case."""
    source=(tr.ROOT/"torus_rank.cpp").read_text()
    assert source.count("plan.soft")==2
    assert "Row(plan.soft?2*count:count)" in source and "if(plan.soft){" in source
    path=Path(folder)/"weak_gese.cpp"
    path.write_text(source.replace("plan.soft","true"))
    exe=path.with_suffix("")
    subprocess.run([compiler,"-O3","-std=c++17",str(path),"-o",str(exe)],check=True)
    return exe


def verify(exe,name,record):
    content,m,n=payload(name,record)
    run=subprocess.run([str(exe)],input=content,capture_output=True,check=True,text=True)
    rank,attempts,allowed=map(int,run.stdout.split())
    assert rank==n-10,(name,rank,n-10)
    return m,n,rank


def main():
    if not __debug__:raise SystemExit("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="c++")
    parser.add_argument("--only",nargs="+")
    args=parser.parse_args()
    w.verify_geometry()
    for a,b in product(("Q","P"),repeat=2):
        print(a,b,coarse(a,b),flush=True)
    records=json.loads(gzip.decompress(SUPPORT.read_bytes()))
    assert set(records)==set(CUTOFF)|{"GSSG"}
    with tempfile.TemporaryDirectory(prefix="weak-gese-") as tmp:
        exe=build(tmp,args.compiler)
        for name in (args.only or records.keys()):
            print(name,verify(exe,name,records[name]),flush=True)


CUTOFF=dict(GS=3644080,A=3381630,SS=3394383,GG=4541902,SS4=3398534,A4=3394383)
if __name__=="__main__":main()
