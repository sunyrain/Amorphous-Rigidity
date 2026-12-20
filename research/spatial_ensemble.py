"""Finite spatial controls using fourfold periodic host graphs.

The a-Si data are used ONLY for integer incidence and translation labels.
No chemical or force data are transferred. Extracting the reduced graph
from scratch needs SciPy and the XYZ files. Running scans also needs NumPy.
"""
import argparse
from collections import defaultdict,Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from functools import lru_cache
import numpy as np

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"/"spatial"
SOURCE="https://github.com/lamrosset/aSi-data"
COMMIT="dcbc6ab107702742a41460a06e18014f3f376bb0"
BLOBS={64:"dac757f317d0961419eb16fc4cfcd39a585f479d",
       216:"1a2ce948c9a15ca526e32093bdf1ad9e629dba08",
       512:"8ffc25a260881818525d3027295c25ddd8d66b49",
       1000:"acb51507bb763eedf8fc51a616f7c46b8770141b"}
FAMILIES={"U":(0.,1.),"D":(.08,1.),"N":(0.,120409/23409),
          "DN":(.08,30883/7803),"A":(.05,143/49),"B":(.11,559/245)}
TAGS=list(FAMILIES)

def frames(path,n):
    raw=path.read_bytes()
    key=hashlib.sha1(("blob %d\0"%len(raw)).encode()+raw).hexdigest()
    if key!=BLOBS[n]:
        raise ValueError(f"Unexpected Git object {key} for {n} atoms")
    del raw
    with open(path) as f:
        for fi,title in enumerate(f):
            if int(title)!=n:raise ValueError("Invalid length")
            meta=f.readline()
            pos=np.array([f.readline().split()[1:4] for i in range(n)],float)
            mat=np.fromstring(re.search(r'Lattice="([^"]+)"',meta).group(1),sep=' ').reshape(3,3)
            if not np.array_equal(mat,np.eye(3)*mat[0,0]):continue
            yield fi,mat[0,0],pos%mat[0,0],re.search(r'label=([^ ]+)',meta).group(1)

def connected(n,edges):
    adj=[[] for i in range(n)]
    for i,j,*s in edges:
        adj[i].append(j)
        adj[j].append(i)
    todo=[0];seen={0}
    for i in todo:
        for j in adj[i]:
            if j not in seen:todo.append(j);seen.add(j)
    return len(todo)==n and all(len(s)==4 for s in adj)

def host_graph(p,L,cutoff=2.75):
    from scipy.spatial import cKDTree
    n=len(p)
    d,idx=cKDTree(p,boxsize=L).query(p,k=6)
    if d[:,4].max()>cutoff or d[:,5].min()<=cutoff:return
    nbr=idx[:,1:5]
    dx=p[nbr]-p[:,None,:]
    gain=-np.rint(dx/L).astype(int)
    dx=dx+L*gain
    unit=dx/np.linalg.norm(dx,axis=2,keepdims=True)
    gram=np.matmul(unit,unit.transpose(0,2,1))
    i,j=np.triu_indices(4,1)
    angles=np.degrees(np.arccos(np.clip(gram[:,i,j],-1,1)))
    edges=sorted([i,int(j),*map(int,s)] for i in range(n)
                 for j,s in zip(nbr[i],gain[i]) if i<j)
    if not connected(n,edges):return
    return dict(n=n,sigma_deg=round(float(angles.std()),6),d4=round(float(d[:,4].max()),7),
                d5=round(float(d[:,5].min()),7),edges=edges)

def extract(folder,ns=(64,216,512,1000),count=6,dest=DATA):
    dest=Path(dest); dest.mkdir(parents=True,exist_ok=True)
    for n in ns:
        candidates=[];num=0
        for fi,L,p,label in frames(Path(folder)/f'aSi{n}.xyz',n):
            num+=1
            g=host_graph(p,L)
            if g is not None:
                g.update(frame=fi,label=label)
                candidates.append(g)
        candidates.sort(key=lambda g:(-g["sigma_deg"],g["frame"]))
        subset=candidates[:count]
        record=dict(source=SOURCE,commit=COMMIT,object=BLOBS[n],
                    cubic_frames=num,eligible=len(candidates),graphs=subset)
        (dest/f'hosts{n}.json').write_text(json.dumps(record,separators=(',',':'))+'\n')
        print(n,num,len(candidates),[(g['frame'],g['sigma_deg']) for g in subset],flush=True)

def hosts(n,folder=DATA):
    rec=json.loads((Path(folder)/f'hosts{n}.json').read_text())
    assert rec["commit"]==COMMIT and rec["object"]==BLOBS[n]
    return rec["graphs"]

def budgets(n,x,phi):
    # n contracted nodes. d doublets, g=n+d physical Ge, b Se, B external Se.
    d=round(n*phi*(1-x)/(2*x-phi*(1-x)))
    g=n+d
    b=round(g*(1-x)/x)
    B=b-2*d
    assert 0<=d<=n and B>=2*n
    return d,g,b,B

@lru_cache(maxsize=512)
def k_distribution(m,extra,lam):
    if extra==0:return np.array([0]),np.ones(1)
    vals=np.arange(1,min(m,extra)+1,dtype=int)
    k=vals[:-1].astype(float)
    ratios=(m-k)*(extra-k)/(lam*k*(k+1))
    logw=np.r_[0,np.cumsum(np.log(ratios))]
    w=np.exp(logw-logw.max())
    return vals,w/w.sum()

def assign_lengths(n,B,lam,rng):
    m=2*n;extra=B-m
    vals,probs=k_distribution(m,extra,lam)
    k=int(rng.choice(vals,p=probs))
    result=np.ones(m,dtype=int)
    if k:
        sites=rng.choice(m,size=k,replace=False)
        cuts=np.sort(rng.choice(extra-1,size=k-1,replace=False)+1)
        result[sites]+=np.diff(np.r_[0,cuts,extra])
    assert result.sum()==B
    return result

def split_nodes(n,edges,d,rng):
    terminals=np.array(edges,dtype=int)[:,:2].copy()
    if d:
        ix=np.argsort(terminals.ravel(),kind="stable").reshape(n,4)
        for t,v in enumerate(rng.choice(n,size=d,replace=False)):
            terminals.ravel()[rng.choice(ix[v],size=2,replace=False)]=n+t
    return terminals

def job(graph,x10,family,rep,master=2402365,override=None):
    """x10 in per mille e.g. 200 = 20%. Independent deterministic substreams."""
    n=graph['n']; f=graph['frame']
    phi,lam=FAMILIES[family]
    d,g,b,B=budgets(n,x10/1000,phi)
    streams=np.random.SeedSequence([master,n,f,x10,TAGS.index(family),rep]).spawn(4)
    lengths=assign_lengths(n,B,lam,np.random.default_rng(streams[0]))
    edges=np.asarray(graph['edges'],dtype=int)
    if override is not None:
        edges,lengths=override(edges.copy(),lengths.copy(),np.random.default_rng(streams[3]))
    split=split_nodes(n,edges,d,np.random.default_rng(streams[1]))
    seed=int(np.random.default_rng(streams[2]).integers(1,2**31-1))
    key=dict(n=n,frame=f,family=family,x_milli=x10,rep=rep,g=g,b=b,d=d,
             sss=int(np.maximum(lengths-2,0).sum()),internal=int(np.maximum(lengths-5,0).sum()))
    tab=np.column_stack((edges,split,lengths))
    return key,f'{n} {d} {seed}\n'+' '.join(map(str,tab.ravel().tolist()))+'\n'

def analyze(exe,jobs):
    if not jobs:return []
    process=subprocess.run([str(exe)],input="".join(x[1] for x in jobs),text=True,
                           capture_output=True)
    if process.returncode:
        raise RuntimeError(process.stderr)
    rows=[list(map(int,line.split())) for line in process.stdout.splitlines()]
    assert len(rows)==len(jobs)
    results=[]
    for (key,_),rec in zip(jobs,rows):
        m,ra,rb,ua,ub,xy,xz,yz,bulk=rec
        lo=max(0,rb-ua);hi=min(6,ub-ra)
        xylo=int((xy and ra==ua) or lo==6)
        assert 0<=lo<=hi<=6 and ra<=ua<=m and rb<=ub<=m
        assert max(0,xylo)<=hi
        assert m==10*key['n']-key['b']+2*key['d']+key['internal']
        results.append(dict(**key,m=m,ra=ra,rb=rb,ua=ua,ub=ub,rlo=lo,rhi=hi,
                            xylo=xylo,xyhi=int(hi!=0),
                            xzlo=int((xz and ra==ua) or lo==6),yzlo=int((yz and ra==ua) or lo==6),bulklo=int((bulk and ra==ua) or lo==6)))
    return results

def design(n):
    grid=list(range(150,231,5))
    if n==64 or n==216:
        return [(f,x,20) for f in TAGS for x in grid]
    if n==512:
        return [('U',x,20) for x in (180,185,190,191,192,193,194,195,200,205,210)]+[
            (f,200,20) for f in TAGS if f!='U']
    if n==1000:
        return [('U',x,20) for x in (185,190,191,192,193,194,195,200)]+[
            (f,200,20) for f in ('A','B')]
    raise ValueError(n)

def field_scan(spec):
    exe,g,family,x,rep=spec
    return analyze(exe,[job(g,x,family,i) for i in range(rep)])

def scan(exe,ns,workers=4,dest=DATA):
    from concurrent.futures import ThreadPoolExecutor
    dest=Path(dest)
    dest.mkdir(exist_ok=True,parents=True)
    tasks=[(exe,g,f,x,r) for n in ns for g in hosts(n) for f,x,r in design(n)]
    # Distribute larger tasks across workers, preserve deterministic output.
    tasks.sort(key=lambda q:-q[1]['n'])
    from time import monotonic
    start=monotonic()
    out=defaultdict(list)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for j,result in enumerate(pool.map(field_scan,tasks),1):
            n=result[0]["n"]
            out[n].extend(result)
            if j%8==0 or j==len(tasks):
                print(j,len(tasks),n,len(out[n]),int(monotonic()-start),flush=True)
            if len(out[n])==sum(r for _,_,r in design(n))*len(hosts(n)):
                path=dest/f'scan{n}.csv'
                with path.open('w',newline='') as fp:
                    wr=csv.DictWriter(fp,list(result[0]),lineterminator='\n')
                    wr.writeheader();wr.writerows(out[n])
                print("saved",path,"ambiguous",sum(q["rlo"]!=q["rhi"] for q in out[n]),flush=True)

def read_scan(n,folder=DATA):
    with (Path(folder)/f'scan{n}.csv').open() as fp:
        return [{k:v if k=="family" else int(v) for k,v in r.items()} for r in csv.DictReader(fp)]

def summary(ns,folder=DATA):
    print("n family x_per_mille samples zero full intermediate unresolved lower_xy_positive")
    for n in ns:
        tab=defaultdict(Counter)
        for v in read_scan(n,folder):
            a=tab[(v["family"],v["x_milli"])]
            l,h=v["rlo"],v["rhi"]
            a["count"]+=1
            a["zero"]+=h==0
            a["full"]+=l==6
            a["mid"]+=int(0<l==h<6)
            a["unclear"]+=l!=h
            a["xy"]+=v["xylo"]
        for (f,x),a in tab.items():
            print(n,f,x,*(a[k] for k in ["count","zero","full","mid","unclear","xy"]))



def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes",type=int,nargs='+',default=[64,216,512,1000])
    op=parser.add_mutually_exclusive_group()
    op.add_argument("--extract",metavar="XYZ_DIR",type=Path)
    op.add_argument("--scan",metavar="RANK_EXE",type=Path)
    op.add_argument("--summary",action="store_true")
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--out",type=Path,default=None,help="destination, or input folder for summary")
    opts=parser.parse_args()
    if opts.extract or opts.scan:
        if not opts.out:parser.error("give an output directory with --out")
        if opts.extract:
            extract(opts.extract,opts.sizes,dest=opts.out)
        else:
            scan(opts.scan.resolve(),opts.sizes,opts.workers,dest=opts.out)
    else:
        summary(opts.sizes,opts.out or DATA)


if __name__=="__main__":
    main()
