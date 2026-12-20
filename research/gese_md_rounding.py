"""Guard graphs for reporting-grid sensitivity of public Ge-Se MD positions."""
import argparse
from copy import copy
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from gese_evidence_atoms import frames
from gese_md_elastic import PairTable,certificate,save


def verify_box_input(archive):
    with ZipFile(archive) as z:
        for name in ('40Se60','50Se50','60Se40'):
            s=z.read('traj/traj_Ge'+name+'.pdb').splitlines()
            dims=[int(v.replace(b'.',b'')) for v in s[0].split()[1:4]]
            for line in s[1:]:
                if line.startswith(b'ATOM'):
                    for j,L in zip((30,38,46),dims):
                        u=int(line[j:j+8].strip().replace(b'.',b''))
                        assert 0<=u<=L


def interval(pool,inner):
    """No atoms change. Sort edges by a conservative squared length bound."""
    q=copy(pool)
    a,b=pool.x[pool.ij[:,0]],pool.x[pool.ij[:,1]]
    raw=b-a
    g=(2*raw+pool.box)//(2*pool.box)
    d=raw-g*pool.box
    # The parser took the coordinates modulo the archived lengths. A zero
    # can be either end, so allow the full box rounding in that component.
    eps=2+((g!=0)|(a==0)|(b==0)).astype(np.int64)
    length=2*np.abs(d)
    side=length+eps if inner else np.maximum(length-eps,0)
    score=(side*side).sum(1)
    order=np.lexsort((pool.ij[:,1],pool.ij[:,0],score))
    q.ij=pool.ij[order]
    q.ds=score[order]
    m=int(np.searchsorted(q.ds,(2*2900)**2,side='right'))
    return q,m


def run(exe,archive,only):
    verify_box_input(archive)
    for label,f,box,x,g in frames(archive):
        code=label[:2]
        if only and only!=code:continue
        pool=PairTable(x,box,3200)
        # The guard cutoffs 2.897, 2.903 differ from 2.900 A by
        # more than sqrt(3) * 1.5 mA, including box rounding.
        cutoffs={'40':[2897,2903,2950],'50':[2897],'60':[2903,2990]}[code]
        for cutoff in cutoffs:
            row,_=certificate(exe,pool,g,pool.count(cutoff))
            yield dict(label='Ge'+label,frame=f,cutoff=cutoff,**row)
        if code=='40':
            for inner in (True,False):
                q,m=interval(pool,inner)
                row,_=certificate(exe,q,g,m)
                yield dict(label='Ge'+label,frame=f,cutoff='inner' if inner else 'outer',**row)



def topology(pool,m,ge):
    from gese_md_elastic import winding
    adj=[[] for _ in ge]
    for i,j in pool.ij[:m]:
        adj[i].append(j)
        adj[j].append(i)
    seen=set()
    groups=[]
    for t in range(len(ge)):
        if t in seen:continue
        seen.add(t)
        queue=[t]
        edges=[]
        for i in queue:
            for j in adj[i]:
                if i<j:edges.append((i,j))
                if j not in seen:
                    queue.append(j)
                    seen.add(j)
        n,h,_=winding(edges,pool.x,pool.box) if edges else (1,0,None)
        groups.append((n,h,int(pool.ij[m-1,0] in queue)))
    n,h,last=max(groups)
    ss,gs,gg=np.bincount(ge.astype(int)[pool.ij[:m]].sum(axis=1),minlength=3)
    return dict(m=m,ss=ss,gs=gs,gg=gg,components=len(groups),largest=n,
                h=h,wrapping=sum(r[1]>0 for r in groups),last_in_largest=last)


def topology_rows(archive):
    from gese_md_elastic import REPORTED,centres
    x,g=centres()
    p=PairTable(x,REPORTED,3250000)
    for m in (2826,3042,3170,3300,3499,3500,3509,3518,3600):
        yield dict(label='GeSe4',frame=1,cutoff=0,**topology(p,m,g))
    for label,f,box,x,g in frames(archive):
        if label[:2]!='40':continue
        p=PairTable(x,box,3200)
        q,m=interval(p,True)
        yield dict(label='Ge'+label,frame=f,cutoff='inner',**topology(q,m,g))
        for r in (2900,2903):
            yield dict(label='Ge'+label,frame=f,cutoff=r,**topology(p,p.count(r),g))



if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('solver',type=Path)
    ap.add_argument('archive',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--only',choices=['40','50','60'])
    ap.add_argument('--topology',action='store_true')
    args=ap.parse_args()
    if args.topology:save(topology_rows(args.archive),args.out)
    else:save(run(args.solver.resolve(),args.archive,args.only),args.out)
