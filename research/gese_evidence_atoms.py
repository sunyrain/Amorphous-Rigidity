"""Exact count of valence mismatches forced by any set of distance cutoffs.

The combinatorial routines are standard-library only. Rebuilding the public
300 K simulation audit from the trajectory zip also requires NumPy and SciPy.
No atom coordinates or PDF figures are redistributed.
"""
import argparse
import csv
from hashlib import sha256
from itertools import groupby
from math import sqrt
from pathlib import Path
from zipfile import ZipFile

SHA="b9efa97775c9e845dc7f651a1c20f77173442d5e4b8183b56997a6c2a251ad5d"
SOURCE="https://archive.materialscloud.org/records/zj0dz-yz218/files/traj.zip"
DATA=Path(__file__).resolve().parent/"data"/"gese_evidence"/"frames.csv"


class RangeMax:
    """Maintain the maximum number of overlapping half-open intervals."""
    def __init__(self,ends):
        self.x=sorted(set(ends)|{0})
        self.index={x:i for i,x in enumerate(self.x)}
        self.n=1
        while self.n<len(self.x):
            self.n*=2
        self.best=[0]*(2*self.n)
        self.bump=[0]*(2*self.n)

    def update(self,lo,hi,s):
        if lo>=hi:return
        a,b=self.index[lo]+self.n,self.index[hi]+self.n
        l,r=a,b-1
        while a<b:
            if a&1:
                self.bump[a]+=s
                self.best[a]+=s
                a+=1
            if b&1:
                b-=1
                self.bump[b]+=s
                self.best[b]+=s
            a//=2
            b//=2
        while l>1:
            l//=2
            r//=2
            for i in (l,r) if l!=r else (l,):
                self.best[i]=self.bump[i]+max(self.best[2*i],self.best[2*i+1])

    def witness(self):
        node=1
        while node<self.n:
            node*=2
            if self.best[node+1]>self.best[node]:node+=1
        return self.x[node-self.n]


def optimize(stars):
    """Each tuple is (species 0/1, target, ranked same, ranked other).

    Distances squared in fixed integer units. Rankings truncated to target+1
    entries in each class; ties are allowed. Every distance must be positive.
    Returns maximum correct counts and witness cutoffs under one or three
    thresholds, ordered (Se-Se, Ge-Ge, Ge-Se) for the task.
    """
    ends=[set(),set()]
    events=[]
    one_events=[]
    for i,(s,z,hom,het) in enumerate(stars):
        assert len(hom)==len(het)==z+1 and hom[0]>0 and het[0]>0
        ends[s].update(hom)
        events.extend((d,i) for d in het)
        rank=sorted(hom+het)
        one_events.extend([(rank[z-1],1),(rank[z],-1)])
    one=(0,0)
    n_ok=0
    for d,rows in groupby(sorted(one_events),key=lambda p:p[0]):
        n_ok+=sum(delta for _,delta in rows)
        if n_ok>one[0]:one=(n_ok,d)
    trees=list(map(RangeMax,ends))
    def change(i,sign):
        s,z,hom,_=stars[i]
        k=z-count[i]
        if k>=0:
            trees[s].update(hom[k-1] if k else 0,hom[k],sign)
    count=[0]*len(stars)
    for i in range(len(stars)):change(i,1)
    def score():
        return trees[0].best[1]+trees[1].best[1]
    def state(d):
        return score(),trees[0].witness(),trees[1].witness(),d
    tri=state(0)
    for d,rows in groupby(sorted(events),key=lambda p:p[0]):
        for _,i in rows:
            change(i,-1)
            count[i]+=1
            change(i,1)
        if score()>tri[0]:tri=state(d)
    assert tri[0]>=one[0]
    return one,tri


def frames(path):
    import numpy as np
    if sha256(path.read_bytes()).hexdigest()!=SHA:
        raise ValueError("Wrong input archive. Expected Materials Cloud 2023.35 v1.")
    def milli(a):
        from decimal import Decimal
        assert len(a.strip().split(b'.')[-1])==3
        return int(Decimal(a.decode().strip())*1000)
    with ZipFile(path) as archive:
        for name in ("40Se60","50Se50","60Se40"):
            raw=archive.read("traj/traj_Ge"+name+".pdb")
            cell,body=raw.split(b"\n",1)
            dims=cell.split()
            assert dims[0]==b"CRYST1" and list(map(float,dims[4:7]))==[90]*3
            box=np.array([milli(a) for a in dims[1:4]],dtype=np.int64)
            for frame,block in enumerate(body.split(b'END')):
                if not block.strip():continue
                lines=block.strip().splitlines()
                assert all(row.startswith(b'ATOM') for row in lines)
                symbols={b'Ge':1,b'Se':0}
                ge=np.array([symbols[r[12:16].strip()] for r in lines])
                coord=np.array([[milli(r[j:j+8]) for j in (30,38,46)]
                                for r in lines],dtype=np.int64)
                yield name,frame+1,box,coord%box,ge


def ranks(box,xyz,ge):
    import numpy as np
    from scipy.spatial import cKDTree
    trees=[cKDTree(xyz[ge==s],boxsize=box) for s in range(2)]
    stars=[]
    for s,z in ((0,2),(1,4)):
        x=xyz[ge==s]
        def ordered(t):
            bank=xyz[ge==t]
            # Truncation at a tie is harmless. All omitted tied values equal
            # the last retained order statistic. Recompute with exact integers.
            _,idx=trees[t].query(x,k=z+1+(s==t))
            dx=np.abs(bank[idx]-x[:,None,:])
            dx=np.minimum(dx,box-dx)
            dd=np.sort(np.sum(dx*dx,axis=2),axis=1)
            if s==t:
                assert (dd[:,0]==0).all()
                dd=dd[:,1:]
            return dd.tolist()
        hom=ordered(s)
        het=ordered(1-s)
        stars.extend((s,z,u,v) for u,v in zip(hom,het))
    return stars


def valence(stars,u,v,w):
    return sum(sum(d<=(u,v)[s] for d in hom)+sum(d<=w for d in het)==z
               for s,z,hom,het in stars)


def summarize(name,frame,box,xyz,ge):
    import numpy as np
    from scipy.spatial import cKDTree
    n=len(ge)
    stars=ranks(box,xyz,ge)
    one,tri=optimize(stars)
    assert one[0]==valence(stars,*([one[1]]*3))
    assert tri[0]==valence(stars,*tri[1:])
    out=dict(label="Ge"+name,frame=frame,n=n,Ge=int(ge.sum()),
             wrong1=n-one[0],r1sq=one[1],wrong3=n-tri[0],
             SSsq=tri[1],GGsq=tri[2],GSsq=tri[3])
    # Independent reconstruction of the graph at each witness. The small
    # query slack never enters the final integer comparison.
    cap=max(3100,sqrt(max(*tri[1:],one[1])))+.2
    ij=cKDTree(xyz,boxsize=box).query_pairs(cap,output_type='ndarray')
    d=np.abs(xyz[ij[:,0]]-xyz[ij[:,1]])
    dsq=(np.minimum(d,box-d)**2).sum(axis=1)
    typ=ge[ij].sum(axis=1)
    target=2+2*ge
    def read(mask):
        degree=np.bincount(ij[mask].flatten(),minlength=n)
        wrong=int((degree!=target).sum())
        return int(mask.sum()),wrong,degree
    assert read(dsq<=one[1])[1]==out["wrong1"]
    assert read(dsq<=np.array([tri[1],tri[3],tri[2]])[typ])[1]==out["wrong3"]
    for d0 in (2900,3000,3100):
        edges,wrong,deg=read(dsq<=d0*d0)
        out['m'+str(d0)]=edges
        out['w'+str(d0)]=wrong
        if d0==3000:
            out["n0"]=int((deg==0).sum())
            out["n1"]=int((deg==1).sum())
            out["Ge_degree_sum"]=int(ge@deg)
    return out


def report(rows):
    for lab,subrows in groupby(rows,key=lambda v:v["label"]):
        group=list(subrows)
        x=group[0]
        n=int(x["n"])
        def stats(k,factor):
            a=[int(p[k])*factor/n for p in group]
            return (min(a),sum(a)/len(a),max(a))
        print(lab,len(group),"frames",n,"atoms,",int(x["Ge"])/n)
        for k in ("wrong1","wrong3","m2900","m3000","m3100","w3000","n0","n1"):
            print(k,*(round(v,5) for v in stats(k,2 if k.startswith("m") else 1)))


def main():
    parser=argparse.ArgumentParser(description="Distance cutoff audit of "+SOURCE)
    parser.add_argument("--zip",type=Path)
    parser.add_argument("--out",type=Path,help="Write regenerated frame summaries to this file.")
    args=parser.parse_args()
    if args.zip:
        rows=[summarize(*frame) for frame in frames(args.zip)]
        if args.out:
            with args.out.open("w",newline="") as f:
                w=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
    else:
        with DATA.open() as f:rows=list(csv.DictReader(f))
    report(rows)


if __name__=="__main__":
    main()
