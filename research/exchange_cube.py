"""3000 fixed atomic positions, fixed valences, changing periodic response.

Full verification uses the independent Cartesian row elimination and the
partition upper bound in gese_md_elastic.py. The graph checks use the
standard library only. No molecular simulation or adjustment of positions.
"""
from collections import Counter
from itertools import product,combinations
from functools import lru_cache
from pathlib import Path
import argparse
import json
import subprocess
import tempfile
if __package__:
    from . import valence_certificate as v
else:
    import valence_certificate as v


SPEC=json.loads((v.DATA/"exchange_cube.json").read_text())
assert SPEC["source_sha256"]==v.SHA
BASE=frozenset(map(tuple,SPEC["base"]))
MOVES={int(j):tuple(frozenset(map(tuple,g)) for g in val)
       for j,val in SPEC['moves'].items()}
GROUPS=tuple(map(tuple,SPEC["sets"]))
FLIP=tuple(SPEC["invert"])
HIST={1:747,2:150,3:119,4:72,5:46,6:31,7:13,8:10,9:4,10:6,11:1,14:1}
LIM2=16597140870957
TRIO=(26,62,105)
TRIO_FLIP=(1,0,1)
NAMES=[''.join(i) for i in product('01',repeat=6)]


def switches(key):
    if key in ('pair0','pair6'):
        return (37,90 if key=='pair0' else 38)
    if key.startswith('tri'):
        return tuple(j for j,a,k in zip(TRIO,TRIO_FLIP,key[3:]) if a!=int(k))
    assert key in NAMES
    return tuple(j for group,a,k in zip(GROUPS,FLIP,key) if a!=int(k)
                 for j in group)


def predicted(key):
    if key.startswith('pair'):
        return 8839,int(key[-1])
    if key.startswith('tri'):
        return 8838,sum(int(x)*t for x,t in zip(key[3:],(1,2,3)))
    return 8838,key.count('1')


def names():
    return NAMES+['tri'+''.join(s) for s in product('01',repeat=3)]+['pair0','pair6']


def bonds(key):
    result=set(BASE)
    seen=set()
    for j in switches(key):
        old,new=MOVES[j]
        assert old<=result and not (new&result) and len(old)==len(new)==2
        a={i for e in old for i in e}
        assert len(a)==4 and min(a)>=600 and a=={i for e in new for i in e}
        assert not (a&seen)
        seen.update(a)
        result^=old|new
    return sorted(result)


def chains(edges):
    adj=[[] for _ in range(v.N)]
    for i,j in edges:
        adj[i].append(j)
        adj[j].append(i)
    assert tuple(map(len,adj))==v.CAP
    hist=Counter()
    ends=Counter()
    seen=set()
    for i in range(600):
        for j in adj[i]:
            if j in seen:
                continue
            a,b=i,j
            length=0
            while b>=600:
                assert b not in seen
                seen.add(b)
                length+=1
                u,w=adj[b]
                a,b=b,(u if w==a else w)
            assert i!=b
            hist[length]+=1
            if length==1:
                ends[tuple(sorted((i,b)))]+=1
    assert len(seen)==2400
    return hist,Counter(ends.values())


@lru_cache(None)
def check_star(index,i,nb):
    box=v.BOXES[index]
    x=v.centres()
    arms=[]
    for j in nb:
        _,g=v.length_gain(i,j,box)
        arms.append(tuple(y-z+t*b for y,z,t,b in zip(x[j],x[i],g,box)))
    for u,w in combinations(arms,2):
        assert sum(t*t for t in u)*sum(t*t for t in w)>sum(a*b for a,b in zip(u,w))**2
    if len(arms)==4:
        assert any(v.det(*s)!=0 for s in combinations(arms,3))


def check_graph(key,index=0):
    E=bonds(key)
    assert frozenset((i,j) for i,j in E if i<600)==frozenset(
        (i,j) for i,j in BASE if i<600)
    assert v.check_edges(E,index)==LIM2
    assert chains(E)==(HIST,{1:643,2:52})
    adj=[[] for _ in range(v.N)]
    for i,j in E:
        adj[i].append(j)
        adj[j].append(i)
    for i,nb in enumerate(adj):check_star(index,i,tuple(nb))
    lengths=[v.length_gain(i,j,v.BOXES[index])[0] for i,j in E]
    return tuple(sum(y<=x**2 for y in lengths)
                 for x in (2750000,2900000,2970000,3000000))


def verify_all():
    assert len(set(tuple(bonds(key)) for key in NAMES))==64
    results=[]
    for index in range(2):
        counts={key:check_graph(key,index) for key in names()}
        assert len({counts[k] for k in NAMES})==1
        results.append(counts)
    return results


def solver():
    if __package__:
        from . import gese_md_elastic as gm
    else:
        import gese_md_elastic as gm
    return gm


def verify_item(args):
    exe,index,key=args
    import numpy as np
    g=solver()
    E=np.array(bonds(key),dtype=np.int64)
    box=np.array(v.BOXES[index],dtype=np.int64)
    x=np.array(v.centres(),dtype=np.int64)%box
    mask=np.ones(v.N,dtype=bool)
    pool=g.PairTable.__new__(g.PairTable)
    pool.box,pool.x=box,x
    pool.ij=E
    # Only the graph method is needed. All edges and two-step angles have
    # unambiguous periodic gains, since 4*sqrt(LIM2) < min(box).
    pool.ds=np.array([v.length_gain(i,j,v.BOXES[index])[0]
                      for i,j in E]+[LIM2+1],dtype=np.int64)
    stars,rows,d=pool.graph(len(E),mask)
    assert len(rows)==9600
    r,ra,H,motions,_=g.lower(exe,v.N,rows,d)
    bounds=[g.upper(x,box,stars,mask,y) for y in motions]
    u,ua,_,_=map(min,zip(*bounds))
    ua=min(ua,u+6)
    assert (r,ra)==(u,ua), (index,key,r,ra,u,ua)
    assert (r,ra-r)==predicted(key), (index,key,r,ra-r)
    return index,key,(r,ra-r,H.tolist())


def row_basis(rows):
    """Canonical finite-field basis in the six engineering strain columns."""
    p=1000000007
    H=[[int(a)%p for a in w] for w in rows]
    count=0
    assert all(len(w)==6 for w in H)
    for j in range(6):
        hit=next((i for i in range(count,len(H)) if H[i][j]),None)
        if hit is None:
            continue
        H[count],H[hit]=H[hit],H[count]
        f=pow(H[count][j],-1,p)
        H[count]=[(a*f)%p for a in H[count]]
        for i in range(len(H)):
            if i!=count and H[i][j]:
                f=H[i][j]
                H[i]=[(a-f*b)%p for a,b in zip(H[i],H[count])]
        count+=1
    return H[:count]


def check_families(table,*,cube_only=False):
    """Every set of nonzero responses has maximal combined strain rank."""
    assert set(table)==set(NAMES if cube_only else names())
    for name,(r,q,H) in table.items():
        assert (r,q)==predicted(name) and H==row_basis(H) and len(H)==q
    items=sorted(NAMES,key=lambda key:(-table[key][1],key))
    items.remove('000000')
    counts=Counter()
    def rec(start,chosen,base):
        for i in range(start,len(items)):
            key=items[i]
            q=table[key][1]
            B=row_basis(base+table[key][2])
            assert len(B)==min(6,len(base)+q), (chosen,key)
            counts[len(chosen)+1]+=1
            # Higher-cardinality supersets cannot lose a full span.
            if len(B)<6:
                rec(i+1,chosen+(key,),B)
    rec(0,(),[])
    assert sum(counts.values())==10231
    return dict(sorted(counts.items()))


def stored():
    return json.loads((v.DATA/"exchange_responses.json").read_text())


def recalculate(exe,workers=1):
    import multiprocessing as mp
    jobs=[(Path(exe).resolve(),index,key) for index in range(2) for key in names()]
    out=[{},{}]
    def record(results):
        for i,key,(r,q,H) in results:
            out[i][key]=[r,q,row_basis(H)]
    if workers>1:
        with mp.Pool(workers) as pool:
            record(pool.imap_unordered(verify_item,jobs))
    else:
        record(map(verify_item,jobs))
    return out


def main():
    if not __debug__:
        raise SystemExit("run without -O to check the certificates")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full",action="store_true",help="recompute all 148 ranks and upper bounds")
    ap.add_argument("--workers",type=int,default=1)
    args=ap.parse_args()
    counts=verify_all()
    data=stored()
    for i in range(2):
        print("box",v.BOXES[i],"contacts",counts[i]['000000'],
              "tested sets by size",check_families(data[i]))
    if args.full:
        with tempfile.TemporaryDirectory(prefix="exchange-verification-") as tmp:
            src=Path(__file__).resolve().with_name("gese_md_rank.cpp")
            exe=Path(tmp)/'eliminate'
            subprocess.run(['c++','-std=c++17','-O3',str(src),'-o',str(exe)],check=True)
            calculated=recalculate(exe,args.workers)
            assert data==calculated
            print("verified",sum(map(len,calculated)),"complete Cartesian rank certificates")


if __name__=="__main__":
    main()
