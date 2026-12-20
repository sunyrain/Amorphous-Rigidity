"""Univariate rank certificates for layered, nonperiodic 380-atom networks.

Run together with layer_transfer.cpp. The layer direction is Cartesian x.
All integers expressing lengths are in one millionth of an angstrom.
"""
import argparse
from collections import Counter
from itertools import islice
import json
import math
from pathlib import Path
import subprocess
import sys
if __package__:
    from . import layer_rows as lr
else:
    import layer_rows as lr

pg=lr.pg
c=pg.c
DEFAULT=("000000","111000","000100","222000","000011")
ARCHIVE=c.DATA/"layer_certificates.json"


def pencil(code,source=pg.COORDS):
    """A(z)=S+(z-1) U V. U injects the interlayer rows."""
    edges=lr.rows(code,source)
    pins=set(lr.pins(code,source))
    dofs=[j for j in range(3,3*c.N) if j not in pins]
    soft=len(edges)==len(dofs)
    if not soft:
        # Three independent increments for the hard cell.
        assert len(edges)>=len(dofs)+3
        dofs+=list(range(3))
    order=c.order(edges)
    indices=sorted(dofs,key=lambda u:3*c.N+u if u<3 else order[u//3]+u%3)
    cols={k:j for j,k in enumerate(indices)}
    coords=pg.coordinates(code,source)
    mat=[]
    for i,j,g in edges:
        if g[0]<0:
            i,j,g=j,i,c.neg(g)
        assert g[0] in (0,1)
        d=pg.distance_vector(*coords,i,j,g)
        row={}
        diff={}
        for k,w in enumerate(d):
            if w==0:continue
            if i and 3*i+k not in pins:
                row[cols[3*i+k]]=-w
            if j and 3*j+k not in pins:
                row[cols[3*j+k]]=w
                if g[0]:
                    diff[cols[3*j+k]]=w
            if not soft and g[0]:
                row[cols[k]]=w
        assert 2*sum(map(abs,row.values()))+sum(map(abs,diff.values()))<100_000_000
        mat.append((row,diff))
    return soft,len(cols),mat


def select(n,mat,p=c.PRIME):
    """Select a square minor at z=1. All soft rows have to be retained."""
    queues=[[] for _ in range(n)]
    def put(i,r):
        if r:queues[min(r)].append((i,r))
    for i,(row,diff) in enumerate(mat):
        put(i,{k:v%p for k,v in row.items() if v%p})
    result=[]
    for k,Q in enumerate(queues):
        assert Q,k
        h=min(range(len(Q)),key=lambda j:len(Q[j][1]))
        j,y=Q.pop(h)
        result.append(j)
        inv=pow(y[k],-1,p)
        for i,row in Q:
            t=row[k]*inv%p
            for s,v in y.items():
                w=(row.get(s,0)-t*v)%p
                if w:row[s]=w
                else:row.pop(s,None)
            put(i,row)
        Q.clear()
    return result


def prime_stream():
    """Trial division using every prime up to sqrt(p)."""
    sieve=bytearray([1])*31626
    for j in range(2,178):
        if sieve[j]:
            for k in range(j*j,len(sieve),j):
                sieve[k]=0
    small=[k for k in range(2,len(sieve)) if sieve[k]]
    for p in range(1_000_000_007,1_000_100_000,2):
        if all(p%d for d in small):
            yield p


def encode(n,mat,indices,primes):
    z=[f"{n} {len(primes)}"," ".join(map(str,primes))]
    for i in indices:
        for r in mat[i]:
            z.append(str(len(r))+" "+" ".join(f"{j} {r[j]}" for j in sorted(r)))
    return "\n".join(z)+"\n"


def reduce_factors(coeff,p):
    assert coeff[-1]==1 and all(0<=v<p for v in coeff)
    a=next(i for i,v in enumerate(coeff) if v)
    b=0
    q=coeff[a:]
    while sum(q)%p==0:
        # remove t-1 in the prime field
        t=[1]
        for v in reversed(q[1:-1]):
            t.append((v+t[-1])%p)
        q=t[::-1]
        b+=1
    return a,b,q


def reflected(q,p):
    r=[q[-1]]
    for h in reversed(q[:-1]):
        r=[(h+r[0])%p]+[(r[i]-r[i-1])%p for i in range(1,len(r))]+[(-r[-1])%p]
    return r


def gcd_degree(f,g,p):
    while g:
        v=pow(g[-1],-1,p)
        t=f[:]
        while len(t)>=len(g):
            s=t[-1]*v%p
            h=len(t)-len(g)
            for i,c in enumerate(g):
                t[h+i]=(t[h+i]-s*c)%p
            while t and not t[-1]:t.pop()
        f,g=g,t
    return len(f)-1


def run(code,exe,count=None,source=pg.COORDS):
    soft,n,mat=pencil(code,source)
    ix=select(n,mat)
    b=sum(bool(mat[i][1]) for i in ix)
    assert len(ix)==n and len(set(ix))==n and 0<b<=n
    if soft:assert n==len(mat)
    primes=list(islice(prime_stream(),(8*n)//9+5 if count is None else count))
    text=encode(n,mat,ix,primes)
    r=subprocess.run([str(exe)],input=text,capture_output=True,text=True,check=True)
    lines=r.stdout.splitlines()
    assert len(lines)==len(primes)
    tested=[]
    types=Counter()
    witnesses={}
    for p,line in zip(primes,lines):
        h,*v=map(int,line.split())
        assert p==h
        if not v:continue
        assert len(v)==b+1
        d0,d1,q=reduce_factors(v,p)
        types[d0,d1]+=1
        tested.append(p)
        if (d0,d1) not in witnesses and gcd_degree(q,reflected(q,p),p)==0:
            witnesses[d0,d1]=(p,q)
    pair=(min(h[0] for h in types),min(h[1] for h in types))
    if pair not in witnesses:
        raise ArithmeticError(f"unresolved common factor for {code}: {types}")
    p,q=witnesses[pair]
    enough=math.prod(tested)>10**(8*n)
    if count is None:assert enough
    used=set(tested)
    return dict(code=code,soft=soft,rows=len(mat),n=n,crossing=b,
                skipped=[p for p in primes if p not in used],
                tested=len(tested),enough=enough,
                order0=pair[0],order1=pair[1],prime=p,reduced=q)


def main():
    from concurrent.futures import ThreadPoolExecutor
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("--codes",nargs="+",default=DEFAULT)
    p.add_argument("--out",type=Path)
    p.add_argument("--source",type=Path,default=pg.COORDS)
    p.add_argument("--workers",type=int,default=3)
    opt=p.parse_args()
    with ThreadPoolExecutor(max_workers=opt.workers) as pool:
        results=list(pool.map(lambda c:run(c,opt.exe.resolve(),source=opt.source),opt.codes))
    blob=json.dumps(results,indent=2)+"\n"
    if opt.out:
        opt.out.write_text(blob)
    else:
        print(blob,end="")


if __name__=="__main__":
    main()
