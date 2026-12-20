"""Uniformly sufficient mixed GSSG selections, all 28.

Requires python-flint and a C++17 compiler supporting signed __int128.
Rank tests and polynomial enclosures are exact or rigorously one-sided.
"""
from collections import Counter
from itertools import combinations,product
from math import comb
from pathlib import Path
import argparse
import gzip
import json
import subprocess
import tempfile
from flint import arb,arb_mat,ctx,fmpq

if __package__:
    from . import weak_gese_exact as e
else:
    import weak_gese_exact as e
r,w=e.r,e.w
FIVE=list(combinations(range(8),5))
SIX=list(combinations(range(8),6))
G=sorted((u for u,_,_ in w.graph("common")[1]["GSSG"]),key=lambda u:w.norm2(w.distance(*u)))
SHAPE=(8,7,5)
LO=(9,4,5)
DATA=Path(__file__).with_name("weak_gese_any_six.json.gz")


def verify_base():
    assert len(G)==8 and all(set(u[:2])<=w.BACK for u in G)
    assert set(G)=={a for a,_,_ in w.graph("P")[1]["GSSG"]}
    V=w.BACK|w.MOVED
    base={x for x in w.graph("Q")[0] if set(x[:2])<=V}
    def ranks(B,sites,load):
        E=sorted(B)
        order=w.c.order(E)
        cols={(i,k):j for j,(i,k) in enumerate(
            (i,k) for i in sorted(sites-{0},key=order.get) for k in range(3))}
        X=r.pure.matrix(E+G,cols,load)
        # Propagate a basis of row relations for all eight appended rows.
        p=w.c.PRIME
        saved=[]
        piv={}
        for i,x in enumerate(X):
            v={j:t%p for j,t in x if t%p}
            while v:
                k=min(v)
                if k not in piv:break
                h=v[k]
                for j,t in piv[k].items():
                    a=(v.get(j,0)-h*t)%p if j!=k else 0
                    if a:v[j]=a
                    else:v.pop(j,None)
            if i>=len(E):
                # Finish reducing any other existing pivots.
                for k in sorted(piv):
                    h=v.get(k)
                    if h is None:continue
                    for j,t in piv[k].items():
                        a=(v.get(j,0)-h*t)%p
                        if a:v[j]=a
                        else:v.pop(j,None)
                saved.append(v)
            elif v:
                inv=pow(v[k],-1,p)
                piv[k]={j:t*inv%p for j,t in v.items()}
        return len(piv),[len(piv)+len(list(r.lr.independent([saved[k] for k in sel]))) for sel in SIX]
    assert ranks(r.t.baseline(),w.BACK,False)==(898,[900]*28)
    assert ranks(base,V,True)==(930,[936]*28)
    assert r.loaded("P",frozenset())==1012
    return len(SIX)


def rephase():
    src=json.loads(gzip.decompress(e.DATA.read_bytes()))
    S=[tuple(u) for u in src["phase"]]
    assert len(S)==301 and all(len(v)==3 and all(type(x) is int for x in v) for v in S)
    E=sorted(r.t.baseline())+G
    out=[]
    for i,j,g in E:
        h=w.sub(w.c.add(g,S[e.ORDER[i]]),S[e.ORDER[j]])
        a=tuple(max(-x,0)for x in h)
        b=tuple(max(x,0)for x in h)
        assert w.ZERO in (a,b)
        d=w.distance(i,j,g)
        row=[(3*e.ORDER[v]+k,h0,fmpq(sg*x,w.S)) for v,h0,sg in ((i,a,-1),(j,b,1))
             for k,x in enumerate(d)]
        out.append((max(a,b),row))
    assert Counter(h for h,u in out[:898])==Counter({
        w.ZERO:824,(1,0,0):34,(0,0,1):23,(0,1,0):14,(1,0,1):3})
    assert [h for h,u in out[898:]]==[w.ZERO]*5+[(0,0,1)]+[w.ZERO]*2
    doc=json.loads(gzip.decompress(DATA.read_bytes()))
    assert len(doc)==len(FIVE)
    for js,prices in zip(FIVE,doc):
        R=out[:898]+[out[898+j] for j in js]
        assert len(prices)==3
        for k,pair in enumerate(prices):
            assert len(pair)==2
            for sign,(a,b) in zip((-1,1),pair):
                assert len(a)==len(b)==903 and all(type(x)is int for x in a+b)
                assert all(a[i]+b[j]>=sign*g[k] for i,(h,row) in enumerate(R) for j,g,x in row)
                assert sum(a)+sum(b)<=(-LO[k] if sign<0 else LO[k]+SHAPE[k])
    # Split the one two-term final row, so it can be assembled after
    # projecting on the five free coordinates of the common matrix.
    tests=[]
    for h,row in out[898:]:
        tests.append((w.ZERO,[(j,w.ZERO,x) for j,g,x in row if g==w.ZERO]))
        if h!=w.ZERO:tests.append((w.ZERO,[(j,w.ZERO,x) for j,g,x in row if g!=w.ZERO]))
    assert len(tests)==9
    return out[:898]+tests


def samples(groups,tails):
    order=e.permutation(groups)
    def cols(u):
        return [u[j] for j in order]
    X,Y,V=(groups[g] for g in w.AXES)
    W=groups[(1,0,1)]
    X,Y,V,W=([[cols(a),cols(b)] for a,b in group]for group in (X,Y,V,W))
    J=[cols(a)for a in tails]
    def flat(B):
        return [u for row in B for u in row]
    grid=((-3,-2,-1,1,2,3,4,5,6),(-3,-2,-1,1,2,3,4,5),(-3,-2,-1,2,3,4))
    assert tuple(len(H)-1 for H in grid)==SHAPE
    values={}
    for x in grid[0]:
        a,b=e.eliminate([[u+x*v for u,v in zip(A,B)]for A,B in X],flat(V+W+Y)+J)
        a/=x**LO[0]
        for z in grid[2]:
            factors=[z]*23+[x*z]*3
            A=[[u+h*v for u,v in zip(b[2*j],b[2*j+1])]for j,h in enumerate(factors)]
            c,d=e.eliminate(A,b[52:])
            c/=z**LO[2]
            for y in grid[1]:
                B=[[u+y*v for u,v in zip(d[2*j],d[2*j+1])]for j in range(14)]
                f,g=e.eliminate(B,d[28:])
                f/=y**LO[1]
                assert len(g)==9 and all(len(v)==5 for v in g)
                T=g[:5]+[[u+z*v for u,v in zip(g[5],g[6])]]+g[7:]
                values[x,y,z]=[a*c*f*arb_mat([T[j]for j in js]).det() for js in FIVE]
    U={q:values[tuple(grid[i][k]for i,k in enumerate(q))]
       for q in product(*(range(n+1) for n in SHAPE))}
    for k,line in enumerate(grid):
        B=arb_mat([[x**j for j in range(len(line))] for x in line]).inv()
        U=e.transform(U,B,SHAPE,k)
    m=[max(abs(x.mid())for x in line)for line in zip(*U.values())]
    assert all(x>0 for x in m)
    out={q:[v/u for v,u in zip(row,m)] for q,row in U.items()}
    assert all(v.rad()<arb(1)/10**30 for row in out.values() for v in row)
    return out


def axis(n,sign):
    return arb_mat([[(1 if sign==1 or j%2==0 else -1)
                     *sum((-1)**(i-h)*comb(j,h)*comb(n-j,i-h) for h in range(i+1))
                     for j in range(n+1)] for i in range(n+1)])


def payload(U):
    bits=[sum(1<<i for i,js in enumerate(SIX)if set(ks)<=set(js)) for ks in FIVE]
    lines=[" ".join(map(str,bits))]
    keys=list(product(*(range(n+1) for n in SHAPE)))
    scale=2**75
    for s in product((1,-1),repeat=3):
        D=U
        for j,n in enumerate(SHAPE):D=e.transform(D,axis(n,s[j]),SHAPE,j)
        if s==(1,1,1):
            assert all(x.contains(0) for k in keys if sum(k)<3 for x in D[k])
        for j in range(len(FIVE)):
            data=[]
            for k in keys:
                v=D[k][j]*scale
                assert v.rad()<1/8
                x=int(v.lower().floor().unique_fmpz())
                assert abs(x)<2**97
                data.append(str(x))
            lines.append(" ".join(data))
    return "\n".join(lines)+"\n"


def verify(compiler="c++",verbose=False):
    ctx.prec=480
    assert verify_base()==28
    U=rephase()
    if verbose:print("28 pairs, 56 supporting boxes",flush=True)
    G,T=e.compress(U,824,9)
    B=samples(G,T)
    if verbose:print("432 tensor points, 56 interpolations",flush=True)
    data=payload(B)
    src=Path(__file__).with_suffix(".cpp")
    with tempfile.TemporaryDirectory(prefix="weak-gese-six-") as tmp:
        exe=Path(tmp)/"anysix"
        subprocess.run([compiler,"-std=c++17","-O3",str(src),"-o",str(exe)],check=True)
        x=subprocess.run([str(exe)],input=data,stdout=subprocess.PIPE,
                         stderr=None if verbose else subprocess.PIPE,check=True,text=True)
    a,b,c=map(int,x.stdout.split())
    assert a==40 and b<=200000 and c<=84
    return a,b,c


if __name__=="__main__":
    if not __debug__:raise SystemExit("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="c++")
    parser.add_argument("-v","--verbose",action="store_true")
    args=parser.parse_args()
    print("All six-row selections",verify(args.compiler,args.verbose))
