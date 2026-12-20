"""Sharper mixed thresholds via a common 904 x 903 Laurent symbol.

No floating rank or randomized inference. Requires the standard library,
a C++17 compiler, and the small dual certificate file next to this script.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import argparse
import gzip
import json
import subprocess
import tempfile

if __package__:
    from . import weak_gese_prediction as pred
else:
    import weak_gese_prediction as pred

w,t=pred.w,pred.t
tr,lr,pure=t.tr,t.lr,t.pure
PRIME=w.c.PRIME
assert PRIME==1000003
SUPPORT=Path(__file__).with_name("weak_gese_threshold.json.gz")
A=(6,149,155,156,32,273,299,56,320,342,378)
SA=(75,74,48,197,211,184,299)
V=tuple(sorted(set(A+SA+(33,37,164,192,319,257,242,286))))
U=(151,152,153,154,300,301,302,303)
Q3={(154,156,w.ZERO),(32,151,w.ZERO),(155,301,w.ZERO)}
P2={(192,197,w.ZERO),(192,286,w.ZERO)}
BOTH={(13,136,w.ZERO),(192,197,w.ZERO)}
LIMIT=(192,197,w.ZERO)
G6={(3,60,w.ZERO),(6,15,w.ZERO),(8,9,w.ZERO),(28,66,w.ZERO),
    (35,46,w.ZERO),(36,38,(0,0,-1))}
A6={(154,156,w.ZERO),(32,151,w.ZERO),(155,301,w.ZERO),(13,136,w.ZERO),
    (129,303,w.ZERO),(60,303,w.ZERO)}

@lru_cache(None)
def loaded(mode,add):
    original=w.graph(mode)[0]
    X=w.Q if mode=="Q" else w.P
    S={e for e in original if not w.INSIDE.intersection(e[:2])}
    V=w.BACK|w.MOVED
    L=pred.cluster()
    for n,k,j in zip(t.AXIAL,(73,90),(25,95)):
        for v in w.CHAINS[k if mode=="Q" else j]:
            L[v]=n
    virtual=set(pred.PICK)|(set(L)&w.MOVED)
    assert len(virtual)==(20 if mode=="Q" else 26)
    rows=sorted(S|add)
    assert all({i,j}<=V for i,j,g in rows)
    order=w.c.order(rows)
    cols={(i,k):j for j,(i,k) in enumerate((i,k) for i in sorted(V-{0},key=order.get) for k in range(3))}
    assert len(cols)==930
    E=[]
    for i,j,g in rows:
        if {i,j}<=w.MOVED:assert g==w.ZERO
        if {i,j}&virtual:
            assert i in L and j in L and w.c.add(L[i],g)==L[j]
        if {i,j}<=w.BACK and (i,j,g) not in add and (i,j,g) not in w.graph("common")[0]:
            exc=({(22,45,(0,0,1)),(30,55,(1,-1,0))} if mode=="Q"
                 else {(6,32,w.ZERO),(32,56,w.ZERO)})
            assert (i,j,g) in exc and i in (22,30,6,32)
        d=w.distance(i,j,g,X)
        a=[(cols[q,k],sg*x) for q,sg in ((i,-1),(j,1))
           for k,x in enumerate(d) if (q,k) in cols and x]
        x,y,z=d
        h,l,m=g
        b=(x*h,y*l,z*m,x*l+y*h,y*m+z*l,z*h+x*m)
        a.extend((len(cols)+k,t0) for k,t0 in enumerate(b) if t0)
        E.append(a)
    w.singular_bound(E,936,True)
    return len(E)

def rref(rows):
    a=[[int(x)%PRIME for x in row] for row in rows]
    pivots=[]
    for j in range(len(a[0])):
        r=len(pivots)
        q=next((k for k in range(r,len(a)) if a[k][j]),None)
        if q is None:continue
        a[r],a[q]=a[q],a[r]
        h=pow(a[r][j],-1,PRIME)
        a[r]=[x*h%PRIME for x in a[r]]
        for k,v in enumerate(a):
            if k!=r and v[j]:
                a[k]=[(x-v[j]*y)%PRIME for x,y in zip(v,a[r])]
        pivots.append(j)
    return a[:len(pivots)],pivots


def fixed(rows,nodes,coords):
    M=[]
    for i,j,g in sorted(rows):
        assert g==w.ZERO
        v=[0]*(3*len(nodes))
        for k,x in enumerate(w.distance(i,j,g,coords)):
            v[3*nodes.index(i)+k]=-x%PRIME
            v[3*nodes.index(j)+k]=x%PRIME
        M.append(v)
    return M


def cross_rows():
    """Four common forms, obtained without reading the switch at run time.
    Pivot choices are valid over the rationals and in a real neighbourhood.
    """
    assert set(A+V).isdisjoint(pred.PICK)
    assert set(U)|{242,286}==w.MOVED
    assert len({pred.cluster()[i] for i in SA})==1
    clique={w.rod(i,j,w.ZERO) for g in (A[:4],A[4:7],A[7:])
            for i,j in combinations(g,2)}
    assert len(clique)==15 and clique<=w.graph("common")[0]
    B,b=rref(fixed(clique,A,w.Q))
    assert len(b)==15
    def reduce(v):
        for u,k in zip(B,b):
            v=[(x-v[k]*y)%PRIME for x,y in zip(v,u)]
        return v
    Q={e for e in w.graph("Q")[0] if set(e[:2])<=set(A+U) and e[2]==w.ZERO}
    P={e for e in w.graph("P")[0] if set(e[:2])<=set(V) and e[2]==w.ZERO}
    sc={w.rod(i,j,w.ZERO) for i,j in combinations(SA,2)}
    R=Q|Q3
    T=P|P2|sc
    assert (len(R),len(T))==(47,78)
    M,m=rref(fixed(R,U+A,w.Q))
    assert m[:24]==list(range(24)) and len(m)==44
    N,n=rref(fixed(T,V,w.P))
    assert len(n)==68 and len(V)==25
    Q5,cols=rref(reduce(v[24:]) for v in M[24:])
    assert len(cols)==5
    # Rigid motions restricted to V are independent. The P constraints
    # leave at most one more mode. Find one such direction modulo PRIME.
    a,b0,c=(w.P[i] for i in A[:3])
    assert any(x%PRIME for x in w.cross(w.sub(a,b0),w.sub(a,c)))
    basis=[]
    for j in sorted(set(range(75))-set(n)):
        v=[0]*75
        v[j]=1
        for r,i in enumerate(n):v[i]=-N[r][j]%PRIME
        basis.append([v[3*V.index(i)+k] for i in A for k in range(3)])
    responses,piv=rref([[w.pg.dot(v,r)%PRIME for r in Q5] for v in basis])
    assert len(piv)==1
    k=piv[0]
    K,y=rref([[(x-responses[0][j]*z)%PRIME for x,z in zip(v,Q5[k])]
              for j,v in enumerate(Q5) if j!=k])
    assert len(y)==4
    out=[[(A[j//3],j%3,x) for j,x in enumerate(v) if x] for v in K]
    assert all(len(r)==15 for r in out)
    return out


def select(name):
    G=sorted((e for e,_,_ in w.graph("common")[1]["GSSG"]),
             key=lambda e:w.norm2(w.distance(*e)))
    assert len(G)==8 and set(G)=={e for e,_,_ in w.graph("P")[1]["GSSG"]}
    if name=="A":
        assert A6=={e for d,e in pure.six("all")}
        lo=w.norm2(w.distance(60,303,w.ZERO))
        hi=w.norm2(w.distance(*LIMIT))
        assert lo<hi
        for X,mode,T in ((w.Q,False,A6|Q3|BOTH),(w.P,True,P2|BOTH)):
            assert not T.intersection(w.hc.bond_set(mode))
            assert max(w.norm2(w.distance(*e,X)) for e in T)==hi
        return BOTH,cross_rows(),A6
    if name=="G6":sel=G6
    elif name=="short":
        sel={e for e in G if w.norm2(w.distance(*e))<(6*w.S)**2}
    elif name=="long":
        sel={e for e in G if w.norm2(w.distance(*e))>(5*w.S)**2}
    else:raise ValueError(name)
    assert sel<=set(G) and len(sel)==6
    assert all(abs(w.isqrt(w.norm2(w.distance(*e)))-h*w.S)>pred.FINE for e in G for h in (5,6))
    return sel,[],sel


def build(folder,compiler="c++"):
    src=(tr.ROOT/'torus_rank.cpp').read_text().replace('plan.soft','true')
    src=src.replace('    vector<Bar> bars;','    vector<array<int,3>> special;\n    vector<Bar> bars;')
    src=src.replace('        assert(cin);\n        if(soft){','''        int terms=0;cin>>terms;assert(terms>=0&&terms<=10000);
        for(int k=0;k<terms;k++){int i,j,x;cin>>i>>j>>x;assert(0<=i&&i<m&&0<=j&&j<n&&0<x&&x<1000003);special.push_back({i,j,x});}
        assert(cin&&!soft);
        if(soft){''')
    src=src.replace('    }\n\n    void build(){','''        for(auto h:special){assert(A[h[1]][h[0]]==0);A[h[1]][h[0]]=h[2];}
    }

    void build(){''')
    src=src.replace('assert(-2<=v && v<=2)','assert(-8<=v && v<=8)')
    a=src.index('        Word powers[3][5];')
    b=src.index('    };\n    int attempts=',a)
    body='''        assert(plan.freecols[1]==904 && plan.freecols[2]==905);
        Word powers[3][17];
        for(int j=0;j<3;j++){
            powers[j][8]=1;
            Word inv=inverse(z[j]);
            for(int i=1;i<=8;i++){
                powers[j][8+i]=mul(powers[j][7+i],z[j]);
                powers[j][8-i]=mul(powers[j][9-i],inv);
            }
        }
        for(int k=0;k<int(allowed.size());k++){
            auto& term=allowed[k];
            Word a=1;
            for(int j=0;j<3;j++)a=mul(a,powers[j][term.shift[j]+8]);
            assert(term.row<904);
            data[k][0]=mul(plan.kernel[term.row][0],a);
        }
        for(int j=0;j<count;j++){
            Word val=0;
            for(int k=0;k<draws;k++)val=add(val,data[choice[j*draws+k][0]][0]);
            values[sample][offset+j]=mul(mul(plan.product,scale),val);
        }
'''
    src=src[:a]+body+src[b:]
    path=Path(folder)/"weak_gese_threshold.cpp"
    path.write_text(src)
    exe=path.with_suffix("")
    subprocess.run([compiler,"-O3","-std=c++17",str(path),"-o",str(exe)],check=True)
    return exe


def assemble(name):
    add,extra,q6=select(name)
    assert loaded("Q",frozenset(q6))==1018 and loaded("P",frozenset())==1012
    rows=sorted(t.baseline()|add)
    assert len(rows)+len(extra)==904
    order={i:3*j for j,i in enumerate(sorted(w.BACK,key=w.c.order(rows).get))}
    lines=["903 906"]
    inc=[]
    for r,(i,j,g) in enumerate(rows):
        d=w.distance(i,j,g)
        x=tuple(order[i]+k for k in range(3))
        y=tuple(order[j]+k for k in range(3))
        assert max(map(abs,g))<=1
        lines.append(" ".join(map(str,(*x,*y,*g,*(v%PRIME for v in d)))))
        inc.extend((r,col,t0) for t0,idx in ((w.ZERO,x),(g,y)) for col in idx)
    cols={(i,k):j for j,(i,k) in enumerate(
        (i,k) for i in sorted(w.BACK-{0},key=order.get) for k in range(3))}
    E=pure.matrix(rows,cols,True)
    special=[]
    blank="0 1 2 3 4 5 0 0 0 0 0 0"
    for r,e in enumerate(extra,len(rows)):
        lines.append(blank)
        for i,k,x in e:
            special.append((r,order[i]+k,x))
            inc.append((r,order[i]+k,w.ZERO))
        E.append([(cols[i,k],x) for i,k,x in e])
    # The generic determinant evaluator uses n+3 rows. The last two are
    # identically zero. Its two corresponding free columns are checked.
    lines.extend([blank,blank,str(len(special))])
    lines.extend(" ".join(map(str,a)) for a in special)
    assert len(list(lr.independent(dict(e) for e in E)))==904
    assert len(list(lr.independent({k:x for k,x in e if k<900} for e in E)))==900
    return lines,inc


def payload(name,out):
    lines,inc=assemble(name)
    target,groups=tr.checked_support("000100",inc,906,out)
    D={tuple(v[:3]):v[3] for v in out["dual"]}
    box=[range(-D[w.c.neg(e)],D[e]+1) for e in w.AXES]
    H={x for x in product(*box) if all(w.pg.dot(d,x)<=v for d,v in D.items())}
    assert target==len(H)-10
    M=list(product(range(out["m"]),repeat=3))
    U={w.c.add(h,q) for h in H for q in M}
    reflect=tuple(out["t"])
    assert len(reflect)==3 and all(type(x) is int and abs(x)<100 for x in reflect)
    U|={w.sub(reflect,x) for x in U}
    n=len(U)
    powers=[x for x in product(range(6),repeat=3) if sum(x)<=5]
    assert len(powers)==56
    assert any(all(w.c.add(a,x) in U for x in powers) for a in U)
    assert n==out["n"]
    cur=defaultdict(set)
    for h,rs in groups:
        for q in M:
            cur[w.c.add(h,q)].update(i for i in rs if i<904)
    new=[(h,sorted(rs)) for h,rs in sorted(cur.items()) if rs]
    lines.append(" ".join(map(str,(n+5,n//2+100,57,*reflect,len(new)))))
    for h,rs in new:lines.append(" ".join(map(str,(*h,len(rs),*rs))))
    return "\n".join(lines)+"\n",len(H),n


def verify(exe,name,record):
    content,m,n=payload(name,record)
    run=subprocess.run([str(exe)],input=content,capture_output=True,check=True,text=True)
    rank,attempts,allowed=map(int,run.stdout.split())
    assert rank==n-18,(name,rank,n-18)
    return m,n,rank


def main():
    if not __debug__:raise SystemExit("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="c++")
    parser.add_argument("--only",nargs="+")
    args=parser.parse_args()
    w.verify_geometry()
    pred.freeze()
    for a,b in product(("Q","P"),repeat=2):t.coarse(a,b)
    records=json.loads(gzip.decompress(SUPPORT.read_bytes()))
    with tempfile.TemporaryDirectory(prefix="weak-gese-") as tmp:
        exe=build(tmp,args.compiler)
        for name in (args.only or records.keys()):
            print(name,verify(exe,name,records[name]),flush=True)


if __name__=="__main__":main()
