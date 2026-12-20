"""The exact mixed radial threshold. Python standard library + python-flint.

All geometry and Laurent support checks are integral. Local eliminated
forms are rational. Polynomial interpolation uses Arb enclosures, then
one-sided integer Bernstein bounds and exact facts about the Taylor jet.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product, combinations
from math import comb, factorial
from pathlib import Path
import argparse
import gzip
import json
from flint import arb, arb_mat, ctx, fmpq, fmpq_mat
if __package__:
    from . import weak_gese_threshold as r
else:
    import weak_gese_threshold as r

t,w=r.t,r.w
A,V,U,SA=r.A,r.V,r.U,r.SA
Z=w.ZERO
DEG=(6,6,5)
ANCHOR=A+(129,60)
CONTACT=(13,136,Z)
PC=(192,286,Z)
BOUND=(60,303,Z)
DATA=Path(__file__).with_name("weak_gese_exact.json.gz")
SITES=sorted(w.BACK)
ORDER={v:k for k,v in enumerate(SITES)}
P=r.PRIME


def fixed(rows,sites,X=w.Q):
    out=[]
    for i,j,h in sorted(rows):
        assert h==Z
        u=[0]*(3*len(sites))
        for k,d in enumerate(w.distance(i,j,h,X)):
            u[3*sites.index(i)+k]=-d
            u[3*sites.index(j)+k]=d
        out.append(u)
    return out


def box(sites,phase):
    return {e for e in w.graph(phase)[0] if e[2]==Z and set(e[:2])<=set(sites)}


def rows(B):
    M,h=fmpq_mat(B).rref()
    R=M.tolist()[:h]
    assert len(R)==h
    return R


def pivots(B):
    return [next(i for i,x in enumerate(e) if x) for e in B]


def clear(B,raw):
    p=pivots(B)
    out=[]
    for e in raw:
        for v,j in zip(B,p):
            if e[j]:e=[x-e[j]*y for x,y in zip(e,v)]
        out.append(e)
    return rows(out)


def residual(B,n):
    rr=rows(B)
    assert pivots(rr)[:n]==list(range(n))
    return [v[n:] for v in rr[n:]]


def zero_coordinates(B,n):
    return [e+[fmpq(0)]*n for e in B]


@lru_cache(None)
def forms():
    """C = the three joint forms, Q and P = actual extra local forms.
    All act on the same 13 anchor positions, without any cell gain.
    """
    assert set(ANCHOR+V).isdisjoint(r.pred.PICK)
    assert len({r.pred.cluster()[i] for i in SA})==1
    core={w.rod(i,j,Z) for i,j in combinations(SA,2)}
    shared=box(A,"common")
    assert len(shared)==15
    K=rows(fixed(shared,A))
    Q=box(U+A,"Q")|r.Q3
    Q5=clear(K,residual(fixed(Q,U+A),24))
    P0=box(V,"P")|core|{PC}
    aux=tuple(i for i in V if i not in A)
    P10=clear(K,residual(fixed(P0,aux+A,w.P),42))
    assert (len(Q),len(P0),len(K),len(Q5),len(P10))==(47,77,15,5,10)
    assert len(rows(fixed(P0,V,w.P)))==67
    # Express the intersection by projecting the five Q rows off P10.
    B=[e+[fmpq(j==i) for i in range(5)] for j,e in enumerate(Q5)]
    proj=clear(zero_coordinates(P10,5),B)
    J=rows([e[-5:] for e in proj if not any(e[:-5])])
    assert len(J)==3
    C=rows((fmpq_mat(J)*fmpq_mat(Q5)).tolist())
    assert len(rows(C+P10))==10
    # C is realized by each of Q and P. With the other two Q contacts
    # to 129 and 60 there are four and seven further local readings.
    C=zero_coordinates(C,6)
    base=rows(fixed(box(ANCHOR,"common"),ANCHOR)+C)
    G=box(U+ANCHOR,"Q")|(r.A6-{CONTACT})
    Q4=clear(base,residual(fixed(G,U+ANCHOR),24))
    P7=clear(base,zero_coordinates(P10,6))
    assert (len(C),len(Q4),len(P7))==(3,4,7)
    assert all(len(v)==39 for v in C+Q4+P7)
    assert len(rows(C+Q4+P7))==14
    assert all(sum(v[k::3])==0 for v in C+Q4+P7 for k in range(3))
    return C,Q4,P7


def mod(x):
    a=fmpq(x)
    return (int(a.numer())*pow(int(a.denom()),-1,P))%P


@lru_cache(None)
def structure():
    c,q,p=forms()
    E=sorted(t.baseline()|{CONTACT})
    assert len(E)==899
    rows=[]
    def ix(i,k):
        return 3*ORDER[i]+k
    for i,j,g in E:
        d=w.distance(i,j,g)
        rows.append([(ix(a,k),h,fmpq(sign*x,w.S))
                     for a,h,sign in ((i,Z,-1),(j,g,1)) for k,x in enumerate(d) if x])
    for v in c+q+p:
        rows.append([(ix(ANCHOR[j//3],j%3),Z,x) for j,x in enumerate(v) if x])
    assert len(rows)==913
    return rows


def rank_check():
    a=[]
    for e in structure():
        v={j:mod(x) for j,g,x in e}
        for j,h,x in e:
            if h==Z:continue
            a0=j%3
            for k,g in enumerate(h):
                if not g:continue
                s=903+((a0 if a0==k else (3,4,5)[(a0+k+2)%3]))
                v[s]=v.get(s,0)+g*mod(x)
        a.append(v)
    rank=lambda b:len(list(t.lr.independent(b)))
    assert rank([{j:x for j,x in row.items()if j<903} for row in a[:902]])==900
    assert rank(a[:902])==902 and rank(a[:906])==906
    assert w.norm2(w.distance(*PC,w.P))<w.norm2(w.distance(*BOUND,w.Q))
    assert r.A6=={e for d,e in r.pure.six("all")}
    return (900,902,906)


def rephase(doc):
    """Separate integer row and column monomials, identical for all tests.
    The last 11 rows are alternatives for the same final determinant row.
    """
    S=[tuple(v) for v in doc["phase"]]
    assert len(S)==301 and all(len(v)==3 and all(type(x) is int for x in v) for v in S)
    assert all(S[ORDER[i]]==Z for i in ANCHOR)
    out=[]
    kinds=Counter()
    for m,row in enumerate(structure()):
        # For an edge the first triple is at the tail, the second at the
        # head. A shift of the row makes both monomials nonnegative.
        h=[w.sub(g,S[j//3]) for j,g,x in row]
        d=tuple(min(v) for v in zip(*h))
        e=[(j,w.sub(g,d),x) for (j,_,x),g in zip(row,h)]
        shifts={g for j,g,x in e}
        assert Z in shifts and len(shifts)<=2
        if m>=899:assert shifts=={Z}
        t0=max(shifts)
        kinds[t0]+=1
        out.append((t0,e))
    assert kinds==Counter({Z:838,(1,0,0):34,(0,1,0):14,(0,0,1):24,(1,0,1):3})
    lo=[]
    assert len(doc["dual"])==3
    for k,pair in enumerate(doc["dual"]):
        assert len(pair)==2
        caps=[]
        for sg,(a,b) in zip((-1,1),pair):
            assert len(a)==len(b)==903 and all(type(x) is int for x in a+b)
            assert all(a[min(i,902)]+b[j]>=sg*g[k]
                       for i,(h,e) in enumerate(out) for j,g,x in e)
            caps.append(sum(a)+sum(b))
        assert sum(caps)==DEG[k]
        lo.append(-caps[0])
    assert lo==[10,5,5]
    return out,lo


def compress(out,nfixed=827,ntests=11):
    """Eliminate the constant constraints. Their omitted determinant
    factor is real and nonzero, independent of z and of the last row.
    """
    fixed=[]
    moving=[]
    for h,e in out:
        if h==Z:
            fixed.append({j:arb(x) for j,g,x in e})
        else:
            moving.append((h,{j:arb(x) for j,g,x in e if g==Z},
                             {j:arb(x) for j,g,x in e if g==h}))
    R=fixed+[u for h,a,b in moving for u in (a,b)]
    active=set(range(nfixed))
    assert len(fixed)==nfixed+ntests and len(moving)+nfixed in (898,902)
    rows=[set() for _ in range(903)]
    for i,v in enumerate(R):
        for j in v:rows[j].add(i)
    avail=set(range(903))
    for _ in range(nfixed):
        # A floating priority is only a proposal. The signs and all
        # eliminations are checked by ball arithmetic.
        i=min(active,key=lambda j:(len(R[j]),j))
        e=R[i]
        x={j:abs(float(v.mid())) for j,v in e.items()}
        small=max(x.values())*1.e-4
        k=min((j for j in e if x[j]>small),key=lambda j:(len(rows[j]),-x[j],j))
        assert not e[k].contains(0)
        r={j:v/e[k] for j,v in e.items() if j!=k}
        for j in e:rows[j].remove(i)
        for m in rows[k]:
            f=R[m]
            v=f.pop(k)
            for j,y in r.items():
                if j in f:f[j]-=v*y
                else:
                    f[j]=-v*y
                    rows[j].add(m)
        rows[k].clear()
        active.remove(i)
        avail.remove(k)
    order=sorted(avail)
    assert len(order)==903-nfixed
    def dense(b):
        return [b.get(j,arb(0)) for j in order]
    groups=defaultdict(list)
    for h,a,b in moving:
        groups[h].append((dense(a),dense(b)))
    tails=[dense(b) for b in fixed[nfixed:]]
    return groups,tails


def permutation(groups):
    """One column order for every grid point, so all determinants use
    the same sign. Every subsequent pivot is independently certified."""
    U=[]
    for g in ((1,0,0),(0,0,1),(1,0,1),(0,1,0)):
        for a,b in groups[g]:
            U.append([float((x+((-1)**sum(g))*y).mid()) for x,y in zip(a,b)])
    width=len(U[0])
    avail=set(range(width))
    out=[]
    for i,u in enumerate(U):
        k=max(avail,key=lambda j:(abs(u[j]),j))
        assert u[k]
        avail.remove(k)
        out.append(k)
        for v in U[i+1:]:
            t0=v[k]/u[k]
            for j in avail:v[j]-=t0*u[j]
    out+=sorted(avail)
    assert sorted(out)==list(range(width))
    return out


def eliminate(A,T):
    n=len(A)
    M=arb_mat([u[:n] for u in A])
    det=M.det()
    assert not det.contains(0)
    D=M.solve(arb_mat([u[n:] for u in A]))
    K=arb_mat([u[n:] for u in T])-arb_mat([u[:n] for u in T])*D
    return det,K.tolist()


def samples(groups,tails,lo):
    """Common Gaussian elimination, first x, then z and finally y."""
    order=permutation(groups)
    def cols(u):
        return [u[j] for j in order]
    X,Y,V=(groups[e] for e in w.AXES)
    W=groups[(1,0,1)]
    X,Y,V,W=([[cols(u),cols(v)] for u,v in group] for group in (X,Y,V,W))
    tail=[cols(u) for u in tails]
    def at(v,t0):
        return [[a+t0*b for a,b in zip(u,w0)] for u,w0 in v]
    def flat(v):
        return [u for e in v for u in e]
    grid=((-3,-2,-1,1,2,3,4),(-3,-2,-1,1,2,3,4),(-3,-2,-1,2,3,4))
    assert tuple(len(a)-1 for a in grid)==DEG
    values={}
    for x in grid[0]:
        a,b=eliminate(at(X,x),flat(V+W+Y)+tail)
        a/=x**lo[0]
        for z in grid[2]:
            factors=[z]*24+[x*z]*3
            A=[[u+h*v for u,v in zip(b[2*j],b[2*j+1])] for j,h in enumerate(factors)]
            c,d=eliminate(A,b[54:])
            c/=z**lo[2]
            for y in grid[1]:
                B=[[u+y*v for u,v in zip(d[2*j],d[2*j+1])] for j in range(14)]
                f,g=eliminate(B,d[28:])
                f/=y**lo[1]
                assert len(g)==11 and all(len(e)==1 for e in g)
                values[x,y,z]=[a*c*f*e[0] for e in g]
    return grid,values


def tensor(dim,v):
    return product(*(range(n+1) for j,n in enumerate(dim) if j!=v))


def transform(U,T,shape,k):
    """Apply one exact or interval change of basis along tensor axis k."""
    out={}
    n=shape[k]
    for q in tensor(shape,k):
        def key(j):
            return q[:k]+(j,)+q[k:]
        h=arb_mat([U[key(j)] for j in range(n+1)])
        for j,row in enumerate((T*h).tolist()):
            out[key(j)]=row
    return out


def interpolate(grid,values):
    U={q:values[tuple(grid[i][k] for i,k in enumerate(q))]
       for q in product(*(range(n+1) for n in DEG))}
    for k,line in enumerate(grid):
        T=arb_mat([[x**j for j in range(len(line))] for x in line]).inv()
        U=transform(U,T,DEG,k)
    peak=max(abs(v) for row in U.values() for v in row)
    assert peak>0
    s=arb(peak.mid())
    U={q:[v/s for v in row] for q,row in U.items()}
    assert all(v.rad()<arb(1)/10**30 for row in U.values() for v in row)
    return U


def witness(doc):
    F=doc["witness"]
    assert len(F)==4 and all(len(e)==7 for e in F) and all(type(x) is int for e in F for x in e)
    return arb_mat(F)


def cubic(U,F):
    """The cubic forms come from four affine quotient coordinates.
    Infer the constant matrix of the seven P forms on that quotient."""
    B=[]
    for k in product(range(4),repeat=3):
        if sum(k)!=3:continue
        v=[arb(0)]*11
        for h,row in U.items():
            y=comb(h[0],k[0])*comb(h[1],k[1])*comb(h[2],k[2])
            if y:
                v=[x+y*a for x,a in zip(v,row)]
        B.append(v)
    index=None
    for t0 in combinations(range(10),4):
        A=arb_mat([B[j][:4] for j in t0])
        if not A.det().contains(0):
            index=t0
            break
    assert index is not None
    K=A.solve(arb_mat([B[j][4:] for j in index])).transpose()
    # Extra check, not used to infer exact equality of spans.
    E=K*arb_mat([v[:4] for v in B]).transpose()-arb_mat([v[4:]for v in B]).transpose()
    assert all(x.contains(0) for e in E.tolist() for x in e)
    D=F*K
    H=(D+D.transpose()).tolist()
    for j in range(1,5):
        assert arb_mat([u[:j] for u in H[:j]]).det()>0
    return index


def laurent(U,F):
    keys=list(product(*(range(n+1)for n in DEG)))
    Q=arb_mat([U[h][:4]for h in keys])
    P1=arb_mat([U[h][4:]for h in keys])
    weights=(Q*F*P1.transpose()).tolist()
    D=defaultdict(lambda:arb(0))
    for i,a in enumerate(keys):
        for j,b in enumerate(keys):
            x=tuple(v-u+d for u,v,d in zip(a,b,DEG))
            D[x]+=weights[i][j]
    return D


@lru_cache(None)
def stereo_axis(d,sign):
    # Coefficient of (i*x)^j in sign^h (1+ix)^(d+h) (1-ix)^(d-h).
    return arb_mat([[(1 if sign==1 or (k-d)%2==0 else -1)
                     *sum((-1)**(j-i)*comb(k,i)*comb(2*d-k,j-i) for i in range(j+1))
                     for k in range(2*d+1)] for j in range(2*d+1)])


def stereo(D,s):
    Z1={k:[v] for k,v in D.items()}
    for i,j in enumerate(DEG):
        Z1=transform(Z1,stereo_axis(j,s[i]),tuple(2*d for d in DEG),i)
    out={}
    for k,(v,) in Z1.items():
        n=sum(k)
        if n%2:continue
        if s==(1,1,1) and n<6:
            assert v.contains(0)
            continue
        a=v*(-1 if n%4==2 else 1)
        # Reuse both lower signs in every chart. The scale is positive.
        out[k]=tuple(int((sg*a*10**22).lower().floor().unique_fmpz()) for sg in (1,-1))
    return out


def table(dims):
    a,b,c=dims
    return [0]*((a+1)*(b+1)*(c+1))


def chart(out,k,sgn):
    if k<0:dims=(2*DEG[0],2*DEG[1],2*DEG[2])
    else:dims=(sum(DEG)-3,max(DEG)*2,max(DEG)*2)
    D=table(dims)
    for h,v in out.items():
        if k>=0:j=((sum(h)-6)//2,h[(k+1)%3],h[(k+2)%3])
        else:j=h
        s=sum(a for a,b in zip(j,sgn) if b<0)%2
        i,t0,u=j
        D[(i*(dims[1]+1)+t0)*(dims[2]+1)+u]=v[s]
    return dims,D


@lru_cache(None)
def bern(n):
    # All entries are nonnegative. Multiply by n! globally.
    return [[comb(i,j)*(factorial(j)*factorial(n-j)) for j in range(i+1)]
            for i in range(n+1)]


@lru_cache(None)
def divide(n):
    # First half of a midpoint split in Bernstein coordinates, scaled
    # by 2^n. The right half follows by reversing both axes.
    return [[comb(i,j)<<(n-i) for j in range(i+1)] for i in range(n+1)]


def axis(D,dims,k,split=False):
    n=dims[k]
    step=1
    for h in dims[k+1:]:step*=h+1
    size=step*(n+1)
    mat=divide(n) if split else bern(n)
    def run(reverse):
        V=[0]*len(D)
        for h in range(0,len(D),size):
            for r0 in range(h,h+step):
                a=D[r0:r0+size:step]
                if reverse:a.reverse()
                b=[sum(x*y for x,y in zip(row,a)) for row in mat]
                if reverse:b.reverse()
                V[r0:r0+size:step]=b
        return V
    return (run(False),run(True)) if split else run(False)


def bernstein(dims,U,conical):
    for i in range(3):U=axis(U,dims,i)
    plane=(dims[1]+1)*(dims[2]+1)
    stack=[(U,0,conical)]
    count=0
    peak=0
    while stack:
        D,depth,origin=stack.pop()
        peak=max(peak,depth)
        if min(D[plane:] if origin else D)>0:continue
        assert depth<32 and count<5000,(depth,count)
        count+=1
        for i,x in enumerate(axis(D,dims,0,True)):
            for y in axis(x,dims,1,True):
                for z in axis(y,dims,2,True):
                    stack.append((z,depth+1,origin and i==0))
    return count,peak


def verify_poly(U,F,verbose=False):
    seed=cubic(U,F)
    D=laurent(U,F)
    hist=[]
    for s in product((1,-1),repeat=3):
        out=stereo(D,s)
        for k in (range(3) if s==(1,1,1) else (-1,)):
            stat=[]
            for a,b in product((1,-1),repeat=2):
                dims,H=chart(out,k,(1,a,b))
                stat.append(bernstein(dims,H,k>=0))
            if verbose:print(s,k,stat,flush=True)
            hist.extend(stat)
    return seed,len(hist),sum(h for h,t0 in hist),max(t0 for h,t0 in hist)


def verify(verbose=False):
    doc=json.loads(gzip.decompress(DATA.read_bytes()))
    F=witness(doc)
    h=rank_check()
    U,lo=rephase(doc)
    if verbose:print("Affine ranks",h,"support offset",lo,flush=True)
    ctx.prec=480
    groups,tails=compress(U)
    grid,values=samples(groups,tails,lo)
    polys=interpolate(grid,values)
    if verbose:print("294 interpolation nodes passed",flush=True)
    return verify_poly(polys,F,verbose)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-v","--verbose",action="store_true")
    args=parser.parse_args()
    print("Mixed threshold",verify(args.verbose))
