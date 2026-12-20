"""Uniform shear comparisons by primal and dual trials at multiple anchors.

All calculations in the certificate, including the construction of the
interpolation weights, use integers and fractions.
"""
from fractions import Fraction as F
import json
import argparse
from functools import lru_cache
from pathlib import Path
if __package__:
    from . import shear_anchors as a
else:
    import shear_anchors as a


def read(src=a.ARCHIVE):
    raw=json.loads(Path(src).read_text())
    assert [tuple(v[:3]) for v in raw]==list(a.todo())
    out={}
    for h,code,s,lo,hi,l,r in raw:
        assert all(type(j) is int for j in (lo,hi,l,r))
        assert 0<=hi-lo<=2 and 0<=r-l<=2
        x=F(s)
        assert lo>r>=l>0 if x else (l==r==0 and (lo>0 or lo<=0<=hi))
        out.setdefault((h,code),{})[x]=tuple(F(z,a.SCALE) for z in (lo,hi,l,r))
    return out


def eliminate(M,b):
    # Exact small solve on interval midpoints. The following inequalities
    # check these weights a posteriori, so even inexact weights would do.
    n=len(b)
    w=[row[:]+[y] for row,y in zip(M,b)]
    for j in range(n):
        d=w[j][j]
        if not d: raise ArithmeticError('dependent interpolants')
        for i in range(j+1,n):
            g=w[i][j]/d
            for k in range(j+1,n+1):
                w[i][k]-=g*w[j][k]
    sol=[None]*n
    for i in reversed(range(n)):
        sol[i]=(w[i][-1]-sum(w[i][j]*sol[j] for j in range(i+1,n)))/w[i][i]
    return sol


def gram(X,db):
    # Midpoint-radius enclosures for strong and unscaled torsional parts.
    g=[];d=[];p=[];q=[]
    for x in X:
        lo,hi,l,r=db[x]
        g.append((lo+hi)/2);p.append((hi-lo)/2)
        d.append((l+r)/2);q.append((r-l)/2)
    S=[];T=[]
    for i,x in enumerate(X):
        u=[];v=[]
        for j,y in enumerate(X):
            if i==j:
                u.append((g[i]-d[i],p[i]+q[i]))
                v.append((d[i]/x,q[i]/x))
            else:
                u.append(((x*g[j]-y*g[i])/(x-y),(x*p[j]+y*p[i])/abs(x-y)))
                v.append(((g[i]-g[j])/(x-y),(p[i]+p[j])/abs(x-y)))
        S.append(u);T.append(v)
    return g,p,S,T


def upper(M,c):
    return sum(c[i]*c[j]*w+abs(c[i]*c[j])*r for i,row in enumerate(M)
               for j,(w,r) in enumerate(row))


def coefficients(G,X,t,dual):
    g,p,S,T=G
    n=len(X)
    M=[[S[i][j][0]+(X[i]*X[j]/t if dual else t)*T[i][j][0]
         for j in range(n)] for i in range(n)]
    b=g if dual else [F(1)]*n
    w=eliminate(M,b)
    den=10**14
    if dual:
        c=[F(round(z*den),den) for z in w]
        intercept=2*sum(k*f-abs(k)*e for k,f,e in zip(c,g,p))-upper(S,c)
        return intercept,upper(T,[k*x for k,x in zip(c,X)])
    c=[F(round(z*den/sum(w)),den) for z in w]
    c[0]+=1-sum(c)
    assert sum(c)==1
    return upper(S,c),upper(T,c)


def nearby(db,t,count=4):
    result=[]
    for x in sorted((s for s in db if s),key=lambda x:(max(x/t,t/x),x)):
        if all(max(x/y,y/x)>=F(6,5) for y in result):
            result.append(x)
            if len(result)==count:break
    return tuple(result)


class Envelope:
    def __init__(self,db):
        self.db=db
        self.cache={}
    def trial(self,t,dual):
        X=nearby(self.db,t)
        if X not in self.cache:self.cache[X]=gram(X,self.db)
        return coefficients(self.cache[X],X,t,dual)


def prove_interval(high,low,start,end,ratio=F(1),level=0):
    # L_high - ratio*U_low is concave. The same coefficients must
    # be used at the two ends. Re-optimizing at each end is unsound.
    t=(start+end)/2
    C,D=high.trial(t,True)
    A,B=low.trial(t,False)
    assert D>0
    if all(C-D/x>ratio*(A+B*x) for x in (start,end)):
        return 1
    if level>=24:
        raise ArithmeticError(f'unresolved at {float(t):.13g}')
    return (prove_interval(high,low,start,t,ratio,level+1)+
            prove_interval(high,low,t,end,ratio,level+1))


def compare(data,h,verbose=True):
    Q,P=[data[h,v] for v in a.pg.DUO]
    EQ,EP=Envelope(Q),Envelope(P)
    prev=min(x for x in P if x)
    assert P[F(0)][0]>Q[prev][1]
    sign=True
    stats=[]
    for x,y in a.BRACKETS[h]:
        l,r=F(x),F(y)
        H,L=(EP,EQ) if sign else (EQ,EP)
        stats.append(prove_interval(H,L,prev,l))
        # Concavity of each optimal energy gives H'-L'<0 throughout.
        assert H.db[l][0]>L.db[l][1]
        assert H.db[r][1]<L.db[r][0]
        assert H.db[l][3]/l<L.db[r][2]/r
        prev=r
        sign=not sign
    H,L=(EP,EQ) if sign else (EQ,EP)
    stats.append(prove_interval(H,L,prev,F(1)))
    H,L=(EQ,EP) if h else (EP,EQ)
    count=prove_interval(H,L,F('4e-5'),F('4e-3'),F('1.01'))
    if verbose:print('embedding',h,'brackets',a.BRACKETS[h],'pieces',stats,'1.01 pieces',count)
    return stats,count


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=a.ARCHIVE)
    args=parser.parse_args()
    data=read(args.source)
    for h in range(2):
        compare(data,h)


if __name__=='__main__':
    main()
