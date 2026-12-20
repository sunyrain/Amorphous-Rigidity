"""Existence of exact 20% Ge pairs by a validated right inverse.

Uses python-flint (Arb) for certified transcendental functions.
The input is a rational centre. No optimization library is needed to
check the centre, its errors, or the 34-dimensional right inverse.
"""
from itertools import product,combinations
import json
from pathlib import Path
import argparse
from flint import arb as R, acb as C, arb_mat, ctx
if __package__:
    from . import periodic_geometry as pg
else:
    import periodic_geometry as pg

N=380
M=390
S=10**24
SIDE=22448700*(S//pg.U)
D=pg.c.DATA/'matched_center.json'
SHIFT=tuple(sorted(map(int,pg.database(pg.MATCH)['changes']['000100'])))
I=tuple(range(N))
J=tuple(N+SHIFT.index(i) if i in SHIFT else i for i in I)
SUB=(0,2,3,5,6,8,9,11,12,14,16,17,18,19)
TARGET=(41395860,9645058,13344109,114151539,25604349,-13305970,
        804352932,-14327729,14260723,1784201900,754823,-1388011,
        2916415518,4105197,-12339870,7627449,9811521,18036114,237000000,235000000)
# GG / GS / SS kernel, and the two mean bond lengths, follow the five BT triples.


def read(path=D):
    obj=json.loads(Path(path).read_text())
    assert obj['scale']==S and obj['side']==SIDE and obj['moved']==list(SHIFT)
    p=obj['xyz']
    assert len(p)==M and all(len(v)==3 and all(type(t) is int for t in v) for v in p)
    for code,index in zip(pg.DUO,(I,J)):
        L,q=pg.coordinates(code,pg.MATCH)
        assert L*(S//pg.U)==SIDE
        assert all(2*abs(x-y*(S//pg.U))<S//pg.U
                   for i,v in zip(index,q) for x,y in zip(p[i],v))
    return p


def add_pair(grad,k,a,b,d,t):
    for i,x in enumerate(d):
        u=x*t
        grad[k][3*a+i]-=u
        grad[k][3*b+i]+=u


def real_sums(p,idx,val,grad):
    pi=R.pi()
    center=(5375,7625,9875)
    n=[0,0,0]
    s0=R(47)/8
    shift=R(304)/100
    cutoff=pg.CUTOFF*(S//pg.U)
    for a,b in combinations(idx,2):
        step=[y-x for x,y in zip(p[a],p[b])]
        d=[z-SIDE*((z+SIDE//2)//SIDE) for z in step]
        d2=sum(x*x for x in d)
        # A 10^-12 A margin is far larger than the actual certification box.
        assert abs(4*d2-SIDE**2)>10**36*200
        if 4*d2>SIDE**2:continue
        assert min(SIDE-2*abs(v) for v in d)>10**13
        assert d2>(23*S//10)**2
        t=int(a>=76)+int(b>=76)
        norm=(38,76,152)[t]
        r=R(d2).sqrt()/S
        v=[R(x)/S/r for x in d]
        score=slope=R(0)
        for z in (s0*(r-shift),s0*(r+shift)):
            si,co=z.sin_cos()
            u=si/z
            score+=u**4
            slope+=4*s0*u**3*(co-u)/z
        val[15+t]+=score/norm
        if grad:add_pair(grad,15+t,a,b,v,slope/norm)
        if d2<cutoff**2:
            assert d2<(243*S//100)**2 and t in (1,2)
            n[t]+=1
            den=(0,304,152)[t]
            val[17+t]+=r/den
            if grad:add_pair(grad,17+t,a,b,v,R(1)/den)
        else:
            assert d2>(29*S//10)**2
        if 16*d2<=289*S*S or d2>=121*S*S:continue
        ci=4 if a<76 else -1
        cj=4 if b<76 else -1
        raw=(R(2)/N,R(2*ci*cj)/(25*N),R(ci+cj)/(5*N))
        group=0 if 4*d2<169*S*S else (1 if 16*d2<1225*S*S else 2)
        z=(1000*r-center[group])*pi/2250
        si,co=z.sin_cos()
        weight=co**6
        slope=-6*co**5*si*1000*pi/2250
        for k,x in enumerate(raw,6+group*3):
            val[k]+=weight*x
            if grad:add_pair(grad,k,a,b,v,slope*x)
    assert n==[0,304,152]


def frequencies():
    # Half of reciprocal space, with both signs in the weights.
    pi=R.pi()
    dk=2*pi*S/SIDE
    assert 10*dk>R(26)/10
    h=R(3)/5
    a=R(1)/4-15/(8*pi*pi)
    for n in product(range(-9,10),repeat=3):
        if n<=(0,0,0):continue
        r=dk*R(sum(v*v for v in n)).sqrt()
        bands=[]
        for q in (1,2):
            if abs(r-q)>h:continue
            assert abs(r-q)<h
            den=4*pi*h*(R(3)*q*q/4+a*h*h)
            z=pi*(r-q)/(2*h)
            wt=2*dk**3*z.cos()**4/(N*den)
            bands.append((q,wt))
        if bands:yield n,bands


def spectral(p,idx,val,grad):
    pi=R.pi()
    dk=2*pi*S/SIDE
    axis=[{n:[C(0,2*pi*n*p[i][d]/SIDE).exp() for i in idx]
           for n in range(-9,10)} for d in range(3)]
    c=(R(-1)/5,R(4)/5)
    ci=[c[a<76] for a in idx]
    for n,bands in frequencies():
        modes=zip(*(axis[d][m] for d,m in enumerate(n)))
        e=[x*y*z for x,y,z in modes]
        g=sum(e[:76],C(0))
        a=g+sum(e[76:],C(0))
        b=g-a/5
        v=(a.real*a.real+a.imag*a.imag,b.real*b.real+b.imag*b.imag,
           a.real*b.real+a.imag*b.imag)
        for q,w in bands:
            f=3*(q-1)
            for j in range(3):val[f+j]+=v[j]*w
        if not grad:continue
        ag,ar,bg,br=a.imag,a.real,b.imag,b.real
        for t,z,x in zip(idx,e,ci):
            re,im=z.real,z.imag
            aa=ag*re-ar*im
            bb=bg*re-br*im
            u=2*aa,2*x*bb,bb+x*aa
            for q,w in bands:
                f=3*(q-1)
                for r,dp in enumerate(u):
                    row=grad[f+r]
                    y=w*dp
                    for j,d in enumerate(n):
                        if d:row[3*t+j]+=y*d
    if grad:
        for row in grad[:6]:
            for i in range(3*M):row[i]*=dk


def evaluate(p,jacobian=False):
    total=[];derivatives=[]
    for s,idx in enumerate((I,J)):
        val=[R(0) for _ in TARGET]
        grad=[[R(0)]*(3*M) for _ in TARGET] if jacobian else None
        real_sums(p,idx,val,grad)
        spectral(p,idx,val,grad)
        diff=[x-R(y)/10**8 for x,y in zip(val,TARGET)]
        for j in (SUB if s else range(20)):
            total.append(diff[j])
            if grad:derivatives.append(grad[j])
        if grad:
            assert all(x.is_finite() for row in grad for x in row)
    assert len(total)==34 and all(x.is_finite() for x in total)
    return total,derivatives


def partial_minors(A):
    # Six Ge observables, then 14 equations per independent set of 10 Se.
    sel=(8,120,227,117,196,166)
    g=[[A[3*i,j]/25+A[3*i+1,j]+2*A[3*i+2,j]/5 for j in sel]
        for i in range(5)]+[[A[15,j] for j in sel]]
    u=[3*t+h for t in SHIFT for h in range(3)]
    cols=(2,14,8,0,28,12,26,23,16,11,5,29,22,18)
    q=[[A[i,u[j]] for j in cols] for i in SUB]
    cols=(15,0,4,27,2,18,19,29,1,17,20,11,3,13)
    p=[[A[20+i,3*N+j] for j in cols] for i in range(14)]
    for v,cap in zip((g,q,p),(531,2445,2036)):
        r=arb_mat(v).inv()
        norms=[sum(abs(r[i,j]) for j in range(len(v))) for i in range(len(v))]
        assert all(x<cap for x in norms)
        print('submatrix',len(v),'inverse inf',max(float(x.abs_upper()) for x in norms))
    assert 2*10**8*333*2445<10**18


def verify(path=D):
    ctx.prec=180
    p=read(path)
    err,Df=evaluate(p,True)
    assert all(abs(x)<R(1)/10**23 for x in err)
    A=arb_mat(Df)
    T=A.transpose()
    B=T*(A*T).inv()
    check=A*B
    norms=[sum(abs(B[i,j]) for j in range(34)) for i in range(3*M)]
    assert all(x<333 for x in norms)
    assert all(abs(check[i,j]-int(i==j))<R(1)/10**30
               for i in range(34) for j in range(34))
    # H bound from individual summands in MATCHED_OBSERVABLES.md.
    assert 10**8*333**2*10<10**18
    print('equations',len(err),'max residual',max(float(x.abs_upper()) for x in err))
    print('right inverse inf',max(float(x.abs_upper()) for x in norms))
    print('number of reciprocal representatives',sum(1 for x in frequencies()))
    partial_minors(A)
    return err,A,B


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--center',type=Path,default=D)
    args=parser.parse_args()
    verify(args.center)
