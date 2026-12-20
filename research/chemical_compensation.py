"""Exact composition and moment paths of CHEMICAL_COMPENSATION.md.
Numbers in path() are per external four-arm unit. Only the final print
converts percentages to floating point. No phase threshold is fitted.
"""
from fractions import Fraction as Q

A,B,C,D=map(Q,("0.3115","0.125","0.0635","0.25"))
GE=Q("1.125")
SE=Q("4.5")
Z=Q(0)


def endpoints(L):
    assert L in (6,7)
    k=L-5
    return (-A-D-C,-A-D,-D,k*A-D,k*A-D+B,k*A-D+B+C)


def mix(u,v,a):
    assert 0<=a<=1
    return tuple((1-a)*i+a*j for i,j in zip(u,v))


def knots(L,sigma):
    k=L-5
    lo,t0,sm,sp,t1,hi=endpoints(L)
    s=Q(sigma)
    assert sm<=s<=sp
    delta=max(-B,min(s,sp/(k+1)))
    return {lo:(A,Z,Z), t0:(A,Z,Z),
            s:(Z,Z,D+s), Z:(max(delta,Z),max(-delta,Z),D+delta),
            t1:(Z,B,k*A),hi:(Z,B,k*A)}


def path(L,sigma,t):
    t=Q(t)
    sigma=Q(sigma)
    k=L-5
    lo,t0,sm,sp,t1,hi=endpoints(L)
    assert lo<=t<=hi
    f=knots(L,sigma)
    keys=sorted(f)
    u,v=next((u,v) for u,v in zip(keys,keys[1:]) if u<=t<=v)
    J,P,Six=mix(f[u],f[v],(t-u)/(v-u))
    assert min(J,P,Six)>=0 and J*P==0 and J+Six/k<=A and P<=B
    offset=t-min(t1,max(t0,t))
    assert t==Six-D-J+P+offset
    # site fractions conditioned on the corresponding row of the template
    r={4:J/A,5:1-(J+Six/k)/A,L:Six/(k*A)}
    y={4:1-P/B,5:P/B}
    h={2:max(-offset,Z)/C,3:1-abs(offset)/C,4:max(offset,Z)/C}
    assert all(sum(v.values())==1 and min(v.values())>=0 for v in (r,y,h))
    # true chain numbers, including the two short shared bridges per dimer
    hist={i:Q(0) for i in range(1,L+1)}
    hist[1]=3*A+2*(B+C)+D
    hist[2]=B
    hist[3]=C
    for n,p in [(A,r),(B,y),(C,h)]:
        for i,z in p.items():
            hist[i]+=n*z
    s=sum(i*n for i,n in hist.items())
    assert sum(hist.values())==2*GE and s==SE+t
    N=s+GE
    x=GE/N
    phi=D/s
    U=sum(max(i-5,0)*n for i,n in hist.items())/s
    q=sum(max(i-2,0)*n for i,n in hist.items())/s
    aa=sum(max(i-4,0)*n for i,n in hist.items())/s
    bb=2*sum(n for i,n in hist.items() if i>=4)/s
    cc=hist[3]/s
    assert U==Six/s and aa+bb+cc==q==(Q("1.5615")+t)/s
    assert aa==(A+D+t-offset)/s and bb==2*(A+B+max(offset,Z))/s
    assert cc==(2*C-abs(offset))/s
    assert max(aa-bb/2,Z)<=U<=aa*k/(k+1)
    delta=5*x-1+(1-x)*(U-phi)
    assert delta*N==J-P-offset
    assert (t==sigma)==(delta==0) and (t<sigma)==(delta>0)
    modes=(1-x)*U+max(-delta,Z)
    stress=(1-x)*phi+max(delta,Z)
    assert stress-modes==5*x-1
    return dict(t=t,sigma=sigma,site=(r,y,h),x=x,phi=phi,N=N,
                J=J,P=P,Z=Six,q=q,A=aa,B=bb,C=cc,U=U,hist=hist,
                delta=delta,f=modes,s=stress,xstar=GE/(GE+SE+sigma))


def sharp(L):
    lo,t0,sm,sp,t1,hi=endpoints(L)
    k=L-5
    return dict(x=(GE/(GE+SE+hi),GE/(GE+SE+lo)),
                onset=(GE/(GE+SE+sp),GE/(GE+SE+sm)),
                U=((D-B)/SE,k*(A+D)/((k+1)*SE)))


def balanced_653():
    dimers,regular,active=194,194,265
    M=2*(dimers+regular+active)
    g=M+dimers
    h={1:3*(dimers+regular)+2*active+2*dimers,3:2*active,6:dimers+regular}
    s=sum(i*x for i,x in h.items())
    assert s==6000 and g==1500 and sum(h.values())==2*g
    assert 2*dimers==h[6]
    abc=(2*h[6],2*h[6],h[3])
    assert Q(sum(abc),s)==Q(347,1000)
    return g,s,h,abc


if __name__=='__main__':
    print("Balanced 653:",balanced_653())
    for L in (6,7):
        print("L =",L)
        for key,rng in sharp(L).items():
            print(key,tuple(str(x) for x in rng),tuple(round(float(x)*100,8) for x in rng))
        for sigma in ("-0.015","0","0.015"):
            p=path(L,sigma,0)
            print(sigma,"x*",float(p["xstar"]),"U",float(p["U"]),"delta",p["delta"],
                  "f",p["f"],"s",p["s"],"4+ chains per 2000",
                  [str(2000*p['hist'][j]) for j in range(4,L+1)])
