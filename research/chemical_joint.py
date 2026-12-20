"""Joint necessary tests on ring geometry and bond-resolved Se classes."""
from fractions import Fraction as F
from math import factorial, sqrt, log, tanh
from functools import lru_cache

if __package__:
    from . import chemical_shell as sh
else:
    import chemical_shell as sh

A,C=sh.A,F("3.04")
D=C-3*sh.PI/A
RATE=F(9,2)
Q=F(347,1000)
AA=F("0.5615")/F("4.5")
BB=F("0.873")/F("4.5")
CC=F("0.127")/F("4.5")
PHI=F(1,18)


@lru_cache(None)
def probe():
    b,w=sh.aperture(C)
    c,u=sh.aperture(D)
    co=tuple((x-RATE*y,e+RATE*g)for (x,e),(y,g)in zip(w,u))
    assert all(x+e<0 for x,e in co[:6])
    center,sigma,miss,den=sh.data(b-RATE*c,co)
    assert center<F(".125047") and sigma<F(".025667")
    assert miss<F(".001991") and den<F(".000016")
    assert sh.cubic_contrast(C,D,RATE)<379000
    return center,sigma,miss,den


def short_bounds():
    """Lower contributions of uncounted pairs and signed-weight minimum."""
    # All other atoms at least 2.10 apart. The first negative lobe of
    # sinc^4 at the auxiliary center is the worst loss on true bonds.
    assert A*(F("2.1")-D)>F("3.9")
    for j in range(390,460):
        t=F(2*j+1,200)
        v=abs(sum((-t*t)**i/factorial(2*i+1)for i in range(16)))
        assert F(5)**32/factorial(33)<F("1e-12")
        assert v+F(".0025")+F("1e-12")<F(".22")
    assert F(1)/F("4.6")<F(".22")
    loss=RATE*(F(".22")**4+(A*(F("2.1")+D-sh.EPS))**(-4))
    assert loss<F(".0106")
    # Nonbonded pairs. Sign of the main terms by common sine zeros.
    for s in (F("2.5"),F("6.5")):
        assert (s-D)**4>=RATE*(s-C)**4
    tail=RATE*(sh.packing(F("6.5"),D)+sh.packing(F("2.5"),-D+sh.EPS))
    assert tail<F(".0081")
    z=F(".15")*A
    w=sum((-z*z)**j/factorial(2*j+1)for j in range(6))
    assert w>0 and w**4-RATE/(3*sh.PI-z)**4>F(".5866")
    return loss,tail,w**4-RATE/(3*sh.PI-z)**4


def max_weight(tau=1,M=10**6,mean=F("2.4")):
    return (F(".125047")+F(".025667")*tau+F(".001991")+F(".000016")+
            F(M,sh.VOLUME)+F(".0081")+F(".0106")*mean)


def class_pairs(a,b,c,q,u):
    """Unordered Se-Se bond counts per Se. M has just one Ge neighbor."""
    assert q==a+b+c
    p={'AA':u,'AB':2*(a-u),'BB':b/2-a+u,'BM':b,'CM':2*c,
       'MM':(1-2*q-b-2*c)/2}
    assert min(p.values())>=0 and sum(p.values())==F(1,2)
    return p


def ratio(a,b,u):
    assert a>u>=max(0,a-b/2)
    return u*(b/2-a+u)/(a-u)**2


def side(z,a=AA,b=BB,phi=PHI):
    """Only a sign in the specified compensated network class at x=.2."""
    assert a>0 and b>0 and min(z,phi)>=0
    if phi<max(0,a-b/2):return 1
    if phi>=a:return -1
    return int(z>ratio(a,b,phi))-int(z<ratio(a,b,phi))


def ratio_box(eps):
    assert 0<=eps<1
    return ((1+eps)/(1-eps))**2


def calibration():
    cases=[PHI+F(d,300)for d in [-1,0,1]]
    r=[ratio(AA,BB,u)for u in cases]
    s,t,v=r
    k=ratio_box(F(".0691"))
    assert s*k<v/k
    k=ratio_box(F(".0692"))
    assert s*k>v/k
    k=ratio_box(F(".0337"))
    assert s*k*k<t and v>t*k*k
    k=ratio_box(F(".0338"))
    assert not (s*k*k<t and v>t*k*k)
    return r


def report():
    print("short detector",*map(float,probe()))
    print("geometric checks",*map(float,short_bounds()))
    for tau,M in [(1,10**6),(2,2*10**6),(3,5*10**6)]:
        w=max_weight(tau,M)
        n=w/F(".5866")
        print("weighted/number/angular average",tau,M,float(w),float(n),
              float((n+F("1.6")*PHI)/4),float((w+F("1.6")*PHI)/4))
    print("angle floor",26*sqrt(float(PHI))/(sqrt(1.5)+sqrt(float(Q))))
    print("angle ring cap",*((s*(sqrt(1.5)+sqrt(float(Q)))/26)**2 for s in (3.,4.)))
    r=calibration()
    for d,z in zip([-1,0,1],r):
        u=PHI+F(d,300)
        print(d,float(u),float(u/AA),float(z),side(z),
              {k:float(v)for k,v in class_pairs(AA,BB,CC,Q,u).items()})
    print("eta",tanh(log(float(r[2]/r[0]))/8),
          tanh(min(log(float(r[2]/r[1])),log(float(r[1]/r[0])))/8))


if __name__=='__main__':
    report()
