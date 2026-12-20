"""Signed Ge-Ge contrast for four explicitly decorated GeSe4 templates.

All checks are rational or integer. Only the final summaries use floats.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import isqrt, factorial
from csv import DictReader
from hashlib import sha256
from pathlib import Path
import json

if __package__:
    from . import chemical_mixed_geometry as ref
else:
    import chemical_mixed_geometry as ref

DATA = Path(__file__).with_name("data")
COUNTS = {"balanced":dict(D=194,R=194,T=265),
          "scan":dict(D=250,R=373,T=127,U=250)}
COUNTS.update({"common_"+case:w for case,w in COUNTS.items()})
SLOTS = dict(D=("DA0","DA1"),R=("RA",),T=("TA",),U=("UA",))
DIRECT = dict(DA0=(3,),DA1=(1,2),RA=(1,2,3),TA=(2,3),UA=(2,3))
CENTRES = (F(17,5),F(17,4))
RATE = F(2,3)
U = ref.UNIT
C = 10**9
PI = F("3.141592653589793")
ERR = F("1e-15")


def geom(case):
    weights = COUNTS[case]
    name="common" if case.startswith("common_") else "geometry"
    spec = json.loads((DATA/f"chemical_decorated_{name}.json").read_text())
    assert spec['unit']=="1e-8 angstrom"
    row=spec[case]
    T=tuple(map(tuple,row['T']))
    P={s:tuple(row['positions'][s]) for m in weights for s in SLOTS[m]+("B",)}
    g=2*sum(weights.values())+weights['D']
    return T,P,weights,g


def norm(a,b):
    d=ref.sub(a,b)
    return ref.dot(d,d)


def direct(case):
    T,P,weights,g=geom(case)
    for m,count in weights.items():
        for s in SLOTS[m]:
            for d in DIRECT[s]:
                sq=norm(P[s],ref.sub(P["B"],T[d-1]))
                assert (F("3.21")*U)**2<sq<(F("4.36")*U)**2
                yield s,d,F(count*2,g),isqrt(sq)


def site_cap(case):
    """No Ge pair at <4.56 A except distinct one-Se and two-Se bridges.

    For nonbridges also bound the total inverse-square relocation weights
    on every center in any admissible environment.
    """
    T,P,weights,g=geom(case)
    for i in range(3):
        c=ref.cross(T[i-2],T[i-1])
        dots=[ref.dot(c,x) for x in P.values()]
        gap=3*ref.det3(*T)-max(dots)+min(dots)
        assert gap>0 and gap**2>(10*U)**2*ref.dot(c,c)
    m=F("1.001")
    d=F("1.375")
    umax=(1+F("3.90")/d)**3-1
    scale=m/(10-F("3.5"))**2
    out={}
    for a in P:
        cap=scale*umax
        for z in product(range(-2,3),repeat=3):
            inc={}
            v=ref.move(T,z)
            for b in P:
                inc[b]=F(0)
                if z==ref.ZERO and (a==b or (a!="B" and b!="B")):
                    continue
                if a=="B" and b!="B" and any(z==ref.shift(i) for i in DIRECT[b]):
                    continue
                if b=="B" and a!="B" and any(z==ref.mul(-1,ref.shift(i)) for i in DIRECT[a]):
                    continue
                sq=norm(P[a],ref.add(P[b],v))
                assert sq>(F("4.56")*U)**2
                r=F(isqrt(sq),U)
                inc[b]=max(F(0),m/(r-F("3.5"))**2-scale)
            cap+=max(sum(inc[b] for b in SLOTS[k]+("B",)) for k in weights)
        out[a]=cap
    assert max(out.values())<4
    return out


def positive(case, delta=F(0)):
    """Lower bound on I(4.25) using selected known pairs."""
    assert delta>=0
    T,P,weights,g=geom(case)
    pairs=[]
    for m,count in weights.items():
        for s in SLOTS[m]:
            for v in (ref.ZERO,)+T:
                q=isqrt(norm(P[s], ref.sub(P['B'],v)))
                pairs.append((q,F(2*count,g)))
    pairs.append((isqrt(norm(P["DA0"],P["DA1"])),F(2*weights['D'],g)))
    result=F(0)
    for q,w in pairs:
        t=3*(abs(F(q,U)-CENTRES[1])+delta+F(1,U))
        if t<F("3.14"):
            s=sum((-t*t)**m/factorial(2*m+1) for m in range(12))
            result+=w*max(F(0),s)**4
    return result


def weight(k,r,A=F(3)):
    """a_n(r) in the sine reconstruction and its absolute arithmetic error."""
    if k>=4*A:
        return F(0),F(0)
    j=round(k*r/(2*PI))
    y=k*r-2*j*PI
    assert abs(y)<=PI and 0<=j<=10
    sn=sum((-1)**m*y**(2*m+1)/factorial(2*m+1) for m in range(15))
    cs=sum((-1)**m*y**(2*m)/factorial(2*m) for m in range(16))
    t=k/(2*A)
    if t<1:
        b,d=F(2,3)-t*t+t**3/2,-2*t+3*t*t/2
    else:
        b,d=(2-t)**3/6,-(2-t)**2/2
    factor=-k/(50*A)
    return (factor*(-r*b*sn+d*cs/(2*A)),
            abs(factor)*(r*abs(b)+abs(d)/(2*A))*(2*j+1)*ERR)


@lru_cache(None)
def neutron(count=False):
    """Lower contrast, upper observed and low-k coefficients, all before alias."""
    ref.neutron()  # same data, Machin and trig remainder checks
    path=DATA/"bath_00638.csv"
    assert sha256(path.read_bytes()).hexdigest()==(
        "a0402d8f4b44377139647ced1ad8a865ca9e4bc3090e73d679d54398cbadbd0e")
    with path.open() as fp:
        rows=[tuple(F(d[k]) for k in ("r_A_or_q_invA","value","reported_error"))
              for d in DictReader(fp) if d['series']=="S4_GeGe"]
    assert len(rows)==464
    assert all(k==F(n,20) and s>=0 for n,(k,v,s) in enumerate(rows,7))
    if count:
        c,b,A,B,rate=F(7,2),F(33,8),F(4),F(7,2),F(2,5)
    else:
        c,b=CENTRES
        A=B=F(3)
        rate=RATE
    base=lambda r,a: (2*r*r/3+1/(2*a*a))/a
    diff=base(c,A)-rate*base(b,B)
    assert (diff>0)==count
    baseline=4*(PI if count else PI+ERR)**2*diff/5
    total=absolute=missing=F(0)
    for n in range(1,int(80*A)+1):
        k=F(n,20)
        u,e=weight(k,c,A)
        v,h=weight(k,b,B)
        w,err=u-rate*v,e+rate*h
        if n<7:
            missing+=abs(w)+err
        else:
            _,obs,s=rows[n-7]
            total+=w*(obs-1)-err*abs(obs-1)
            absolute+=(abs(w)+err)*s
    nominal=total+F(".03359")*baseline
    lo=total+F(".03356" if count else ".03362")*baseline
    assert F("3.9009")+F("3.3e-7")<F("3.901")
    if count:
        assert lo>F("1.71240")
        assert absolute<F(".49375") and missing<F(".003249")
        L=40*PI
        assert rate/B**4<=1/A**4
        assert 40*L/(A**4*(L-2*b)**4)<F("1.04e-7")
        for r,m,a,l in [(F("3.9"),c,A,F(1)),(F(5),b,B,rate)]:
            assert l*r*(1+(a*m)**(-4))<F("3.9009")
            assert l*2*r/(a*(r-m))**4<F("3.9009")
        return nominal,lo,absolute,missing
    assert lo>F("1.53061")
    assert absolute<F(".43399") and missing<F(".000401")
    # Alias for the signed contrast, using |a-b|<=max(a,b) for a,b>=0.
    r=F("3.9")
    assert r*(1+(3*c)**(-4))<F("3.9009")
    assert 2*r/(3*(r-c))**4<F("3.9009")
    assert RATE*F("5.001")<F("3.9009")
    return nominal,lo,absolute,missing


def lower(H=5,B0=10**6,B1=F(1,2),scale=1,count=False):
    """Lower bound implied by simultaneous pointwise error assumptions."""
    assert min(H,B0,B1,scale)>=0
    if count:
        data=F("1.71240")-F(".49375")*scale-F(".003249")*H
        alias_factor=F("1.04e-7")
    else:
        data=F("1.53061")-F(".43399")*scale-F(".000401")*H
        alias_factor=F("3.3e-7")
    alias=4*F("3.142")*F(".03362")*F(".2005")*(alias_factor*B0+F("3.901")*B1)
    return F(1995 if data>=0 else 2005,2000)*data-alias


# For s=(2j+1)/2000, bound sinc(A(s-c)) at the middle of each cell.
D=4000
DEN=factorial(121)*D**120
P=tuple((-1)**i*(factorial(121)//factorial(2*i+1))*D**(120-2*i)
        for i in range(60,-1,-1))


def sincabs(u):
    assert abs(u)<29*D
    v=P[0]
    z=u*u
    for a in P[1:]:
        v=v*z+a
    return abs(v)*C//DEN


@lru_cache(None)
def grid(count=False):
    """Outward integer enclosures stored at 1e−9 for [j/1000,(j+1)/1000]."""
    assert 29**122*C<factorial(123)
    out={}
    if count:
        c,b0,A,B,w=3500,4125,8,7,5
    else:
        c,b0,A,B,w=3400,4250,6,6,3
    for j in range(2750,10500):
        a=min(C,sincabs(A*(2*j+1-2*c))+A*C//8000+2)
        b=max(0,sincabs(B*(2*j+1-2*b0))-B*C//8000-2)
        # Upper bound for positive reflected sinc, discard negative reflection.
        h=(A*(j+c))**4
        out[j]=((a**4+C**3-1)//C**3
                +(C*2000**4+h-1)//h
                -2*b**4//(w*C**3))
        if not count and 3500<=j<3900:
            assert out[j]*1060**2*1000<=1001*C*(4560-j-1)**2
    return out


@lru_cache(None)
def far(count=False):
    """Packing bound for all actual Ge neighbors with s>=3.90 or 3.865."""
    g=grid(count)
    d=F("1.375")
    V=lambda s:(1+s/d)**3-1
    limits=[3865 if count else 3900,5300,6400,7500,8500,9500,10500]
    peaks=[]
    shallow=old=F(0)
    for a,b in zip(limits,limits[1:]):
        m=F(max(g[j] for j in range(a,10500)),C)
        assert m>0 and (not peaks or m<=peaks[-1])
        peaks.append(m)
        top=V(F(b,1000))
        shallow+=m*(top-old)
        old=top
    R=F("10.5")
    deep=F(0)
    A=4 if count else 3
    c0=F("3.5") if count else CENTRES[0]
    for c in (c0,-c0):
        h=R-c
        deep+=(V(R)/h**4+3/d**3*(1/h+(c+d)/h**2+(c+d)**2/(3*h**3)))/A**4
    assert shallow+deep<F(".012" if count else ".068")
    if count:
        assert max(g[j] for j in range(2750,3865))<=995*C//1000
    return tuple(peaks),shallow,deep


@lru_cache(None)
def slot_bound(q,delta=None):
    """For RMS, subtract a quadratic. For a max-shift budget, omit it."""
    assert U%1000==0 and 321*U<100*q<436*U
    assert delta is None or 0<=delta<=1
    assert F("1.001")-F(7,2)*(F("5.5")-F("4.36"))**2 < -1
    m=-C
    tolerance=0 if delta is None else delta*U
    width=U//1000
    g=grid()
    for j in range(2750,5500):
        v=max(0,q-(j+1)*width,j*width-q-1)
        if delta is None:
            m=max(m,g[j]-7*C*v**2//(2*U**2))
        elif v<=tolerance:
            m=max(m,g[j])
    assert m>-C
    return F(m,C)


def bounds(case,delta=None):
    far()
    _,_,counts,g=geom(case)
    e=F(2*counts["D"],g)
    z=F(0)
    k=F(".068")+F("1.001")*e
    for a,d,w,q in direct(case):
        k+=w*slot_bound(q,delta)
        z+=w
    return e,z,k


def count_lower(**kwargs):
    """Lower bound for actual Ge count within 3.865 A per Ge."""
    far(True)
    return (lower(count=True,**kwargs)-F(".012"))/F(".995")


def nominal(case):
    """Count even every edge-sharing Ge pair, using the most favorable slot."""
    e,_,_=bounds(case)
    for _,_,w,q in direct(case):
        assert abs(q-3865*(U//1000))>1
        if q<3865*(U//1000):
            e+=w
    return e


def shrink_cap(case,delta):
    """All longer distances may move arbitrarily. Count bridges shortened >delta."""
    assert 0<=delta<=1
    far(True)
    g=grid(True)
    _,_,counts,n=geom(case)
    cap=F(".012")+F(".995")*F(2*counts["D"],n)
    for _,_,w,q in direct(case):
        lo=max(2750,(q-delta*U)//(U//1000))
        # >=3.865 is already covered by far(True).
        cap+=w*F(max([0]+[g[j] for j in range(lo,3865)]),C)
    return cap


def report():
    from math import sqrt
    print("4.25 bound",float(ref.upper()),"data",*(float(x) for x in neutron()))
    print("contrast bounds",*(float(lower(scale=x))for x in (1,F(3,2),2,3)))
    peaks,shallow,deep=far()
    print("packing",*(float(m) for m in peaks),float(shallow),float(deep))
    print("count data",*(float(t) for t in neutron(True)))
    peaks,shallow,deep=far(True)
    print("count bound",float(lower(count=True)),float(count_lower()))
    print("packing",*(float(m) for m in peaks),float(shallow),float(deep))
    for case in COUNTS:
        print(case,"weighted degree",float(max(site_cap(case).values())))
        print("4.25",float(positive(case)),float(positive(case,F("0.12"))))
        e,z,k=bounds(case)
        print("e,z,k",float(e),float(z),float(k))
        for tau in (1,F(3,2),2,F(5,2)):
            gap=lower(scale=tau)-k
            print("tau",float(tau),"sigma_C",sqrt(max(0,gap/(F(7,2)*z))),
                  "new contacts",*(float(max(0,(gap-F(7,2)*z*r**2)/F("1.001")))
                                    for r in (0,F(".1"),F(".2"),F(".3"))),
                  "sigma_G",sqrt(max(0,gap/58)))
        print("nominal",float(nominal(case)))
        print("shortened",*(float((lower(count=True)-shrink_cap(case,F(i,100)))/F(".995")/z)
                            for i in (0,10,20,25)))
        for d in (0,10,20,25,30,31,32,33,34,35,40):
            print("delta",d/100,float(bounds(case,F(d,100))[2]))


if __name__=="__main__":
    report()
