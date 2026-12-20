"""GeSe4 first-neighbor certificates from number-number neutron scattering.

Inequality checks use integers or fractions. Floats are used for display.
The illustrative interpolant is not asserted to describe a real material.
"""
from fractions import Fraction as F
from functools import lru_cache
from csv import DictReader
from hashlib import sha256
from math import comb, factorial, sqrt
from pathlib import Path

DATA = Path(__file__).with_name('data')/'gese_range_bt.csv'
PI=F('3.141592653589793')
EPS=F('1e-15')
A=F(47,8)
C=F('2.36')
STEP=F(1,20)
RHO=F('.03359')
RMAX=F('.12')
RATES={-1:F('1.7'),1:F('.25'),0:F(0)}
BONDS=((F('2.37'),F('1.6')),(F('2.35'),F('.8')))
VOLUME = 360*20**4


@lru_cache(None)
def read():
    assert sha256(DATA.read_bytes()).hexdigest()==(
        '2b8ddef95e023bcfab9b4fcd1972e027b0d24c726ac660daec85227a9601fab1')
    with DATA.open() as f:
        rows=[{k:F(v) for k,v in d.items()} for d in DictReader(f)]
    assert len(rows)==464
    residual=[]
    for n,d in enumerate(rows,7):
        assert d['k']==n*STEP
        residual.append(d['NN']-((d['GGplus3']-3)+8*d['GS']+16*(d['SSminus25']+F(5,2)))/25)
    assert max(map(abs,residual))<=F('8.4e-8')
    return tuple(rows)


def mach():
    def atan_inv(x,n):
        return sum(F((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(n))
    assert PI<16*atan_inv(5,16)-4*atan_inv(239,17)
    assert PI+EPS>16*atan_inv(5,17)-4*atan_inv(239,16)
    assert F('3.142')**31/factorial(31)<EPS


@lru_cache(None)
def aperture(c):
    """Fourier coefficients for positions c rounded within 1e-15 A."""
    mach()
    assert 0<c<=8
    base=4*PI**2*RHO/A*(2*c*c/3+1/(2*A*A))
    assert 4*(PI+EPS)**2*RHO/A*(2*(c+EPS)**2/3+1/(2*A*A))-base<F('1e-13')
    co=[]
    for n in range(1,471):
        k=n*STEP
        j=round(k*c/(2*PI))
        y=k*c-2*j*PI
        assert abs(y)<=PI and 0<=j<=30
        sn=sum((-1)**m*y**(2*m+1)/factorial(2*m+1) for m in range(15))
        cs=sum((-1)**m*y**(2*m)/factorial(2*m) for m in range(16))
        t=k/(2*A)
        if t<1:
            b,d=F(2,3)-t*t+t**3/2,-2*t+3*t*t/2
        else:
            b,d=(2-t)**3/6,-(2-t)**2/2
        factor=-k/(10*A)
        w=factor*(-c*b*sn+d*cs/(2*A))
        error=abs(factor)*EPS*(abs(b)+(c*abs(b)+abs(d)/(2*A))*(2*j+k+1))
        co.append((w,error))
    return base,tuple(co)


@lru_cache(None)
def feature(sign):
    b,w=aperture(C)
    rate=RATES[sign]
    v,t=aperture(C+sign*PI/A)
    base=b-rate*v
    weights=tuple((x-rate*y,g+rate*h)for (x,g),(y,h) in zip(w,t))
    for x,g in weights[:6]:
        assert (-1 if sign<0 else 1)*x>g
    return base,weights


def data(b,w,name='NN'):
    """Nominal central estimate, absolute measurement and missing bounds."""
    frac=F(1 if name=='NN' else '0.8')
    y=F('1.5') if name=='SS' else F(-1)
    total,sigma,missing,error=b,F(0),F(0),F('6e-13')
    for n,(z,e) in enumerate(w,1):
        if n<7:
            missing+=abs(z)+e
        else:
            row=read()[n-7]
            obs=row['SSminus25' if name=='SS' else name]+y
            total+=z*obs
            error+=e*abs(obs)
            sigma+=(abs(z)+e)*row['d'+name]
    assert error<F('1e-11')
    return tuple(frac*u for u in (total,sigma,missing,abs(b)*3/3359+F('1e-11')))


@lru_cache(None)
def observed(sign):
    b,w=feature(sign)
    total,sigma,missing,density=data(b,w)
    if sign==-1:
        assert total<F('2.190647') and sigma<F('.013625')
        assert missing<F('.000597') and density<F('.000015')
    if sign==1:
        assert total>F('2.207409') and sigma<F('.009028')
        assert missing<F('.008641') and density<F('.000470')
    return total,sigma,missing,density


def limits(tau=1,M=10**6):
    assert min(tau,M)>=0
    upper=F('2.190647')+F('.013625')*tau+F('.000597')+F('.000015')+F(M,VOLUME)
    lower=F('2.207409')-F('.009028')*tau-F('.008641')-F('.000470')-F(M,VOLUME)
    return upper,lower


def packing(r,c):
    d=F('1.05')
    assert r>c
    V=(1+r/d)**3-1
    h=r-c
    return (V/h**4+3/d**3*(1/h+(c+d)/h**2+(c+d)**2/(3*h**3)))/A**4


def tail_checks():
    # All true distances >=2.10, nonbonded >=2.50.
    d=C-PI/A
    assert ((F('6.12')-d)/(F('6.12')-C))**4>F('1.7')
    assert F('1.7')*(packing(F('6.12'),d)+packing(F('2.50'),-d+EPS))<F('.0038')
    e=C+PI/A
    for r in (F('2.68'),F('4.17')):
        assert (abs(r-e)+EPS)**4<F('.25')*(r-C)**4
    assert packing(F('4.17'),C)+packing(F('2.50'),-C)<F('.015')
    # Universal quadratic lower bound for the bonded f_minus term.
    assert (C-F('2.10'))*A<F('1.53')
    assert F('1.7')/(A*(F('2.10')+d-EPS))**4<F('.0000061')
    assert F('1.7')/(PI-F('1.2'))**4 < F(1,5)-F(34,945)*F('1.2')**2
    # Subdivide the range where sinc^4(x+pi) is bounded by (pi-|x|)^-4.
    for i in range(120,153):
        assert (F('1.7')/(PI-F(i+1,100))**4 <
                F(i,100)**4*(F(1,5)-F(34,945)*F(i+1,100)**2))
    assert -F('1.7')/(PI+F('1.53'))**4>1-F(2,3)*F('1.53')**2


# A rational encloser for the central, unreflected component of f_plus.
def core_upper(s):
    """Upper bound at s plus or minus 0.0005 angstrom."""
    t=A*(s-C)
    assert abs(t)<4 and abs(t-PI)<4
    def tr(x):
        return abs(sum((-x*x)**i/factorial(2*i+1) for i in range(16)))
    rho=A/4000+F('2e-13')
    assert F(4)**32/factorial(33)+EPS<F('2e-13')
    return (tr(t)+rho)**4-F(1,4)*max(0,tr(t-PI)-rho)**4


@lru_cache(None)
def core_check():
    """For nominal r>=2.75, any relative isotropic displacement <=.24."""
    # At fixed radius t, the near integral from r-t to r+t attains its
    # maximum with r=2.75 when its left end is in the positive lobe.
    assert F('2.75')*2-F('2.68')>C
    # For 0<=t<=.07 the interval is contained in the negative lobe.
    center=F('2.75')
    pref=F(0)
    best=-10**10
    for j in range(240):
        val=F(0)
        h=F('0.0005')
        for x in [center-(2*j+1)*h,center+(2*j+1)*h]:
            u=core_upper(x)
            val+=max((x-h)*u,(x+h)*u)
        # Round up to 1e-8 before summing to keep denominators modest.
        inc=-(-val*10**8//1)
        pref+=inc
        if j>=69:
            best=max(best,pref)
    assert best<0
    return best


def c4(j):
    return F((-1)**j*(4**(2*j+4)-4*2**(2*j+4)),8*factorial(2*j+4))


def raw_moment(n,r,kind):
    """E[(distance-r)^n] as coefficient times R**(n+n%2)."""
    b=n+n%2
    if kind=='ball':
        a=F(9*2**(b+3),(b+3)*(b+4)*(b+6))
    elif kind=='shell':
        a=F(2**(b+1),b+2)
    else:
        raise ValueError(kind)
    return a/(b+1)/(r if n%2 else 1)


@lru_cache(None)
def polynomial(r,sign,kind):
    """Unreflected sinc^4 expectation to 1e-13 in the full R range."""
    center=A*(r-C)-sign*PI
    assert abs(center)+2*A*RMAX<F('4.63')
    assert F(32)*(4*F('4.63'))**66/factorial(70)<F('2e-15')
    out=[F(0)]*33
    for i in range(33):
        for n in range(2*i+1):
            out[(n+1)//2]+=c4(i)*comb(2*i,n)*center**(2*i-n)*A**n*raw_moment(n,r,kind)
    return tuple(out)


@lru_cache(None)
def bond_poly(sign,kind):
    p=[F(0)]*33
    for r,w in BONDS:
        for s,h in [(0,F(1)),(sign,-RATES[sign])]:
            for i,v in enumerate(polynomial(r,s,kind)):
                p[i]+=h*w*v
    # Round each coefficient to 14 decimals at R=RMAX, then check monotonicity.
    q=tuple(F(round(c*RMAX**(2*i)*10**14),10**14) for i,c in enumerate(p))
    assert q[1]+sum(i*max(0,q[i]) for i in range(2,len(q)))<0
    return q


def bond(sign,kind,R):
    assert 0<=R<=RMAX
    v=F(0)
    for a in reversed(bond_poly(sign,kind)):
        v=v*(R/RMAX)**2+a
    return v


def bond_check():
    assert F('2.35')-F('1e-6')-2*RMAX>F('2.10')
    # 2.4 times both bounds, for the dropped reflected term and bond tolerance.
    min_mirror=A*(F('2.35')-F('1e-6')-2*RMAX+C)-PI-EPS
    err=F('2.4')*F('2.7')*(min_mirror**-4+F('1e-12')+4*A*F('1e-6'))
    assert err<F('.0002')
    assert F('2.4')*(A*(F('2.35')-2*RMAX+C))**-4+F('1e-10')<F('.000006')


def bracket(sign,kind,threshold):
    def u(i):
        return bond(sign,kind,F(i,100000))
    lo,hi=0,12000
    if u(lo)<=threshold:
        return lo,lo
    if u(hi)>=threshold:
        return hi,hi
    while hi-lo>1:
        m=(lo+hi)//2
        if u(m)>threshold:
            lo=m
        else:
            hi=m
    return lo,hi


def interval(kind,tau=1,M=10**6):
    upper,lower=limits(tau,M)
    a=bracket(-1,kind,upper+F('.0038')+F('.0002'))[0]
    b=bracket(1,kind,lower-F('.015')-F('.0002'))[1]
    return a,b


def rms2(tau=1,M=10**6):
    upper=limits(tau,M)[0]
    return (1-F('.0000061')-(upper+F('.0038'))/F('2.4'))/(F(2,3)*A*A)


@lru_cache(None)
def example_cubic():
    """One natural interpolant of S_NN-1 with flat extrapolated low-k values.

    This is a scale diagnostic. It is not the spline used in the paper, or
    an upper bound on the variation in an actual glass.
    """
    obs=[d['NN']-1 for d in read()]
    y=[obs[0]]*7+obs
    aa=[F(0)]
    bb=[F(0)]
    # Solve m_{i-1}+4m_i+m_{i+1}=6*Delta² y_i/h² for second derivatives.
    for i in range(1,len(y)-1):
        den=4-aa[-1]
        aa.append(1/den)
        bb.append((6*(y[i+1]-2*y[i]+y[i-1])/STEP**2-bb[-1])/den)
    m=[F(0)]*len(y)
    for i in range(len(y)-2,0,-1):
        m[i]=bb[i]-aa[i]*m[i+1]
    out=[]
    for i in range(len(y)-1):
        a=y[i]
        b=(y[i+1]-a)/STEP-STEP*(2*m[i]+m[i+1])/6
        c=m[i]/2
        d=(m[i+1]-m[i])/(6*STEP)
        assert a+STEP*(b+STEP*(c+STEP*d))==y[i+1]
        if i:
            _,v,w,z=out[-1]
            assert v+STEP*(2*w+3*z*STEP)==b and w+3*z*STEP==c
        out.append((a,b,c,d))
    return out


@lru_cache(None)
def envelope(n,c):
    """Moduli of derivatives 0..4 of -k W'/pi on [n*STEP,(n+1)*STEP]."""
    t=n*STEP/(2*A)
    if t<1:
        D=(F(2,3)-t*t+t**3/2,F(2,3),F(2),F(3))
    else:
        D=((2-t)**3/6,(2-t)**2/2,2-t,F(1))
    h=[sum(comb(j,i)*c**(j-i)*d/(2*A)**i for i,d in enumerate(D) if i<=j)
       for j in range(6)]
    return tuple(2/A*((n+1)*STEP*h[j+1]+j*h[j])for j in range(5))


def cubic_M(sign):
    """Rigorous upper bound for the example spline, not the unknown material."""
    return cubic_contrast(C,C+sign*PI/A,RATES[sign])


def cubic_contrast(center,secondary,rate):
    """Allow other signed centers at the same bandwidth."""
    bound=F(0)
    c=secondary+EPS
    D=10**9
    prev=None
    for i,(a,b,p,d) in enumerate(example_cubic()):
        Q=tuple(x+rate*y for x,y in zip(envelope(i,center),envelope(i,c)))
        S=(abs(a)+STEP*(abs(b)+STEP*(abs(p)+STEP*abs(d))),
           abs(b)+STEP*(2*abs(p)+3*STEP*abs(d)),2*abs(p)+6*STEP*abs(d),6*abs(d))
        val=STEP*sum(comb(4,j)*Q[4-j]*S[j]for j in range(4))
        if prev is not None:
            val+=Q[0]*6*abs(d-prev)
        bound+=F(-(-val*D//1),D)
        prev=d
    return bound


def alias_M(sign):
    """Lower bound for TV if S_NN equalled each measured central ordinate."""
    w=feature(sign)[1][6:]
    g=[(p/STEP*(d['NN']-1),e/STEP*abs(d['NN']-1)) for (p,e),d in zip(w,read())]
    out=F(0)
    for piece in (g[:229],g[228:]):
        for _ in range(4):
            piece=[(b-a,u+v)for (a,u),(b,v)in zip(piece,piece[1:])]
        out+=sum(max(F(0),abs(v)-e)for v,e in piece)
    return out/STEP**3


def report():
    tail_checks()
    print('core',core_check())
    bond_check()
    for sign in (-1,1,0):
        print('detector',sign,*map(float,observed(sign)))
        print('TV diagnostics',float(alias_M(sign)),float(cubic_M(sign)))
    for tau,M in [(1,10**6),(2,2*10**6),(3,5*10**6)]:
        print(tau,M,*map(float,limits(tau,M)),sqrt(max(0,rms2(tau,M))),
              interval('ball',tau,M),interval('shell',tau,M))
    for kind in ['ball','shell']:
        for r in (0,60,70,80,90,94,95,100,110,120):
            print(kind,r,*(round(float(bond(s,kind,F(r,1000))),7)for s in (0,-1,1)))
        mid=observed(0)[0]
        print(kind,'root',bracket(0,kind,mid+F('1e-10')),
              bracket(0,kind,mid-F('.000006')))
    for name,c in [('SS','2.35'),('GS','2.37'),('NN','3.04'),('NN','3.8')]:
        b,w=aperture(F(c))
        print(name,c,*map(float,data(b,w,name)))


if __name__=='__main__':
    report()
