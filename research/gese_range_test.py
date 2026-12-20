"""Independent GeSe4 test on Bhatia-Thornton factors and two 380-atom pairs.

Python 3.9+, standard library. Uses the measured Fig9 G1.S0-2 and Fig6 G0.S0-2 data.
Philip Salmon and Anita Zeidler (2019), University of Bath, CC BY 4.0.
https://doi.org/10.15125/BATH-00664 . See GESE_RANGE_TEST.md for scope.
"""
import argparse
from collections import defaultdict
from cmath import exp
from csv import reader
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from math import comb, cos, factorial, isqrt, floor, fsum, pi, sin, sqrt
from pathlib import Path

if __package__:
    from . import periodic_geometry as pg, extract_bath, bath_diagnostics
else:
    import periodic_geometry as pg, extract_bath, bath_diagnostics

DATA=Path(__file__).parent/"data"/"gese_range_bt.csv"
ARCHIVE="https://researchdata.bath.ac.uk/664/9/Fig9_BT_partials_k-space_v2.agr"
RAW_SHA="7509267a5a66e0a0bb2ae6fec1d1a1d0447db46b17995fd5ceafda341ca1f9ef"
CSV_SHA="2b8ddef95e023bcfab9b4fcd1972e027b0d24c726ac660daec85227a9601fab1"
PAIR_SHA="159eb1277f71869704d22d1028474590fa7a4f3a66f1eb4a4d342bec9d842973"
MATCH_SHA="5064ba1718e6fe62efa7917b5cd859c8f5b56c8c0655fe6a96fe1fbe99f45a1b"
LABELS=("NN","CC","NC")
SELF=(1.,.16,0.)
RHO=.03359
X=.2
N=380
STEP=.05
FREQ=(1.,2.)
HELD=(3.25,4.50)
BAND=.60
# (centre, half-width), partitioning [4.25,11] angstrom.
SHELL=((5.375,1.125),(7.625,1.125),(9.875,1.125))


def original_fields(source,bt):
    """Extract original decimals with all vertical offsets intact."""
    raw=source if type(source)==bytes else Path(source).read_bytes()
    if sha256(raw).hexdigest()!=(RAW_SHA if bt else extract_bath.REVISED["7"][1]):
        raise ValueError("Bath source version mismatch")
    text=raw.decode("latin-1")
    groups=[]
    for i in range(3):
        header=f"@target G{int(bt)}.S{i}\n"
        section=text.split(header)[1].split("&")[0]
        rows=[l.split() for l in section.splitlines() if l.strip() and not l.startswith("@")]
        assert len(rows)==464
        groups.append(rows)
    out=[]
    for a,b,c in zip(*groups):
        assert a[0]==b[0]==c[0]
        out.append(a+b[1:]+c[1:])
    return out


def verify_archive(source,bt):
    rows=list(reader(DATA.read_text().splitlines()))[1:]
    expected=[r[:7] if bt else r[:1]+r[7:] for r in rows]
    assert original_fields(source,bt)==expected


@lru_cache(None)
def measurements():
    raw=DATA.read_bytes()
    if sha256(raw).hexdigest()!=CSV_SHA:
        raise ValueError("BT numerical excerpt mismatch")
    rows=[]
    table=reader(raw.decode("ascii").splitlines())
    next(table)
    for i,l in enumerate(table,7):
        k,n,en,c,ec,d,ed=map(float,l[:7])
        assert abs(k-STEP*i)<1.e-12 and min(en,ec,ed)>0
        rows.append((k,(n,c,d+.2),(en,ec,ed)))
    assert len(rows)==464
    return rows


def from_fz(a,b,c,x=X):
    y=1-x
    return (x*x*a+2*x*y*b+y*y*c,x*y*(1+x*y*(a+c-2*b)),
            x*y*(x*(a-b)+y*(b-c)))


@lru_cache(None)
def raw_fz():
    out=[]
    for l in list(reader(DATA.read_text().splitlines()))[1:]:
        k=float(l[0])
        a,ea,b,eb,c,ec=map(float,l[7:])
        out.append((k,(a-3,b,c+2.5),(ea,eb,ec)))
    return out


def validate_fz():
    residuals=[]
    for (k,y,e),(p,fz,_) in zip(measurements(),raw_fz()):
        assert k==p
        residuals.append(tuple(abs(a-b) for a,b in zip(y,from_fz(*fz))))
    maximum=tuple(map(max,zip(*residuals)))
    assert max(maximum)<9.e-8
    return maximum


def split(v):
    n,c,b=v
    return (.04*n+.4*b+c,.16*n+.6*b-c,.64*n-1.6*b+c)


def split_measured(q,h):
    rows=[]
    for i,(factor,self_term) in enumerate(((.04,.2),(.16,0.),(.64,.8))):
        v=self_term+factor*fsum(band_weight(k,q,h)*(f[i]-1) for k,f,e in raw_fz())
        err=factor*fsum(band_weight(k,q,h)*e[i] for k,f,e in raw_fz())
        rows.append((v,err))
    return tuple(rows)


def taper(x,h,m):
    return cos(.5*pi*x/h)**(2*m) if abs(x)<h else 0.


def sinc(x):
    return sin(x)/x if abs(x)>1.e-9 else 1.


def dsinc(x):
    return (x*cos(x)-sin(x))/(x*x) if abs(x)>1.e-4 else -x/3+x**3/30


@lru_cache(None)
def expansion(h,m):
    return tuple((j*pi/h,comb(2*m,j+m)/4**m) for j in range(-m,m+1))


def cosine_pair(v,h,m):
    """Cosine transform of cos^(2m) on [-h,h] and its derivative."""
    a=b=0.
    for t,weight in expansion(h,m):
        q=h*(v+t)
        a+=weight*sinc(q)
        b+=weight*dsinc(q)
    return 2*h*a,2*h*h*b


def second(center,h,m):
    """Integral r^2 taper(r-center) dr."""
    return fsum(weight*(2*h*(center**2+h*h/3) if not j
                         else 4*h**3*(-1.)**j/(j*pi)**2)
                for j,(_,weight) in zip(range(-m,m+1),expansion(h,m)))


def sine_moment(v,center,h,m):
    """Integral r taper(r-center) sin(v*r) dr."""
    a,b=cosine_pair(v,h,m)
    return center*sin(center*v)*a-cos(center*v)*b


def shell_weight(k,center,h):
    return 2*STEP*k/pi*sine_moment(k,center,h,3)


def band_weight(k,q,h):
    return STEP*k*k*taper(k-q,h,2)/second(q,h,2)


def band_pair(r,q,h):
    if r==0:
        return 1.
    return sine_moment(r,q,h,2)/(r*second(q,h,2))


def estimate(kind,c,h):
    """(integral, diagonal error estimate, simultaneous envelope, missing low)."""
    assert kind in ("band","shell")
    is_band=kind=="band"
    w=band_weight if is_band else shell_weight
    weights=[w(k,c,h) for k,v,e in measurements()]
    low=fsum(abs(w(i*STEP,c,h)) for i in range(1,7))
    baseline=SELF if is_band else (4*pi*RHO*second(c,h,3),0.,0.)
    table=[]
    for i in range(3):
        z=baseline[i]+fsum(a*(v[i]-SELF[i]) for a,(k,v,e) in zip(weights,measurements()))
        errors=[a*e[i] for a,(k,v,e) in zip(weights,measurements())]
        table.append((z,sqrt(fsum(t*t for t in errors)),fsum(map(abs,errors)),low))
    return tuple(table)


def products(ge_i,ge_j):
    x,y=ge_i-X,ge_j-X
    return (2.,2*x*y,x+y)


def nodes(code,source):
    side,pos=pg.coordinates(code,source)
    ge,edges=pg.c.atom_graph(*pg.getrules(code))
    assert ge==set(range(76))
    pg.check_geometry((side,pos),ge,edges)
    return side,pos,ge


def near(code,source):
    """No periodic image ambiguity for r strictly less than half a side."""
    side,pos,ge=nodes(code,source)
    out=[]
    for i,j in combinations(range(N),2):
        d2,g=pg.nearest(pos[i],pos[j],side)
        if 4*d2<side*side:
            out.append((sqrt(d2)/pg.U,products(i in ge,j in ge)))
    return out


def sum_pairs(pairs,w):
    weighted=[(w(r),v) for r,v in pairs]
    return tuple(fsum(a*v[i] for a,v in weighted)/N for i in range(3))


def shell_cell(pairs,c,h):
    return sum_pairs(pairs,lambda r:taper(r-c,h,3))


def baseline(q,h,r):
    """4*pi*rho integral_0^r s^2 band_pair(s) ds by spectral quadrature."""
    def evaluate(n):
        dx=2*h/n
        def f(k):
            return taper(k-q,h,2)*(sin(k*r)/k-r*cos(k*r))
        return 4*pi*RHO*dx/(3*second(q,h,2))*fsum(
                (4 if i%2 else 2)*f(q-h+dx*i) for i in range(1,n))
    a,b=evaluate(1024),evaluate(2048)
    assert abs(a-b)<2.e-9
    return b


def local_band(pairs,q,h,r):
    """All contributions up to radius r, including the analytic background."""
    p=sum_pairs(((d,v) for d,v in pairs if d<=r),lambda d:band_pair(d,q,h))
    return (SELF[0]+p[0]-baseline(q,h,r),SELF[1]+p[1],p[2])


def harmonics(code,source,limit=2.66):
    """Intensity per cubic reciprocal shell. Count +/- vectors equally."""
    side,pos,ge=nodes(code,source)
    dk=2*pi*pg.U/side
    upper=floor(limit/dk)
    phase=[{z:[exp(2j*pi*z*(p[a]%side)/side) for p in pos]
            for z in range(-upper,upper+1)} for a in range(3)]
    results=defaultdict(list)
    for l,m,n in product(range(-upper,upper+1),repeat=3):
        if (l,m,n)<=(0,0,0):
            continue
        t=l*l+m*m+n*n
        if dk*sqrt(t)>limit:
            continue
        term=[x*y*z for x,y,z in zip(phase[0][l],phase[1][m],phase[2][n])]
        a=sum(term[:76])
        b=sum(term[76:])
        u=a+b
        v=a-X*u
        results[t].append((abs(u)**2/N,abs(v)**2/N,(u*v.conjugate()).real/N))
    return dk,[(dk*sqrt(t),2*len(values),
                tuple(fsum(col)/len(values) for col in zip(*values)))
               for t,values in sorted(results.items())]


@lru_cache(None)
def required_count(dk,q,h):
    """Number of lattice vectors in the band. Reject an undersized spectrum."""
    limit=floor((q+h)/dk)
    return sum(abs(dk*sqrt(i*i+j*j+k*k)-q)<h
               for i,j,k in product(range(-limit,limit+1),repeat=3))


def check_support(spectrum,q,h):
    dk,shells=spectrum
    if sum(m for k,m,v in shells if abs(k-q)<h)!=required_count(dk,q,h):
        raise ValueError("Increase the limit passed to harmonics to at least q+h")


def reciprocal_cell(spectrum,q,h):
    check_support(spectrum,q,h)
    dk,shells=spectrum
    norm=dk**3/(4*pi*second(q,h,2))
    terms=[(norm*m*taper(k-q,h,2),v) for k,m,v in shells if abs(k-q)<h]
    return (tuple(fsum(w*v[i] for w,v in terms) for i in range(3)),
            fsum(w for w,v in terms),len(terms))

@lru_cache(None)
def experimental_g():
    data=bath_diagnostics.read_data()
    curves=[data["g4_"+name] for name in ("GeGe","GeSe","SeSe")]
    out=[]
    for row in zip(*curves):
        assert len(set(r for r,z,e in row))==1
        a,b,c=from_fz(*(z for r,z,e in row))
        out.append((row[0][0],(a,b-.16,c)))
    return out


def processed(w,start,stop,is_band=False,sub=6):
    """Translate the fitted FZ g(r) into BT. Integrate each linear segment."""
    assert sub%2==0
    weights=[]
    d=experimental_g()
    for (r,y),(s,z) in zip(d,d[1:]):
        a,b=max(start,r),min(stop,s)
        if b<=a:
            continue
        step=(b-a)/sub
        for j in range(sub+1):
            x=a+j*step
            u=(x-r)/(s-r)
            alpha=(1 if j in (0,sub) else 4 if j%2 else 2)
            weight=step/3*alpha*x*x*w(x)*4*pi*RHO
            weights.append((weight,tuple(l+(m-l)*u for l,m in zip(y,z))))
    def result(i):
        val=fsum(a*(v[i]-(is_band and i==0)) for a,v in weights)
        return val+(SELF[i] if is_band else 0.)
    return tuple(result(i) for i in range(3))


def alias_band(q,h):
    """Coefficients of B0 and B1 for the band alias bound, including density."""
    L=2*pi/STEP
    t=(2*pi/(h*L))**2
    assert t<.25
    a=1+2/(1-t)+2/(1-4*t)
    den=second(q,h,2)
    nearest=.75*h*q/den
    b=3*(pi/h)**4*(q+h+2*a/L)/(1-t)/(1-4*t)/den
    other=b*72/L**5
    return tuple(4*pi*.03362*z for z in (other,nearest+other))


def core_weight(k,d=.30):
    """Sine coefficient for p=(1-r/d)_+^3."""
    u=k*d
    a=6/(d*k**3)*(1+sinc(u)-4*(1-cos(u))/u**2)
    return 2*STEP*k/pi*a


def high_threshold(c,h,d=.30):
    """Amount of core required to prove nonnegative weights for k>=23.5."""
    limit=23.5
    a=pi/h
    d1,d2,d3=z=[1-(i*a/limit)**2 for i in (1,2,3)]
    assert d3>0
    alpha=1+2*fsum(1/u for u in z)
    bound=22.5*a**6/(d1*d2*d3)*(c+h+alpha/limit)
    y=limit*d
    assert 1-1/y-8/y**2>0
    return bound*d/(6*(1-1/y-8/y**2)*limit**4)


def dual(c,h,eta=.04,d=.30):
    """One-sided NN lower bound, before measured errors and aliasing."""
    assert eta>=high_threshold(c,h,d)
    w=lambda k:shell_weight(k,c,h)+eta*core_weight(k,d)
    assert min(w(STEP*i) for i in range(1,7))>=0
    baseline=4*pi*.03356*(second(c,h,3)+eta*d**3/60)-eta
    nom=baseline+fsum(w(k)*v[0] for k,v,e in measurements())
    error=fsum(abs(w(k))*e[0] for k,v,e in measurements())
    alias=4*pi*.03362*(c+h)
    return nom,error,alias


def lower(c,h,scale,tail):
    val,e,a=dual(c,h)
    return val-scale*e-a*tail


def fstring(v):
    return " ".join(f"{x:.8f}" for x in v)


def radial_probability(t,q,h):
    """Integral of k^2 B_q(k)/D from the left endpoint to t."""
    left=q-h
    if t<=left:
        return 0.
    if t>=q+h:
        return 1.
    def primitive(k,w):
        return ((k*k/w-2/w**3)*sin(w*(k-q))
                +2*k/w**2*cos(w*(k-q)))
    a=pi/h
    return ((t**3-left**3)/8
            +.5*(primitive(t,a)-primitive(left,a))
            +.125*(primitive(t,2*a)-primitive(left,2*a)))/second(q,h,2)


def cumulative_extreme(terms,base,sense):
    """Extremum over all prefixes, including the empty and full ranges."""
    op=min if sense<0 else max
    y=best=0.
    for prob,contribution in terms:
        best=op(best,y-prob*base)
        y+=contribution
        best=op(best,y-prob*base)
    return op(best,y-base)


def damping_bounds(spectrum,q,h,species=False):
    """NN after independent isotropic displacements.

    Modulus squared of each characteristic function is nonincreasing on
    this band. With species=False the law is common to all atoms.
    """
    check_support(spectrum,q,h)
    dk,shells=spectrum
    norm=dk**3/(4*pi*second(q,h,2))
    data=[(radial_probability(k,q,h),norm*m*taper(k-q,h,2),v)
          for k,m,v in shells if abs(k-q)<h]
    def bound(sense):
        if not species:
            return 1+cumulative_extreme([(p,w*v[0]) for p,w,v in data],1,sense)
        total=1.
        for index,fraction in ((0,X),(2,1-X)):
            terms=[]
            for prob,w,v in data:
                z=split(v)
                terms.append((prob,w*(z[index]+sense*abs(z[1]))))
            total+=cumulative_extreme(terms,fraction,sense)
        return total
    return bound(-1),bound(1)


def sensitivity(q,h):
    """NN halfwidth including a separate empirical processing allowance."""
    nominal,_,err,_=estimate("band",q,h)[0]
    c0,c1=alias_band(q,h)
    curve=processed(lambda r:band_pair(r,q,h),0,experimental_g()[-1][0],True)[0]
    raw=5*err+1000*c0+.02*c1
    return nominal,raw,abs(curve-nominal)


def ss_summary(source,code):
    """Unfitted checks on the shape of the 2.75--4.25 A Se-Se shell."""
    side,pos=pg.coordinates(code,source)
    ge,bonds=pg.c.atom_graph(*pg.getrules(code))
    adj=pg.c.adjacency(ge,bonds)
    points=[]
    short=common=double=0
    for i,j in combinations(range(76,N),2):
        d2,g=pg.nearest(pos[i],pos[j],side)
        if 2_750_000**2<d2<=4_250_000**2:
            points.append(sqrt(d2)/pg.U)
            if d2<=3_400_000**2:
                overlap=set(adj[i])&{(k,pg.c.add(g,s)) for k,s in adj[j]}
                count=sum(k in ge for k,_ in overlap)
                short+=1
                common+=count>=1
                double+=count==2
    avg=fsum(points)/len(points)
    rms=sqrt(fsum((r-avg)**2 for r in points)/len(points))
    return (len(points)/152,avg,rms,short/152),(short,common,double)


def ss_observed():
    g=bath_diagnostics.read_data()["g4_SeSe"]
    moments=[bath_diagnostics.moment(g,2.75,4.25,p) for p in (2,3,4)]
    avg=moments[1]/moments[0]
    return (bath_diagnostics.pairs(g,4,2.75,4.25,"Se"),avg,
            sqrt(moments[2]/moments[0]-avg**2),
            bath_diagnostics.pairs(g,4,2.75,3.4,"Se"))


def coordinate_budget(spectrum,q,h,delta=5.00001e-7):
    """NN upper error for componentwise coordinate shifts, with damping."""
    v,normal,_=reciprocal_cell(spectrum,q,h)
    gg,gs,ss=split(v)
    e=sqrt(3*N*normal)*delta*(q+h)
    return 2*e*(sqrt(gg)+sqrt(ss))+e*e


def separation(spectrum,q,h):
    """Distance of the NN observation interval from the displaced-cell set."""
    mid,budget,allowance=sensitivity(q,h)
    lo,hi=damping_bounds(spectrum,q,h,True)
    return max(lo-mid,mid-hi)-budget-allowance-coordinate_budget(spectrum,q,h)


def held_out(source):
    """Same diagnostics for reserved bands, intended for the third pair."""
    print("Reserved non-overlapping spectral bands",source,sha256(Path(source).read_bytes()).hexdigest())
    rmax=pg.coordinates(pg.DUO[0],source)[0]/(2*pg.U)
    print("processed Se-Se",ss_observed())
    for code in pg.DUO:
        print("Se-Se",code,ss_summary(source,code))
    for q in HELD:
        for r in (2.75,4.25,rmax,experimental_g()[-1][0]):
            v=processed(lambda x:band_pair(x,q,BAND),0,r,True)
            print("processed",q,r,fstring(v))
    for code in pg.DUO:
        pairs=near(code,source)
        spectrum=harmonics(code,source,limit=max(HELD)+BAND+.01)
        if Path(source).resolve()==pg.MATCH.resolve():
            fit=[]
            for q in FREQ:
                targets=[round(z[0],8) for z in estimate("band",q,BAND)]
                fit.extend(abs(x-y) for x,y in zip(reciprocal_cell(spectrum,q,BAND)[0],targets))
            print("max band target residual",code,max(fit))
            fit=[]
            for c,h in SHELL:
                targets=[round(z,8) for z in processed(lambda t:taper(t-c,h,3),c-h,c+h)]
                fit.extend(abs(x-y) for x,y in zip(shell_cell(pairs,c,h),targets))
            print("max shell target residual",code,max(fit))
        for q in HELD:
            v,n,count=reciprocal_cell(spectrum,q,BAND)
            obs=estimate("band",q,BAND)
            print("BT",q,fstring(z[0] for z in obs),"errors",fstring(z[2] for z in obs),
                  "alias",fstring(alias_band(q,BAND)))
            print("periodic",code,q,fstring(v),"normalization",n,"shells",count)
            print("split (GG,GS,SS)",fstring(split(v)),split_measured(q,BAND))
            print("nominal NN, error including alias, processing allowance",sensitivity(q,BAND))
            print("coord. allowance",coordinate_budget(spectrum,q,BAND),
                  "remaining gap",separation(spectrum,q,BAND))
            print("damping bounds",damping_bounds(spectrum,q,BAND),
                  damping_bounds(spectrum,q,BAND,True))
            for r in (2.75,4.25,rmax):
                print("local",code,q,r,fstring(local_band(pairs,q,BAND,r)))


def report():
    print("Fig6 to Fig9 maximum residual",validate_fz())
    print("Wavenumber band: NN CC NC, envelope and alias")
    L=pg.coordinates("000000",pg.PAIR)[0]/pg.U
    for q in FREQ:
        a=estimate("band",q,BAND)
        print("band",q,"BT",fstring(t[0] for t in a),"errors",fstring(t[2] for t in a),
              "alias",fstring(alias_band(q,BAND)))
        print("split (GG,GS,SS), estimate and error",split_measured(q,BAND))
        for r in (4.25,L/2,experimental_g()[-1][0]):
            z=processed(lambda x:band_pair(x,q,BAND),0,r,True)
            print("processed g",q,r,fstring(z))
    print("Radial windows, measurement and dual NN lower bound")
    for c,h in SHELL:
        rows=estimate("shell",c,h)
        g=processed(lambda x:taper(x-c,h,3),c-h,c+h)
        print("shell",c,"BT",fstring(t[0] for t in rows),"errors",
              fstring(t[2] for t in rows),"low",rows[0][3])
        print("processed g",c,fstring(g))
        print("dual required",high_threshold(c,h),"base, error, alias",
              fstring(dual(c,h)),"lower (5,.02)",lower(c,h,5,.02))
    print("Coordinate check")
    if sha256(pg.PAIR.read_bytes()).hexdigest()!=PAIR_SHA:
        raise ValueError("Refined coordinates changed")
    for source in [pg.COORDS,pg.PAIR]:
        for code in pg.DUO:
            pairs=near(code,source)
            spectrum=harmonics(code,source)
            print(source.name,code)
            for q in FREQ:
                v,normal,count=reciprocal_cell(spectrum,q,BAND)
                print("periodic",q,fstring(v),"normalization",normal,"shells",count)
                print("split (GG,GS,SS)",fstring(split(v)))
                if source==pg.PAIR:
                    for h in (.4,.5,.65):
                        print("NN sensitivity",q,h,estimate("band",q,h)[0][0],
                              reciprocal_cell(spectrum,q,h)[0][0])
                for r in (4.25,L/2):
                    print("local",r,q,fstring(local_band(pairs,q,BAND,r)))
            for c,h in SHELL:
                print("shell",c,fstring(shell_cell(pairs,c,h)))


# Directed integer intervals. Only these routines enter the strict middle
# shell exclusion. The two-band and component summaries are diagnostics.
SCALE=10**32


class Box:
    __slots__=("lo","hi")

    def __init__(self,a,b):
        assert a<=b
        self.lo=a
        self.hi=b

    def __add__(self,z):
        if type(z)==int:
            return Box(self.lo+z*SCALE,self.hi+z*SCALE)
        return Box(self.lo+z.lo,self.hi+z.hi)

    __radd__=__add__

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,z):
        return self+(-z)

    def __rsub__(self,z):
        return (-self)+z

    def __abs__(self):
        return Box(0 if self.lo<=0<=self.hi else min(abs(self.lo),abs(self.hi)),
                   max(abs(self.lo),abs(self.hi)))

    def __mul__(self,z):
        if type(z)==int:
            return Box(self.lo*z,self.hi*z) if z>=0 else -self*(-z)
        p=(self.lo*z.lo,self.lo*z.hi,self.hi*z.lo,self.hi*z.hi)
        return Box(min(p)//SCALE,-(-max(p)//SCALE))

    __rmul__=__mul__

    def __truediv__(self,z):
        if type(z)==int:
            assert z>0
            return Box(self.lo//z,-(-self.hi//z))
        if z.hi<0:
            return (-self)/(-z)
        assert z.lo>0
        return self*Box(SCALE**2//z.hi,-(-SCALE**2//z.lo))

    def __rtruediv__(self,z):
        return bx(z)/self

    def __pow__(self,n):
        assert type(n)==int and n>=0
        z=bx(1)
        for j in range(n):
            z=z*self
        return z

    def inside(self,a,b):
        return self.lo>bx(a).hi and self.hi<bx(b).lo

    def midpoint(self):
        return (self.lo+self.hi)/(2*SCALE)


def bx(x):
    a=Q(x)*SCALE
    return Box(a.numerator//a.denominator,-(-a.numerator//a.denominator))


def pi_bounds():
    def arc(x,n):
        return sum(Q((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(n))
    lo=16*arc(5,24)-4*arc(239,25)
    hi=16*arc(5,25)-4*arc(239,24)
    assert Q("3.142")**35/factorial(35)<Q("1e-21")
    return Box(bx(lo).lo,bx(hi).hi)


P=pi_bounds()


def trig(x,odd):
    """Degree 34 and explicit remainder after a whole number of turns."""
    turns=(x.lo+P.lo)//(2*P.lo)
    y=x-2*turns*P
    assert y.inside("-3.142","3.142")
    neg_square=-y*y
    term=total=y if odd else bx(1)
    for j in range(3 if odd else 2,35,2):
        term=term*neg_square/(j*(j-1))
        total=total+term
    e=SCALE//10**21
    return total+Box(-e,e)


def dual_weight_box(k,c,h):
    z=k*h
    s,a=trig(z,True),trig(z,False)
    C=deriv=bx(0)
    for j in range(-3,4):
        x=z+j*P
        factor=(-1 if j%2 else 1)*comb(6,3+j)
        C=C+factor*s/x
        deriv=deriv+factor*(x*a-s)/(x*x)
    moment=(h*2/64)*(c*trig(k*c,True)*C-h*trig(k*c,False)*deriv)
    u=k*bx(".30")
    core=6/(bx(".30")*k**3)*(1+trig(u,True)/u-4*(1-trig(u,False))/u**2)
    return (k/10)/P*(moment+core/25)


@lru_cache(None)
def dual_certificate():
    """No libm trig, floats or interpolated g(r) enter the inequality."""
    measurements()  # verify file SHA
    c,h=bx("7.625"),bx("1.125")
    K,d=bx("23.5"),bx(".30")
    a=P/h
    d1,d2,d3=z=[1-(j*a/K)**2 for j in (1,2,3)]
    assert d3.lo>0
    alpha=1+2*sum(1/v for v in z)
    suff=bx("22.5")*a**6/(d1*d2*d3)*(c+h+alpha/K)
    u=K*d
    threshold=suff*d/(6*(1-1/u-8/u**2)*K**4)
    assert threshold.inside(".02801",".02802")
    # For all six missing low samples k*(c+h) < pi, no negative lobe.
    assert (bx(".3")*(c+h)).hi<P.lo
    moment=h*(5*c**2/8+h**2*(bx(5)/24-245/(144*P**2)))
    nominal=4*P*bx(".03356")*(moment+d**3/1500)-bx(".04")
    error=bx(0)
    table=reader(DATA.read_text().splitlines())
    next(table)
    for n,row in enumerate(table,7):
        assert Q(row[0])==Q(n,20)
        k,v,e=map(bx,row[:3])
        w=dual_weight_box(k,c,h)
        nominal=nominal+w*v
        error=error+abs(w)*e
    alias=4*P*bx(".03362")*(c+h)
    assert nominal.inside("17.79273196","17.79273198")
    assert error.inside(".01599794",".01599796")
    assert alias.inside("3.69671","3.69672")
    assert (nominal-5*error-bx(".02")*alias).inside("17.63880","17.63881")
    return nominal,error,alias


@lru_cache(None)
def cell_certificate(code):
    if sha256(pg.PAIR.read_bytes()).hexdigest()!=PAIR_SHA:
        raise ValueError("Refined coordinates changed")
    side,pos=pg.coordinates(code,pg.PAIR)
    assert side>2*8_750_000 and SCALE%pg.U==0
    c,h=bx("7.625"),bx("1.125")
    out=bx(0)
    for i,j in combinations(range(N),2):
        d2,g=pg.nearest(pos[i],pos[j],side)
        assert d2>300_000**2
        if 6_500_000**2<=d2<=8_750_000**2:
            t=isqrt(d2*(SCALE//pg.U)**2)
            r=Box(t,t+1)
            out=out+trig(P*(r-c)/(2*h),False)**6
    out=2*out/N
    assert out.inside(*{"000000":("17.57954","17.57955"),
                        "000100":("17.42093","17.42094")}[code])
    return out


def certificates():
    x,e,a=dual_certificate()
    limit=x-5*e-bx(".02")*a
    print("Lower bound for middle NN shell under assumptions",limit.midpoint())
    for code in pg.DUO:
        w=cell_certificate(code)
        assert w.hi<limit.lo
        print("certified cell",code,w.midpoint(),"gap",(limit-w).midpoint())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bt",type=Path,help="original BATH-00664 Fig9 .agr")
    parser.add_argument("--fz",type=Path,help="original BATH-00664 Fig6 .agr")
    parser.add_argument("--only-bounds",action="store_true")
    parser.add_argument("--held-out",type=Path,help="atom pair for the reserved bands")
    args=parser.parse_args()
    if args.bt:
        verify_archive(args.bt,True)
        print("Fig9 original verified")
    if args.fz:
        verify_archive(args.fz,False)
        print("Fig6 original verified")
    certificates()
    if args.held_out:
        held_out(args.held_out)
    elif not args.only_bounds:
        report()
