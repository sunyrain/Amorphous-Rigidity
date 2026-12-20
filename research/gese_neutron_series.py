"""Signed neutron constraints for the 17-composition Bath 00426 series.

Standard library only. This reads the archived Origin columns, not pixels.
No interpolation across compositions, fitted atomic positions or force model.
See GESE_NEUTRON_SERIES.md for the distinct physical and error hypotheses.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import comb, factorial, isfinite, isnan, prod, sqrt
from operator import mul
from pathlib import Path
import re
import struct


DATA = Path(__file__).with_name('data') / 'gese_neutron_series'
SHA = {
    2:'fee1e343d5390c4000692898cdac50638ef55dc74ccd5154fae0623075ab2092',
    6:'012adcbcd440ef6ae8c8347096481d0c241db70799c547d82e832dab22de00f9',
    10:'d7def18a492784e4f401739fb8788b713f2d366cd291b15a002f1854b09f1067',
}
LABELS = ('B D F H J L N P R T V X Z1 AB1 AD1 AF1 AH1 AJ1 AL1').split()
INDICES = (0,1,2,3,5,8,10,11,13,14,15,17,4,6,7,8,9,12,0)
CENTRAL = (3,12,4,13,14,5,15,16,6)
HOLDOUT = (12,4,13,14,5,15,16)
PI = F('3.141592653589793238462643383279')
Z = 10**25              # internal fixed point for trigonometry
S = 10**12              # returned weights and measured ordinates
NUM = 1e-7              # round-off allowance per projection, not an error bar
RHO_ERR = .00025
SYSTEMATIC = .010
LAUE = F(1,4000)
KAPPA = 65.5
# q = m/20; box widths are listed in units of 1/20.
GAP = ((150,8),)
SMEAR = ((240,2),(120,6))
ARM = ((560,2),(20,4))
CORE = ((60,10),)
WINDOW = {
    'gap': (F('2.75'),F('3.35'),F('3.05'),GAP),
    'smear': (F('2.57'),F('3.175'),F('2.90'),SMEAR),
}


def read(figure):
    raw = next(DATA.glob('Figure%d_*.ogg' % figure)).read_bytes()
    assert sha256(raw).hexdigest() == SHA[figure]
    assert raw[:22] == b'CPYA 4.3171 273 W64 #\n'
    cols = {}
    for m in re.finditer(rb'Book\d+_[A-Z0-9]+\0', raw):
        name = m.group()[:-1].decode()
        start = m.start()+60
        n = int.from_bytes(raw[start:start+4], 'little')
        assert name not in cols and n % 10 == 0 and raw[start+4] == 10
        col = []
        for u,v,x in struct.iter_unpack('<BBd',raw[start+5:start+5+n]):
            assert u == v == 0 and isfinite(x)
            col.append(float('nan') if x == -1.23456789e-300 else x)
        cols[name] = tuple(col)
    return cols


@dataclass(frozen=True)
class Sample:
    label: str
    instrument: str
    x: float
    rho: float
    rho_bar: float
    cn: float
    first: int
    # Both arrays are scaled integers, indices 0 through 600 inclusive.
    # Missing low q is filled with the universal lower bound on S-1.
    signal: tuple
    bars: tuple

    @property
    def xlo(self):
        return max(0., self.x-.001)

    @property
    def weights(self):
        lower = (7.961/(7.961+(8.205-7.961)*(self.x+.001)))**2
        upper = (8.205/(7.961+(8.205-7.961)*self.xlo))**2
        return lower, upper


@lru_cache(None)
def samples():
    density, spec, count = map(read, (2,6,10))
    q = spec['Book21_A']
    assert len(q) == 595 and max(abs(z-m/20) for m,z in enumerate(q,6)) < 1e-12
    names = list(spec)
    assert len(names) == 39 and names[0] == 'Book21_A'
    output = []
    for j,(letter,i) in enumerate(zip(LABELS,INDICES)):
        key,ekey = names[1+2*j:3+2*j]
        assert key == 'Book21_'+letter
        y,e = spec[key],spec[ekey]
        x = count['Book1_A'][i]
        gem = j < 12
        cn = count['Book1_B' if gem else 'Book1_C'][i]
        assert isfinite(cn)
        r = i+int(i>0)
        assert abs(density['Book1_A'][r]-x) <= (.00301 if i==15 else .0001)
        scale = .602214076/(72.63*x+78.971*(1-x))
        rho = scale*density['Book1_B'][r]
        rho_bar = scale*density['Book1_C'][r]
        offset = .5*(i-int(i>16))
        assert abs(sum(y[400:595])/195-1-offset) < .002
        first = 10 if gem else 6
        assert len(y)==len(e)==(794 if gem else 793)
        assert all(isnan(v) for col in (y,e) for v in col[:first-6])
        values = [-(1+LAUE)*S]*first
        errors = [0]*first
        for m in range(first,601):
            s,bar = y[m-6]-offset-1,e[m-6]
            assert abs(s)<2 and 0<bar<.2
            values.append(round(s*S))
            errors.append(round(bar*S))
        output.append(Sample(letter,'GEM' if gem else 'SANDALS',x,rho,
                             rho_bar,cn,first,tuple(map(int,values)),tuple(errors)))
    assert len(set(z.x for z in output)) == 17
    assert set(HOLDOUT)=={j for j,z in enumerate(output) if .19<=z.x<=.24}
    return tuple(output)


@lru_cache(None)
def spline(boxes, j):
    """Exact values of Fourier derivative j divided by pi on q=m/20 >= 0."""
    n = sum(k for _,k in boxes)
    width = sum(w*k for w,k in boxes)
    assert width<=1200 and not width%2 and j<n-1
    p = n-1-j
    coefficient = F((-1)**j*2*20**(j+1),
                    factorial(p)*prod(w**k for w,k in boxes))
    terms = []
    for counts in product(*(range(k+1) for w,k in boxes)):
        knot = width//2-sum(i*w for i,(w,k) in zip(counts,boxes))
        c = prod((-1)**i*comb(k,i) for i,(w,k) in zip(counts,boxes))
        if knot>0:
            terms.append((c,knot))
    return tuple(coefficient*sum(c*(t-m)**p for c,t in terms if t>m)
                 for m in range(601))


def phase(g):
    """cos(g m/4000), sin(g m/4000), in units of 10^-25."""
    assert 0<=g<=1100
    t = F(g,4000)
    c = int(Z*sum((-1)**i*t**(2*i)/factorial(2*i) for i in range(11)))
    s = int(Z*sum((-1)**i*t**(2*i+1)/factorial(2*i+1) for i in range(11)))
    u,v = Z,0
    for _ in range(601):
        yield u,v
        u,v = (u*c-v*s)//Z,(u*s+v*c)//Z


@dataclass(frozen=True)
class Kernel:
    mass: float
    coeff: tuple

    def __post_init__(self):
        assert len(self.coeff)==601 and max(map(abs,self.coeff))<10*S

    def project(self, sample):
        nominal = self.mass*sample.rho+sum(map(mul,self.coeff,sample.signal))/S**2
        adversarial = sum(abs(a)*b for a,b in zip(self.coeff,sample.bars))/S**2
        return nominal,adversarial


@lru_cache(None)
def signed_kernel(name):
    if name == 'long':
        a,b,c,boxes = F('2.36'),F('2.36'),F('2.555'),GAP
    else:
        a,b,c,boxes = WINDOW[name]
    assert (c*200).denominator==1
    T = list(phase(int(c*200)))
    L = [spline(boxes,j) for j in range(7)]

    def D(j,m):
        co,si = T[m]
        trig = co,-si,-co,si
        return 2*sum(comb(j,k)*c**(j-k)*L[k][m]*trig[(j-k)%4]
                     for k in range(j+1))/Z

    def W(j,m):
        value = D(j+4,m)+(a*a+b*b)*D(j+2,m)+a*a*b*b*D(j,m)
        return value if name=='long' else -4*value/(b*b-a*a)**2

    mass = -2*PI**2*W(2,0)
    if name=='long':
        family = Chords()
        C = mass*family.ratio
        assert 0<C<150
        weights = tuple(int(-m*S*(W(1,m)-C*family.core[m])/400) for m in range(601))
        assert weights[0]==weights[-1]==0 and max(weights[1:10]) < -10**6
        return Kernel(float(-mass/20),weights)
    weights = tuple(int(-m*S*W(1,m)/400) for m in range(601))
    assert weights[0]==weights[-1]==0 and min(weights[1:10])>10**7
    return Kernel(float(mass),weights)


def gap_result(sample,name='gap',t=1.,extra=SYSTEMATIC):
    k = signed_kernel(name)
    nominal,cost = k.project(sample)
    used = abs(k.mass)*RHO_ERR + extra + NUM
    radius = (nominal-t*cost-used)
    # The reflected bump is positive but < 1e-8 inside either window.
    count = max(0.,radius)/((1+1e-8)*sample.weights[1])
    return nominal,cost,radius,count


class Chords:
    """A continuum of majorants with a low-q sign enforced by hard core."""

    def __init__(self):
        self.u,self.du = spline(ARM,0),spline(ARM,1)
        self.core = tuple(x+y/F('1.9')**2 for x,y in zip(spline(CORE,1),spline(CORE,3)))
        self.mc = -2*PI**2*(spline(CORE,2)[0]+spline(CORE,4)[0]/F('1.9')**2)
        self.quartic = 2*PI**2*spline(CORE,4)[0]
        assert self.mc>F('.63') and 0<self.quartic<F('.26')
        assert all(abs(x)<1 for col in (self.u,self.du,self.core) for x in col)
        self.table = tuple(tuple(int(x*Z) for x in row)
                           for row in zip(self.u,self.du,self.core))
        self.m0 = -4*PI**2*spline(ARM,2)[0]
        self.m2 = 4*PI**2*self.u[0]
        self.ratio = F(21,20)/self.mc
        self.mass2 = float(self.m2/10)
        self.curv = tuple(float(F(m,400)*(
            2*(F(m,20)**2*abs(y)+(F(m,10)+F(11,2)*F(m,20)**2)*abs(x))+
            2*self.m2*self.ratio*abs(w))) for m,(x,y,w) in
            enumerate(zip(self.u,self.du,self.core)))

    def kernel(self,g):
        assert 380<=g<=1100
        mass = self.m0+self.m2*F(g,200)**2
        C = int(Z*mass*self.ratio)
        assert 0<C<150*Z
        den = 400*200*Z**2
        v = tuple((-m*S*(2*(200*up*co-g*u*si)-200*C*w))//den
                  for m,((u,up,w),(co,si)) in enumerate(zip(self.table,phase(g))))
        assert max(v[1:10]) < -10**6
        return Kernel(float(-mass/20),v)

    def interpolation(self,sample,t):
        return ((sample.rho+RHO_ERR)*self.mass2+
                sum(a*(abs(u)+t*e+3)/S for a,u,e in
                    zip(self.curv,sample.signal,sample.bars)))/(8*200**2)+NUM


@lru_cache(None)
def chord_envelopes(ids=CENTRAL):
    """For each interval/tolerance, the maximized weighted pair bound U."""
    family = Chords()
    rows = samples()
    result = {}
    mesh = {(j,t):[] for j in ids for t in (1,2)}
    # First interval, second interval up to 5, full 1.90-5.50 and 1.90-5.
    ranges = ((380,736),(736,1000),(380,1100),(380,1000))
    for g in range(380,1101):
        k = family.kernel(g)
        for j in ids:
            level,cost = k.project(rows[j])
            val = level+abs(k.mass)*RHO_ERR+SYSTEMATIC+NUM
            for t in (1,2):
                mesh[j,t].append(val+t*cost)
                for a,b in ranges:
                    if a<=g<=b:
                        tag = (j,t,a,b)
                        new = val+t*cost
                        if tag not in result or result[tag][0]<new:
                            result[tag] = (new,g/200,level,cost)
    for key,(y,d,level,cost) in result.items():
        j,t,_,_ = key
        result[key] = (y+family.interpolation(rows[j],t),d,level,cost)
    for (j,t),row in mesh.items():
        result[j,t] = tuple(row),family.interpolation(rows[j],t)
    return result


def arm_limits(j,t=1,phi=None):
    """RMS lower bounds with L=2.75 and simple edge sharing, or L=2.50."""
    z = samples()[j]
    xl = z.xlo
    A = 2+10*xl
    assert xl>.16   # 2.75^2 (16x + 4(1-x))/(1+5x) < 25
    data = chord_envelopes()
    def U(a,b):
        return data[j,t,a,b][0]/z.weights[0]
    def bound(available,u):
        return sqrt(max(0.,available-u)/(A*KAPPA))
    # The ratios below are nondecreasing in x for fixed uniform upper u.
    all5,lo,hi = U(380,1000),U(380,736),U(736,1000)
    assert all5 > 1.6 and lo>1.6
    any_simple = bound(2+6*xl,all5)
    known_phi = bound(A-2*(1-xl)*phi,all5) if phi is not None else None
    # Double or triple edge sharing, without self-return/isolated cycles.
    triple = min(bound(2+5*xl,lo),bound(A,hi))
    return all5,any_simple,known_phi,triple


def phi_floor(j,sd,t=1):
    z = samples()[j]
    x = z.xlo
    U = arm_limits(j,t)[0]
    return max(0.,((2+10*x)*(1-KAPPA*sd**2)-U)/(2*(1-x)))


def polynomial_product(p,q):
    total = [F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            total[i+j] += x*y
    return total


def smear_certificate():
    """Exact integrals of Taylor polynomials in the two end intervals."""
    a,b,c,_ = WINDOW['smear']
    x = [c,1]
    x2 = polynomial_product(x,x)
    p = polynomial_product([4*z/(b*b-a*a)**2 for z in x],
          polynomial_product([x2[0]-a*a,*x2[1:]],[b*b-x2[0],-x2[1],-x2[2]]))
    for w in (6,6,3,3,3,3,3,3):
        q = [F(0)]*29
        q[::2] = [F((-1)**j*w**(2*j),factorial(2*j+1)) for j in range(15)]
        p = polynomial_product(p,q)
    def integral(l,r):
        assert l>=F('2.18') and r<=F('3.525')
        def primitive(t):
            y = F(0)
            for j in reversed(range(len(p))):
                y = y*t+p[j]/(j+1)
            return y*t
        return primitive(r-c)-primitive(l-c)
    bounds = (integral(F('2.18'),F('2.615')),integral(F('3.11'),F('3.525')))
    assert bounds[0]<-F('.00043') and bounds[1]<-F('.00015')
    return tuple(map(float,bounds))


def main():
    print('masses', *(signed_kernel(w).mass for w in WINDOW))
    print('thermal certificate',smear_certificate())
    print('ord x instrument density cn  gap central L1 net count net2  smear central L1 net net2')
    for j,z in enumerate(samples()):
        a,b,r,l = gap_result(z)
        c,d,s,_ = gap_result(z,'smear')
        print('%2d %.6f %-7s %.7f %.3f | %.6f %.6f %.6f %.6f %.6f | %.6f %.6f %.6f %.6f'
              %(j,z.x,z.instrument,z.rho,z.cn,a,b,r,l,r-b,c,d,s,s-d))
    print('ord t weighted max@d through 5 and 5.50, unweighted upper, '
          'sd simple, sd phi=97/1500, sd triple with shorter bonds, phi floor(sd=.05)')
    D = chord_envelopes()
    for t in (1,2):
        for j in CENTRAL:
            a = D[j,t,380,1000]
            b = D[j,t,380,1100]
            print('%2d %d | %.5f@%.3f %.5f@%.3f | %.6f %.6f %.6f %.6f | %.6f'
                  %(j,t,*a[:2],*b[:2],*arm_limits(j,t,97/1500),phi_floor(j,.05,t)))




def pointwise_checks():
    """Rational lower bounds for the coverage and long-bond witnesses."""
    def lower(t,n):
        return sum((-1)**i*t**(2*i)/factorial(2*i+1) for i in range(n+1))
    def bump(t):
        x,y = lower(14*t,5), lower(t/2,1)
        assert min(x,y)>0
        return x**2*y**4
    coverage = min(bump(F(i+1,2000))+bump(F(400-i,2000)) for i in range(400))
    assert coverage>F('.985')
    c = F('2.555')
    ratio = []
    for i in range(24300,27500):
        l,r = F(i,10000),F(i+1,10000)
        sinc = lower(F(15,4)*max(abs(l-c),abs(r-c)),3)
        assert sinc>0
        ratio.append((l*l-F('2.36')**2)**2*sinc**8/(r*r-F('2.43')**2))
    assert min(ratio)>F('1.14')
    return float(coverage),float(min(ratio))


def center_screen(j,t):
    """If sd<=0.07 and mean chord<=2.75, there would be too many close pairs."""
    z = samples()[j]
    v,_ = chord_envelopes()[j,t]
    upper = sum(v[0:241:40])/(.985*z.weights[0])
    xl = z.xlo
    need = 2+2*xl+(2+10*xl)*(1-.070**2/.25**2)-4*xl
    return upper,need


def long_budget(j,t):
    """Upper bound V for sum_(ordered bonds) (r^2 - 2.43^2)_+ / N."""
    z = samples()[j]
    kernel = signed_kernel('long')
    value,cost = kernel.project(z)
    return (value+t*cost+abs(kernel.mass)*RHO_ERR+SYSTEMATIC+NUM)/(1.14*z.weights[0])


def curve(j,t):
    """Upper U on successive mean-chord cells. Keep nondominated cells."""
    v,interp = chord_envelopes()[j,t]
    best = -1
    for g in range(550,1000):
        new = (max(v[g-380],v[g-379])+interp)/samples()[j].weights[0]
        if new>best:
            yield g/200.,new
            best = new


@lru_cache(None)
def no_cut_bound(j,t):
    """Continuous maximum after eliminating the unknown number of shared edges."""
    upper,need = center_screen(j,t)
    assert upper<need
    x = samples()[j].x
    V = long_budget(j,t)
    A = 2+10*(x-.001)
    c = 2*2.43**2
    pairs = []
    for d,U in curve(j,t):
        # h is concave in z. Entire half-line or simple incidence cap.
        gain = 4*(x+.001)
        if d>=3.57:  # sqrt(2)*2.43+1/sqrt(KAPPA)<3.561
            y = d*d-c-1/KAPPA
            assert y*y-4*c/KAPPA>.1
            a = (y+sqrt(y*y-4*c/KAPPA))/2
            gain = min(gain,V/a)
        pairs.append((U+gain+NUM,d))
    b,d = max(pairs)
    return min(.070,sqrt(max(0.,1-b/A)/KAPPA)),b,d,V


@lru_cache(None)
def bins(j,t,dx=.001):
    """Outward test for each allowed interval of phi of width 0.0001."""
    spec = samples()[j]
    assert .001<=dx<=.0015
    xlo,xhi = spec.x-dx,spec.x+dx
    factor = spec.weights[0]*((7.961+.244*xhi)/7.961)**2
    need = 2+2*xlo+(2+10*xlo)*(1-.070**2/.25**2)-4*xlo
    assert center_screen(j,t)[0]*factor<need
    V = long_budget(j,t)*factor
    cells = tuple((d,U*factor) for d,U in curve(j,t))
    out = []
    for i in range(5100):
        a,b = i/1e4,(i+1)/1e4
        z,zu = (1-xhi)*a,(1-xlo)*b
        if z>2*xhi:
            break
        p = sqrt(z)
        q = sqrt(2*2.43**2*z+V/2)
        u = max(U-2*KAPPA*max(0.,d*p-q)**2 for d,U in cells)
        out.append(u+2*zu+NUM)
    assert len(out)<5100  # used only near x=.20
    return tuple(out)


def phi_interval(j,t,sd,dx=.001):
    assert 0<=sd<=.070
    xl = samples()[j].x-dx
    threshold = (2+10*xl)*(1-KAPPA*sd**2)
    ok = [i for i,rhs in enumerate(bins(j,t,dx)) if rhs>=threshold-NUM]
    return (ok[0]/1e4,(ok[-1]+1)/1e4) if ok else ()


@lru_cache(None)
def signed_cap_kernel(name):
    """Second, upper, projection for the signed statistic (not a count)."""
    k = signed_kernel(name)
    family = Chords()
    coeff = tuple(a+int(m*S*family.ratio*F(k.mass)*w/400)
                  for m,(a,w) in enumerate(zip(k.coeff,family.core)))
    assert max(coeff[1:10]) < -10**6
    return Kernel(-.05*k.mass,coeff)


def common_outer(name,t=1.):
    lower,upper = [],[]
    k = signed_cap_kernel(name)
    for j in CENTRAL:
        z = samples()[j]
        lower.append(gap_result(z,name,t)[2])
        y,c = k.project(z)
        upper.append(y+t*c+abs(k.mass)*RHO_ERR+SYSTEMATIC+NUM)
    return max(lower),min(upper)


def supplementary():
    print('verification of cover and hinge',pointwise_checks())
    print('x=.20016+/-0.0015 t=1 sd<=.065',phi_interval(4,1,.065,.0015))
    for name in WINDOW:
        print('signed common outer',name,common_outer(name))
    print('id t close-pair allowance, needed if d<=2.75, sd min, max rhs, left mean, V')
    for j in CENTRAL:
        for t in (1,2):
            print('%2d %d %.5f %.5f %.6f %.5f %.3f %.5f'%
                  (j,t,*center_screen(j,t),*no_cut_bound(j,t)))
    for t in (1,2):
        for s in (.058,.0635,.064,.065,.067,.070):
            print('Ge .20016, t',t,'sd<=',s,'phi outer',phi_interval(4,t,s))


if __name__=='__main__':
    main()
    supplementary()
