"""Two NN tests for the actual 90L exchange coordinates.

Geometric certificates use nonnegative pairs, integer positions and Jensen,
not a fitted pair distribution or a guessed distribution of radial disorder.
The two signed Fourier kernels are only for the upper bounds from observations.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import isqrt

if __package__:
    from . import chemical_exchange_geometry as eg, chemical_shell as sh
else:
    import chemical_exchange_geometry as eg, chemical_shell as sh

C3, C75 = F(3), F(15, 2)
RATE = {C3: 9, C75: 54}
AP = sh.A
R = F(12, 100)
ERR = F(12, 10_000)
SCALE = eg.UNIT
# Outward rounding, independent of the observation error multipliers.
MEAS = {C3: tuple(map(F, ('.025968','.032411','.002306','.000024'))),
        C75: tuple(map(F, ('8.070625','.207464','.064790','.000148')))}
OCC = dict(zip(eg.ROW, eg.FREQ))


@lru_cache(None)
def measured(b):
    """Check each grid point and the signs on all six missing ones."""
    b0, u = sh.aperture(b)
    a0, v = sh.aperture(F(1))
    lam = RATE[b]
    co = [(w-lam*z, err+lam*e) for (w,err), (z,e) in zip(u,v)]
    base = b0-lam*a0
    assert all(w+e < 0 for w,e in co[:6])
    rows = sh.read()
    total, sigma = base, F(0)
    num = (1+lam)*F('1e-13')
    for row, (w, e) in zip(rows, co[6:]):
        total += w*(row['NN']-1)
        sigma += (abs(w)+e)*row['dNN']
        num += e*abs(row['NN']-1)
    missing = sum(abs(w)+e for w,e in co[:6])
    density = abs(base)*F(3,3359)+num*F(3362,3359)
    calc = total, sigma, missing, density
    assert all(x<y for x,y in zip(calc, MEAS[b]))
    demo = sh.cubic_contrast(b, F(1), F(lam))
    assert demo < {C3:469206,C75:2700471}[b]
    return calc+(demo,)


def cap(first=False):
    """Upper bound for I_1 from 2.10 A hard core; optional covalent split."""
    d, b = F('2.10'), F(1)
    v = sh.packing(d,-b)
    if not first:
        return v+sh.packing(d,b)
    return v+F(12,5)/(AP*(d-b))**4+sh.packing(F('2.65'),b)


def upper(b, tau=3, M=5_000_000, first=False):
    measured(b)
    assert min(tau,M) >= 0
    v,s,t,d = MEAS[b]
    c = F('.010803' if first else '.023809')
    assert cap(first)<c
    return v+s*tau+t+d+F(M, sh.VOLUME)+RATE[b]*c


@lru_cache(None)
def pairs(b):
    """Subset of ordered pairs in the three fixed regions. No interface pairs.

    Only a small finite subcollection is needed, no claim of completeness.
    Keys store layer type, max coordinate offset, absolute layer step,
    and floor of nominal distance at 1e-8 A. h=0 need not mean same cell.
    """
    assert sha256(eg.SPEC.read_bytes()).hexdigest()==(
        '870a3a5d539fbeaf9f75eb8b07c37a6ea89de84306c5cddbca7064b37465e412')
    T, P = eg.load()
    keep = Counter()
    lo, hi = ((F('2.90'),F('3.32')) if b==C3 else (F('7.1'),F('7.9')))
    a, c = int(lo*SCALE)**2, int(hi*SCALE)**2
    for m in eg.ROW[:3]:
        for z in product(range(-3,4), range(-3,4), range(-2,3)):
            shift = eg.move(T[m],z)
            for x,y in product(P[m].values(),repeat=2):
                sep = eg.sub(eg.add(y,shift),x)
                q = eg.dot(sep,sep)
                if a <= q <= c:
                    keep[m, max(map(abs,z)), abs(z[-1]), isqrt(q)] += 1
    return keep


def minor(z):
    """P(A² z)_+^4. P is decreasing and convex up to its first zero."""
    u = AP**2*z
    return max(F(0),1-u/6+u*u/120-u**3/5040)**4


def slope(z):
    """Absolute slope of minor."""
    u = AP**2*z
    p = max(F(0),1-u/6+u*u/120-u**3/5040)
    return 4*AP**2*p**3*(F(1,6)-u/60+u*u/1680)


def weight(b, i, mode, field, rad=R):
    """Squared-moment bounds. 'relative' permits dependent endpoints."""
    l = F(i,SCALE)-field
    u = F(i+1,SCALE)+field
    assert l > 2*rad
    d2 = max((l-b)**2,(u-b)**2)
    pos = max(F(0),1-b/u)
    if mode in ('centered','correlated'):
        var = (2 if mode=='centered' else 4)*rad**2
    elif mode in ('isotropic','relative'):
        var = (2 if mode=='isotropic' else 4)*rad**2*(1+2*pos)/3
    else:
        raise ValueError(mode)
    return minor(d2+var)


def lower(b, mode='isotropic', scope='block', L=1, field=ERR, rad=R):
    # For a slab of n*L consecutive planes the exact fraction of both
    # ends in one slab is (n*L-h)/(90*L) for this fixed ordered displacement.
    assert L>=1 and scope in ('cell','plane','block')
    out = {m:F(0) for m in eg.ROW[:3]}
    for (m,off,h,i), count in pairs(b).items():
        if (scope=='cell' and off) or (scope=='plane' and h):
            continue
        w = weight(b,i,mode,field if off else ERR,rad)
        out[m] += count*F(OCC[m]*L-h,1000*L)*w
    return out


def count3(scope='plane', pad=F(1,10)):
    """A subset of pairs whose nominal lengths lie in [3-pad,3+pad]."""
    count = Counter()
    for (m,off,h,i), n in pairs(C3).items():
        if (scope=='cell' and off) or h:
            continue
        if C3-pad<=F(i,SCALE) and F(i+1,SCALE)<=C3+pad:
            count[m] += n
    return count, sum(F(k*OCC[m],1000) for m,k in count.items())


def contact_factor(mode='isotropic', pad=F(1,10), eps=ERR):
    """Guaranteed contribution per contact prior to isotropic broadening."""
    h = pad+eps
    factor = 2 if mode=='isotropic' else 4
    v = h*h+factor*R**2*(1+2*h/(C3+h))/3
    return minor(v)


def same_slot():
    """Six in-plane translations of each fixed slot have this nominal radius."""
    T,_ = eg.load()
    v = [(1,0,0),(0,1,0),(1,-1,0)]
    q = 2*(53*SCALE//10)**2
    for z in v:
        w = eg.move(T['P'],z)
        assert eg.dot(w,w)==q
    return 6*F(990,1000)*weight(C75,isqrt(q),'isotropic',ERR)


def sqrt_up(x, precision=10**8):
    return F(1+isqrt(x.numerator*precision**2//x.denominator),precision)


def eigen_upper(H):
    """Upper bound for largest eigenvalue of symmetric positive matrix."""
    D = 10**5
    n = range(3)
    # Replace entries by nearest multiples of 1/D. Operator error <= 3/(2D).
    B = [[round(H[i][j]*D) for j in n] for i in n]
    lo, hi = 0, max(sum(map(abs,row)) for row in B)+1
    def strict(x):
        return eg.pd([[x*(i==j)-B[i][j] for j in n] for i in n]) > 0
    while hi-lo>1:
        mid = (lo+hi)//2
        if strict(mid):
            hi = mid
        else:
            lo = mid
    assert strict(hi)
    return F(2*hi+3,2*D)


def plane_terms(m, x, T, P):
    nu, eps, mid = F('.03'), F('.0068'), F('.0055')
    t = 2*R+ERR
    assert ERR+mid+F('2e-8') < eps
    assert ERR+t**2/(2*(F('2.9')-t))-mid+F('2e-8') < eps
    g = [F(0)]*3
    H = [[F(0)]*3 for _ in range(3)]
    value = F(0)
    num = 0
    for i,j in product(range(-3,4),repeat=2):
        offset = eg.move(T[m],(i,j,0))
        for y in P[m].values():
            w = eg.sub(eg.add(offset,y),x)
            q = eg.dot(w,w)
            if not (29*SCALE//10)**2<=q<=(332*SCALE//100)**2:
                continue
            num += 1
            k = isqrt(q)
            e = [F(a,k) for a in w]
            d = F(k,SCALE)-C3+mid
            z = d*d+F('.045')+F('.30')*abs(d)
            l = slope(z)
            value += minor(z)+l*(z-(1+nu)*d*d-(1+1/nu)*eps**2)
            for a in range(3):
                g[a] += (1+nu)*l*d*e[a]
                for b in range(3):
                    H[a][b] += (1+nu)*l*e[a]*e[b]
    return num, value, g, H


@lru_cache(None)
def deterministic():
    """Lower bound with arbitrary endpoint vectors, no independence or isotropy."""
    T, P = eg.load()
    plane = F(0)
    entries = pairs(C3)
    for m in eg.ROW[:3]:
        subtotal = count = 0
        for x in P[m].values():
            n, value, g, H = plane_terms(m,x,T,P)
            count += n
            subtotal += value-4*R*sqrt_up(eg.dot(g,g))-4*R**2*eigen_upper(H)
        assert count == sum(n for (k,_,h,_),n in entries.items() if k==m and h==0)
        plane += F(OCC[m],1000)*subtotal
    cross = F(0)
    for (m,off,h,i), count in entries.items():
        if h:
            dist = max(abs(F(i,SCALE)-C3),abs(F(i+1,SCALE)-C3))+2*R+ERR
            cross += F((OCC[m]-h)*count,1000)*minor(dist**2)
    return plane, cross, plane+cross


def report():
    for b in RATE:
        print('center',b,'measured',*[float(x) for x in measured(b)])
        for tau,M in [(1,10**6),(3,5*10**6),(5,10**7),(10,2*10**7)]:
            print('upper',tau,M,float(upper(b,tau,M)),float(upper(b,tau,M,True)))
        for scope in ('cell','plane','block'):
            for mode in ('isotropic','relative','centered','correlated'):
                vals = lower(b,mode,scope)
                print('lower',scope,mode,*[float(x) for x in vals.values()],float(sum(vals.values())))
    print('pairs near 3',count3('cell'),count3('plane'))
    print('contact factor and allowable count',*[float(x) for x in
          (contact_factor(),upper(C3)/contact_factor(),upper(C3,first=True)/contact_factor())])
    print('six translations only',float(same_slot()))
    print('deterministic',tuple(map(float,deterministic())))


if __name__=='__main__':
    report()
