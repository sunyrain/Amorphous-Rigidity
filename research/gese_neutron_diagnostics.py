"""Independent floating-point sampling diagnostic; no inference on unseen q.
Run python3 research/gese_neutron_diagnostics.py.
"""
from functools import lru_cache
from itertools import product
from math import comb, cos, factorial, pi, prod, sin

if __package__:
    from . import gese_neutron_series as series
else:
    import gese_neutron_series as series


@lru_cache(None)
def translated(boxes,j):
    # Fourier transform / pi is twice the density of a sum of uniforms.
    degree = sum(k for _,k in boxes)-1-j
    turns = []
    half = sum(w*k/40 for w,k in boxes)
    factor = 2/(prod((w/20)**k for w,k in boxes)*factorial(degree))
    for counts in product(*(range(k+1) for w,k in boxes)):
        q = half-sum(w*i/20 for (w,k),i in zip(boxes,counts))
        b = (-1)**(sum(counts)+j)*prod(comb(k,i) for (w,k),i in zip(boxes,counts))
        if q>0:
            turns.append((q,b*factor))
    return degree,turns


def spectra(q):
    def deriv(boxes,j):
        p,entries = translated(boxes,j)
        return sum(b*(k-q)**p for k,b in entries if k>q)
    def radial(boxes,c):
        u = [deriv(boxes,j) for j in range(6)]
        return lambda j:2*sum(comb(j,k)*u[k]*c**(j-k)*cos(c*q+(j-k)*pi/2)
                              for k in range(j+1))
    def lower(boxes,c,a,b):
        D = radial(boxes,c)
        return 4*q*(D(5)+(a*a+b*b)*D(3)+a*a*b*b*D(1))/(b*b-a*a)**2
    def core(j):
        return deriv(series.CORE,j)+deriv(series.CORE,j+2)/1.9**2
    w = -q*core(1)
    D = radial(series.GAP,2.555)
    long = -q*(D(5)+2*2.36**2*D(3)+2.36**4*D(1))
    family = geometry()
    def adjust(mass):
        return w*float(family.ratio*mass)
    def arm(c):
        return -q*radial(series.ARM,c)(1)-adjust(family.m0+c*c*family.m2)
    return (lower(series.GAP,3.05,2.75,3.35),
            lower(series.SMEAR,2.9,2.57,3.175),
            long-adjust(-20*series.signed_kernel('long').mass),
            *(arm(c) for c in (2.37,3.87,5.5)))


@lru_cache(None)
def geometry():
    return series.Chords()


def sample_projection(sample,substeps=8):
    # All missing S set to zero, connected to the measured values by one
    # cubic interval. This is a diagnostic convention, not part of the bound.
    y = [-1. if i<sample.first else value/series.S for i,value in enumerate(sample.signal)]
    slope = [0.]+[(b-a)/2 for a,b in zip(y,y[2:])]+[0.]
    trap = [0.]*6
    simp = [0.]*6
    for i in range(600*substeps):
        j,k = divmod(i,substeps)
        t = k/substeps
        z = y[j]*(1-t)**2*(1+2*t)+y[j+1]*t*t*(3-2*t)
        z += t*(1-t)*((1-t)*slope[j]-t*slope[j+1])
        for col,v in enumerate(weights(i,substeps)):
            if not k:
                trap[col] += v*z*.05
            simp[col] += v*z*.05*(4 if i%2 else 2)/(3*substeps)
    return tuple(s-t for s,t in zip(simp,trap))


@lru_cache(None)
def weights(i,substeps):
    return spectra(i/(20*substeps))


if __name__=='__main__':
    print("Cubic Hermite integral minus trapezoid, with missing S=0; "
          "gap, smear, long, d=2.37,3.87,5.50")
    for j in series.CENTRAL:
        p = sample_projection(series.samples()[j],8)
        b = sample_projection(series.samples()[j],4)
        print(j,' '.join('%.8g'%x for x in p),'4 vs 8',max(abs(s-t) for s,t in zip(p,b)))
