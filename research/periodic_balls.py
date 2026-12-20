"""Cubic continuum Green function and comparison with the lattice benchmark."""
from math import pi,sqrt,exp,ceil,fsum
from pathlib import Path
import csv

DATA = Path(__file__).with_name("data")/"two_balls.csv"


def tail_bound(h,n):
    """Absolute truncation error for the axial deviatoric Green Hessian.

    Square shells max(|j|,|k|)=s have 8s vectors of length between s
    and sqrt(2)s. Bound both exponential terms with the nearer distance.
    """
    t = min(h,1-h)
    if not (0<t<=.5 and n>=0):
        raise ValueError('Require 0<h<1 and a nonnegative shell cutoff.')
    q = exp(-2*pi*t)
    s = n+1
    return (16*sqrt(2)*pi/(1-exp(-2*pi)) * q**s *
            (s*s/(1-q)+2*s*q/(1-q)**2+q*(1+q)/(1-q)**3))


def axial_green(h,rtol=5.e-14):
    """Return H(h), number of retained shells and absolute series tail bound.

    Exploit h<->1-h symmetry. Floating-point rounding of retained terms
    is separate from the analytic truncation estimate.
    """
    t = min(h,1-h)
    if not 0<t<=.5:
        raise ValueError('Distance over period must lie in (0,1).')
    n = max(1,ceil(3/t))
    while tail_bound(h,n)>rtol/(2*pi*t**3):
        n += 1
    def terms():
        for j in range(1,n+1):
            for k in range(j+1):
                multiplicity = 4 if k in (0,j) else 8
                a = 2*pi*sqrt(j*j+k*k)
                yield multiplicity*a/2*(exp(-a*t)+exp(-a*(1-t)))/(1-exp(-a))
    return 2/3+fsum(terms()),n,tail_bound(h,n)


def predictions(L,R,d,K=5/3,G=1):
    if not 2*R < d*R < L-2*R:
        raise ValueError('Balls must be disjoint including all images.')
    phi = 4*pi*(R/L)**3/3
    H,n,tail = axial_green(d*R/L)
    chi = 3*K/(4*G)
    B = 36*K*G/(3*K+4*G)
    return dict(dilation=chi*phi/(1+chi*phi),
                axial=phi*H/(2*(1+chi*phi)),difference=phi*H/2,
                energy=B*(1+chi*phi),cutoff=n,series_tail=tail)


def records():
    with open(DATA,newline='') as fh:
        for row in csv.DictReader(fh):
            L,R,d,N = (int(row[key]) for key in
                       ['period','radius','distance_over_radius','sites'])
            a,p = float(row['axial_ratio']),float(row['dilation_ratio'])
            pred = predictions(L,R,d)
            yield (L,R,d,N,a,p,3*d**3*a-1,a/pred["axial"]-1,
                   a/((1-p)*pred["difference"])-1)


def main():
    print('L/R  d   axial      dilation   axial relative to infinite')
    for m in (8,10,12,16,24,32,48,64):
        for d in (3,4):
            v = predictions(m,1,d)
            print('%3d %2d   %.8f  %.8f  %+.4f%%' %
                  (m,d,v["axial"],v["dilation"],100*(3*d**3*v["axial"]-1)))
    print('L R d sites axial dilation error_inf error_periodic error_difference')
    for row in records():
        if row[0]==8*row[1] or row[0]==512:
            print(*[f'{z:.7g}' if isinstance(z,float) else z for z in row])


if __name__=='__main__':
    main()
