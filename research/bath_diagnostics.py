"""Recompute the Bath neutron-data diagnostics in BATH_DATA.md.

All normalized numerical inputs are in data/bath_00638.csv. Pure Python,
no network access. Experimental pointwise errors are not assumed independent.
"""
from pathlib import Path
import csv
from math import sin, cos, pi, sqrt, fsum, asin, degrees
from collections import defaultdict

DATA = Path(__file__).parent / 'data' / 'bath_00638.csv'
DENSITY = {3: 0.03353, 4: 0.03359}
DX = .05
A = 23.5/4
R0 = 3.04


def read_data():
    curves = defaultdict(list)
    with DATA.open(encoding='utf8') as source:
        for row in csv.DictReader(source):
            curves[row['series']].append(
                tuple(float(z or 0) for z in (row['r_A_or_q_invA'],
                                              row['value'], row['reported_error'])))
    return curves


def moment(curve, a, b, power=2):
    """Exact integral on each linear piece up to floating-point rounding."""
    values = []
    for (x,y,_), (z,t,_) in zip(curve,curve[1:]):
        l, r = max(a,x), min(b,z)
        if r <= l:
            continue
        k = (t-y)/(z-x)
        values.append((y-k*x)*(r**(power+1)-l**(power+1))/(power+1)
                      + k*(r**(power+2)-l**(power+2))/(power+2))
    return fsum(values)


def pairs(curve, s, a, b, neighbors='Ge'):
    frac = (1 if neighbors=='Ge' else s)/(s+1)
    return 4*pi*DENSITY[s]*frac*moment(curve,a,b)


def sinc(x):
    return sin(x)/x if x else 1.


def kernel(r):
    return sinc(A*(r-R0))**4+sinc(A*(r+R0))**4


def radial_window(curve, s, sub=8):
    # Composite Simpson on each input interval with piecewise-linear g.
    assert sub % 2 == 0
    vals = []
    for (x,y,_), (z,t,_) in zip(curve,curve[1:]):
        dx = (z-x)/sub
        for i in range(sub+1):
            r = x + i*dx
            k = 1 if i in (0,sub) else (4 if i % 2 else 2)
            vals.append(k*dx/3*r*r*(y+(t-y)*i/sub)*kernel(r))
    return 4*pi*DENSITY[s]/(s+1)*fsum(vals)


def fft_derivative(k):
    v = k/(2*A)
    if v >= 2:
        return 0.
    if v < 1:
        b = 2/3-v*v+v**3/2
        d = -2*v+1.5*v*v
    else:
        b, d = (2-v)**3/6, -(2-v)**2/2
    return 2*pi/A*(-R0*sin(k*R0)*b + cos(k*R0)*d/(2*A))


def reciprocal(curve, s):
    x, rho = 1/(s+1), DENSITY[s]
    base = 4*pi*pi*x*rho/A*(2*R0*R0/3+1/(2*A*A))
    weight = lambda k: -x*DX*k*fft_derivative(k)/pi
    n0 = round(curve[0][0]/DX)
    assert len(curve) == 471-n0 and all(abs(k-DX*n)<1.e-12
            for n,(k,v,e) in enumerate(curve,n0))
    val = base+fsum(weight(k)*(v-1) for k,v,e in curve)
    err = [weight(k)*e for k,v,e in curve]
    diag = sqrt(fsum(h*h for h in err))
    envelope = fsum(abs(h) for h in err)
    low = fsum(abs(weight(j*DX)) for j in range(1, n0))
    return val, diag, envelope, low


def es_extrema(curve, phi):
    # Upper limit of the first interval with total mass 4*phi.
    clipped = [(x, max(v,0.),e) for x,v,e in curve if x < 4.2]
    weight = 4*phi
    x1, x2 = 0., 4.0
    assert pairs(clipped,4,0.,x2) > weight
    for j in range(52):
        cut = (x1+x2)/2
        if pairs(clipped,4,0.,cut) < weight:
            x1 = cut
        else:
            x2 = cut
    cut = (x1+x2)/2
    avg = moment(clipped,0,cut,3)/moment(clipped,0,cut,2)
    m2 = moment(clipped,0,cut,4)/moment(clipped,0,cut,2)
    # Here g is zero below R0. For other samples, optimize in order of
    # absolute distance from R0 rather than assuming a one-sided window.
    assert pairs(clipped,4,0.,R0) < 1.e-10
    rms = sqrt(m2-2*R0*avg+R0**2)
    return cut, avg, rms


def results():
    curves = read_data()
    print('Ge-Ge pairs per Ge, low endpoint 2.88 A')
    for label in ('g3_GeGe', 'g4_GeGe', 'g4_GeGe_MD2', 'g4_GeGe_MD4', 'g4_GeGe_MD5'):
        c, s = curves[label], int(label[1])
        cols = [pairs(c, s, 2.88, b) for b in (3.15, 3.20, 3.25, 3.30, 3.35, 3.40)]
        print(label, ' '.join(f'{z:.6f}' for z in cols), 'kernel', f'{radial_window(c,s):.7f}')
    for s in (3,4):
        print('Ge-Se, Se-Se (2-2.7 A):',s,*[f'{pairs(curves[f"g{s}_"+a],s,2,2.7,"Se"):.6f}'
                 for a in ('GeSe','SeSe')])
        print('S',s,'val diagonal simultaneous low',*[f'{a:.8f}' for a in
                 reciprocal(curves[f'S{s}_GeGe'], s)])
    for phi in (.05,.08,.11):
        print('ES',phi,'cut mean rms',*[f'{a:.6f}' for a in es_extrema(curves['g4_GeGe'],phi)])
    val, diag, box, low = reciprocal(curves['S4_GeGe'],4)
    for halfwidth in (.10,.14,.16,.20):
        alpha = sinc(A*halfwidth)**4
        print('window', halfwidth,'m, deficit at 8%',f'{alpha:.8f}',f'{.32*alpha-val:.8f}')
    rms = es_extrema(curves['g4_GeGe'],.08)[-1]
    print('angle RMS bound if bond RMS <= 0.05 A', degrees((rms-.10)/sqrt(2.37**2-(R0/2)**2)))


if __name__ == '__main__':
    results()
