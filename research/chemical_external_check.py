"""Exact GeSe4 chain and edge-sharing checks, without fitting an onset.

Run with plain Python from the project root.  Optional --source PATH checks
the Bath author's PDF of Bouzid et al., PRB 93, 014202 (2016), with PyMuPDF.
The rounded entries below are working points compatible with the figures,
not a claim to know the original time series or its errors.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

PDF = "https://purehost.bath.ac.uk/ws/files/140002426/Bouzid_2016_PRB_93_014202.pdf"
DIGEST = "62d98bb857ad541969b9cb10fbea18eba8f872646efadecded736d715ed01650"
# First pressure. Fig. 13(c): AA, BB, AB. Fig. 13(d) is Se-weighted.
AA, BB, AB = map(lambda n: F(n, 96), (26, 27, 42))
SIGMA = {l: F(n, 96) for l, n in enumerate((20, 9, 8, 20, 12, 0), start=2)}
EDGE_GE = F(1, 4)   # Ge share, Fig. 5(c), NOT a Se share
# Table 1, column Exp. RC in Sykina et al., PCCP 16 (2014), after Edwards et al.
# Order: q, c, M=m+phi. Sensitivity half-widths, not independent errors.
NMR = F(36, 100), F(38, 100), F(26, 100)
WIDTH = F(5, 100)


def classes(n):
    """Unnormalised n_l is the number of Ge-Se_l-Ge chains."""
    if not n or any(l < 1 or v < 0 for l, v in n.items()):
        raise ValueError("nonnegative counts of positive lengths required")
    S = sum(l*v for l, v in n.items())
    if not S:
        raise ValueError("no Se")
    def windows(k):
        return F(sum(max(0, l-k+1)*v for l, v in n.items()), S)
    return dict(S=S, q=windows(3), A=windows(5), U=windows(6),
                B=F(2*sum(v for l, v in n.items() if l >= 4), S),
                B_long=F(2*sum(v for l, v in n.items() if l >= 5), S),
                C=F(n.get(3, 0), S))


def model(eps=0, mu=0):
    """Chain counts per nominal 653-cell period, in the ergodic limit."""
    eps, mu = F(eps), F(mu)
    if not abs(mu) <= eps <= 1:
        raise ValueError("require |mu| <= eps <= 1")
    pp, pm = (eps+mu)/2, (eps-mu)/2
    n = {1: 2082, 2: 265*pp, 3: 265*(2-eps), 4: 265*pm, 5: 0, 6: 388}
    out = classes(n)
    S = out['S']
    phi, tau = F(388, S), F(265, S)
    c = F(n[1], S)-phi
    out.update(n=n, phi=phi, tau=tau, b=tau*eps, c=c, M=1-out['q']-c,
               d22=tau*pp**2, d24=2*tau*pp*pm, d44=tau*pm**2)
    return out


def on_cycle(size, k):
    """Number of labelled binary circular words with k ones by 11-pairs."""
    if size < 3 or not 0 <= k <= size:
        raise ValueError("need a cycle of at least three sites and 0 <= k <= N")
    if k in (0, size):
        return Counter({k: 1})
    # Mark a positive run start. There are r choices per word.
    return Counter({k-r: size*comb(k-1, r-1)*comb(size-k-1, r-1)//r
                    for r in range(1, min(k, size-k)+1)})


def conditional(cycles, k):
    """Exact iid null for the total number of double-marked bonds given k."""
    N = sum(cycles)
    if not cycles or not 0 <= k <= N:
        raise ValueError("need nonempty cycles and 0 <= k <= N")
    counts = Counter({(0, 0): 1})
    remaining = N
    for size in cycles:
        remaining -= size
        nxt = Counter()
        options = {h: on_cycle(size, h) for h in range(min(size, k)+1)}
        for (used, hits), w in counts.items():
            for h in range(max(0, k-used-remaining), min(size, k-used)+1):
                for t, v in options[h].items():
                    nxt[used+h, hits+t] += w*v
        counts = nxt
    if sum(counts.values()) != comb(N, k):
        raise ArithmeticError("incomplete cycle count")
    return {j: F(w, comb(N, k)) for (u, j), w in counts.items() if u == k}


def nmr_limits(L=6):
    """Sharp bounds on U-phi at the chain-histogram level. None = no cap."""
    if L is not None and L < 6:
        raise ValueError("cap must be >= 6")
    # Feasible polygon a*q+b*c <= h. The lower objective bends at q=3/8.
    edges = [(1, 0, NMR[0]+WIDTH), (-1, 0, WIDTH-NMR[0]),
             (0, 1, NMR[1]+WIDTH), (0, -1, WIDTH-NMR[1]),
             (1, 1, 1-NMR[2]+WIDTH), (-1, -1, NMR[2]+WIDTH-1),
             (-1, 1, 0), (1, 0, F(L-2, 2*(L-1)) if L else F(1, 2))]
    values = []
    for (a, b, h), (d, e, k) in combinations(edges+[(1, 0, F(3, 8))], 2):
        det = a*e-b*d
        if not det:
            continue
        q, c = F(h*e-b*k, det), F(a*k-h*d, det)
        if all(i*q+j*c <= z for i, j, z in edges):
            lo = max(0, 4*q-F(3, 2))-q+c
            hi = c-3*q/(L-2) if L is not None else c
            values.append((lo, hi, q, c))
    if not values:
        raise ValueError("empty polygon")
    return min((lo, q, c) for lo, _, q, c in values), max(
        (hi, q, c) for _, hi, q, c in values)


def nmr_discrepancy():
    a = model()
    c, M = a['c'], a['M']
    lo_c, hi_M = NMR[1]-WIDTH, NMR[2]+WIDTH
    r = F(5, 4)*c/M
    return dict(tv_center=M-NMR[2], tv_box=M-hi_M,
                response=lo_c*M/(hi_M*c), tv_after_response=(lo_c-r*hi_M)/(1+r))


def bb_bound(bb, sigma):
    """Deduct compulsory BB mass in assigned bins, permitting arbitrary tail."""
    return bb-sum(F(min(l-2, 3), l)*v for l, v in sigma.items() if l >= 3)


def stress(delta=F(5, 1000), t3=F(7, 1000)):
    """delta is simultaneous per-entry tolerance, t3 is a separate absolute cap."""
    sigmin = {l: max(0, s-delta) for l, s in SIGMA.items()}
    hi = bb_bound(BB+delta, sigmin)
    lo = max(0, (EDGE_GE-delta)/4-3*t3)
    return dict(U_upper=hi, phi_lower=lo, gap_upper=hi-lo,
                TV_25_lower=sigmin[2]+sigmin[5]-F(265, 6000),
                excess=sigmin[2]/2+sigmin[4]/4-(SIGMA[3]+delta)/3)


def model_tv(eps):
    out = model(eps)
    target = (AA, *SIGMA.values(), 1-AA-sum(SIGMA.values()))
    predicted = (*[F(l*out['n'].get(l, 0), out['S']) for l in range(1, 8)], 0)
    return sum(abs(v-w) for v, w in zip(predicted, target))/2


def source_points(path):
    """Optional approximate readback from the fixed author's PDF.

    Fig. 13(c,d) is an embedded JPEG. Windows isolate the lowest pressure.
    Pixel masks check consistency with the working points; no sub-pixel
    physical precision, image-error model or total sampling error is implied.
    """
    if sha256(Path(path).read_bytes()).hexdigest() != DIGEST:
        raise ValueError("use the specific Bath PDF listed in the manuscript")
    import pymupdf
    with pymupdf.open(path) as doc:
        # Fig. 5c, blue rightward triangle at lowest pressure. Vertical scale
        # comes from the six long y axis ticks 100,80,...,0 percent.
        dr = doc[6].get_drawings()
        ticks = sorted(v['rect'].y0 for v in dr if
                       abs(v['rect'].x0-362.747) < .01 and
                       abs(v['rect'].width-4.357) < .01 and
                       230 < v['rect'].y0 < 310)
        assert len(ticks) == 6
        tri = next(v for v in dr if v.get('fill') == (0., 0., 1.)
                   and 374 < v['rect'].x0 < 375 and 283 < v['rect'].y0 < 284)
        peak = (tri['rect'].y0+tri['rect'].y1)/2
        edge = .8*(ticks[-1]-peak)/(ticks[-1]-ticks[1])
        pics = {p[7]: pymupdf.Pixmap(doc, p[0]) for p in doc[9].get_images()
                if p[7] in ('Im4', 'Im6')}

    def rows(name, color, x0, x1, y0, y1):
        # RGB separation, with K for black. y is measured from top, zero based.
        pix = pics[name]
        def hit(rgb):
            if color == 'K':
                return max(rgb) < 100
            i = "RGB".index(color)
            return rgb[i]-max(rgb[:i]+rgb[i+1:]) > 120
        return [y for y in range(y0, y1) if any(
            hit(pix.pixel(x, y)) for x in range(x0, x1))]

    def mid(r):
        return (r[0]+r[-1])/2

    def tip(r, down):
        return (2*r[0]+r[-1])/3 if down else (r[0]+2*r[-1])/3

    def c(color, xa, xb, ya, yb):
        return (504.5-min(rows('Im4', color, xa, xb, ya, yb)))/550

    def marker(color, a, b):
        return rows('Im6', color, 58, 82, a, b)

    assert mid(rows('Im6','K',10,11,365,372)) == 368
    assert mid(rows('Im6','K',10,11,165,170)) == 167
    assert mid(rows('Im4','K',10,11,175,181)) == 177.5
    assert mid(rows('Im4','K',10,11,225,235)) == 229.5
    assert mid(rows('Im4','K',10,11,392,399)) == 394.5
    yy = (mid(marker('R', 210, 245)), tip(marker('G', 295, 325), True),
          mid(marker('K', 295, 325)), mid(marker('B', 210, 245)),
          mid(marker('K', 273, 295)), tip(marker('R', 350, 380), False))
    sigma = tuple(max(0., (368-y)/670) for y in yy)
    t3 = (177.5-tip(rows('Im4','G',58,82,155,191), True))/252.5
    data = (edge, c('B',45,60,340,370), c('G',62,75,340,370),
            c('R',76,96,250,273), *sigma)
    assert max(abs(a-b) for a, b in zip(data, (EDGE_GE, AA, BB, AB, *SIGMA.values()))) < .005
    assert 0 <= t3 <= .007
    return dict(zip(('E_Ge', 'AA', 'BB', 'AB', 's2', 's3', 's4', 's5', 's6', 's7', 't3'),
                    (*data, t3)))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, help=PDF)
    args = parser.parse_args()
    for caption, d in (('NMR', nmr_discrepancy()), ('FPMD sensitivity', stress())):
        print(caption, {k: float(v) for k, v in d.items()})
    print('NMR L=6 extrema (gap,q,c)', nmr_limits())
    print('FPMD U upper (central)', bb_bound(BB, SIGMA))
    print('TV at breakpoints', {e: model_tv(e) for e in [0, F(50,53), 1]})
    print('Single 100-cycle, K=10, Pr(D>=3)',
          float(sum(v for d, v in conditional([100], 10).items() if d >= 3)))
    if args.source:
        print('Bouzid 2016 figure readback', source_points(args.source))


if __name__ == '__main__':
    main()
