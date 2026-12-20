"""Check the vector bar heights in Thapa et al. (2023), Fig. 4.

The default path uses the transcribed vector coordinates below and only
the standard library. Optional local source verification uses PyMuPDF.
No images or copies of the article are needed for the default calculation.
"""
from fractions import Fraction as Q
import argparse
import hashlib

URL = "https://people.ohio.edu/drabold/pubs/247.pdf"
SHA = "7395debaab77008de51777eaf96ff15887653c404be09bc71f4d5c48031ddb64"
# y coordinates in the source file in page points (axis increasing down).
# Major ticks every .01. Heights for n=4,...,12. GeSe4 upper, GeSe3 lower.
CASES = {
    "GeSe4": (400, ("138.287", "125.230", "112.173", "99.116", "86.059", "73.001"),
              ("105.644", "92.587", "118.701", "118.701", "128.494",
               "135.023", "128.494", "138.287", "138.287")),
    "GeSe3": (384, ("215.325", "202.268", "189.211", "176.153", "163.096", "150.040"),
              ("160.920", "143.918", "160.920", "184.722", "205.123",
               "201.724", "211.924", "215.325", "215.325"))
}


def verify_file(path):
    import fitz
    with open(path, 'rb') as fh:
        assert hashlib.sha256(fh.read()).hexdigest() == SHA, 'Different source version'
    with fitz.open(path) as d:
        drawings = d[4].get_drawings()
        vertical_ticks = sorted([z['rect'].y0 for z in drawings
                                if 79<z['rect'].x0<80 and 81<z['rect'].x1<83
                                and 60<z['rect'].y0<230], reverse=True)
        bars = [z['rect'] for z in drawings if z['fill'] and z['fill'][0]>.99
                and abs(z['fill'][1]-.64706)<.0001 and z['fill'][2]==0
                and 60<z['rect'].y0<230]
        assert len(bars)==18 and len(vertical_ticks)==12
        for j,name in enumerate(("GeSe3","GeSe4")):
            _,ticks,tops = CASES[name]
            row = sorted([r for r in bars if abs(r.y1-float(ticks[0]))<.001],
                         key=lambda x:x.x0)
            assert len(row)==9
            assert all(abs(a-float(b))<.0006 for a,b in
                       zip(vertical_ticks[j*6:j*6+6],ticks))
            assert all(abs(a.y0-float(b))<.0006 for a,b in zip(row,tops))


def scaled(name):
    n,ticks,tops = CASES[name]
    y0,y5 = Q(ticks[0]),Q(ticks[5])
    return [n*Q(1,20)*(y0-Q(y))/(y0-y5) for y in tops]


def read_counts(name):
    return tuple(round(v) for v in scaled(name))


def lower(g,n,r4,r5,deg_deficit=0,ends=0,isolated=0):
    # Fixed chemical counts, full angles. Apply only if ring independence
    # or the two-terminal covering is justified for these particular rings.
    delta = 5*g-n-Q(5,2)*deg_deficit+ends+3*isolated
    return max(Q(0),Q(2*r4+r5-delta,n))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source',help='optional local author manuscript')
    opts = parser.parse_args()
    if opts.source:
        verify_file(opts.source)
        print('Source SHA-256, bar and tick coordinates agree.')
    for name in CASES:
        values = scaled(name)
        print(name, 'n=4..12',read_counts(name),'largest rounding distance',
              round(float(max(abs(v-round(v)) for v in values)),6))
    r4,r5 = read_counts("GeSe4")[:2]
    F = lower(80,400,r4,r5)
    print('GeSe4 conditional saturated large-volume f >=',F,
          'fraction of all coordinates >=',F/3)
    print('conditional Ge-star lower (full-length table / windows):',
          F-Q(18,400),F-Q(13,400))
    print('conditional deficit sensitivity:',[(w,lower(80,400,r4,r5,w))
                                                 for w in (6,8,10)])


if __name__ == '__main__':
    main()
