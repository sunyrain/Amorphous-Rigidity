"""Conditional pinned mode budgets. No fitting or assumed chain distribution.

Sources:
  Kaseman, Hung, Gan & Sen, J Phys Chem B 117 (2013) 949, Fig. 4.
  Le Roux et al., J Chem Phys 145 (2016) 084502, Table IV.
Use --nmr-source <PDF> and --fpmd-source <PDF> for optional integrity checks.
The ordinary calculations only require Python 3.9.
"""
from fractions import Fraction as Q
from pathlib import Path
import argparse
import hashlib
import re

# Approximate marker positions in the 844 x 693 RGB raster of Fig. 4.
# The upper cap for 20 at.% is partly occluded by the theoretical triangles.
NMR=[
# Ge%, xpx, high_y_px, low_y_px, estimated SSS fraction as permille of Se
    (5,200,114,171,780),
    (10,299,182,239,660),
    (13,358,221,278,590),
    (17,437,313,369,430),
    (20,496,359,416,347),
    (25,595,437,495,209),
    (30,694,511,568,79)
]
# Rows (one Se, two Se, one of each, two Se + Ge, three Se).
# Percentages of Se sites, not all atoms. Bounds for rounding included.
FPMD={
    'I':('0.2','64.6','25.9','<0.1','0.1'),
    'II':('1.1','58.9','33.5','1.2','0.2'),
    'III':('0.8','59.0','33.8','0.3','0.5'),
    'IV':('<0.1','60.1','35.0','<0.1','<0.1')
}
NMR_DIGEST='44193e406be9ce99ee0f2c6f04ce4067c87f5550c730599d6e6a314d6daa746d'
FPMD_DIGEST='ae4fb4c21a47e6da9072a071c7b8fb7b04cf2032fa71f62fff058e42fddda3fc'


def bound(x,b,j=0):
    """Equation (265) or (266), assuming feasible composition."""
    S=(1-x)*b
    if j is None:
        return max(0,1-11*x,(5*S-3+3*x)/2)
    return max(0,4*S-3*(1-3*x+j))


def no_direct_interval(x):
    return max(0,(1-5*x)/(1-x)),min(1,(1-3*x)/(1-x))


def nmr_row(record,buffer=Q(5,1000)):
    pi,xc,y1,y2,b0=record
    x=Q(pi,100)
    b=Q(b0,1000)
    lo=max(b-Q(1,20)-buffer,Q(0))
    hi=min(b+Q(1,20)+buffer,Q(1))
    a,z=no_direct_interval(x)
    if max(a,lo)>min(z,hi):
        raise ValueError("inconsistent 4/2 no Ge-Ge scenario")
    bb=max(a,lo)
    return {'x':x,'b':b,'b_lo':lo,'b_hi':hi,'b_no_direct':bb,
            'threshold':3*(1-3*x)/(4*(1-x)),'unknown_j':bound(x,bb,None),
            'no_direct':bound(x,bb),'center_feasible_no_direct':a<=b<=z,
            'j_margin':(4*(1-x)*bb-3*(1-3*x))/3,
            'generic_comp':max(0,1-11*x)}


def endpoint(token,side):
    if token.startswith('<'):
        return Q(0) if side<0 else Q(token[1:])/100
    return (Q(token)+side*Q(1,20))/100


def defect_budget(x,a,b,c,e,u,w=0):
    h=Q(1,2)
    common=b+5*h*a-3*h*c-5*h*w
    f=max(0,common-4*e-3*h*u)*(1-x)
    g=max(0,common-5*e-15*h*u)*(1-x)
    return f,g,g/4


def fpmd_row(label):
    a,b,c,e,u=[endpoint(val,side) for val,side in zip(FPMD[label],[-1,-1,1,1,1])]
    return defect_budget(Q(1,10),a,b,c,e,u)


def verify_nmr(path):
    import fitz
    binary=Path(path).read_bytes()
    if hashlib.sha256(binary).hexdigest()!=NMR_DIGEST:
        raise ValueError('source differs from the archived author version')
    with fitz.open(stream=binary,filetype='pdf') as pdf:
        page=pdf[2]
        obj=next(x for x in page.get_images() if x[2:4]==(844,693))
        pm=fitz.Pixmap(pdf,obj[0])
        rgb=pm.samples
        assert (pm.width,pm.height,pm.n)==(844,693,3)
    def black(x,y):
        t=(y*844+x)*3
        c=rgb[t:t+3]
        return max(c)<220 and max(c)-min(c)<12
    def mids(vals):
        groups=[]
        for t in vals:
            if groups and groups[-1][-1]+1==t:
                groups[-1].append(t)
            else:
                groups.append([t])
        return [(g[0]+g[-1])/2 for g in groups]
    y_ticks=mids(y for y in range(600) if black(95,y))
    x_ticks=mids(x for x in range(99,841) if black(x,609))
    assert len(x_ticks)==8 and len(y_ticks)==11
    assert max(abs(y-(17.5+56.7*i)) for i,y in enumerate(y_ticks))<.8
    assert max(abs(x-(101.5+98.75*i)) for i,x in enumerate(x_ticks))<1.1
    for p,x,y1,y2,b in NMR:
        assert abs(x-(101.5+19.75*p))<=1
        y_ink=[y for y in range(10,590) if sum(black(xx,y) for xx in range(x-5,x+6))>=7]
        assert abs(y_ink[-1]-y2)<=1
        if p!=20:
            assert abs(y_ink[0]-y1)<=1
        else:
            # upper cap obscured. Use the visible square center and lower cap.
            cy=(min(y_ink)+max(y for y in y_ink if y<405))/2
            assert abs(2*cy-y2-y1)<=1
        ym=(y1+y2)/2
        assert abs((584.5-ym)/567-b/1000)<.002
        assert abs((y2-y1)/1134-.05)<.002
    print('Figure 4 tick, bar and marker check passed.')


def verify_fpmd(path):
    import fitz
    binary=Path(path).read_bytes()
    if hashlib.sha256(binary).hexdigest()!=FPMD_DIGEST:
        raise ValueError('source differs from the archived author version')
    with fitz.open(stream=binary,filetype='pdf') as pdf:
        s=pdf[8].get_text().split('Table IV:')[1].split('Se atom')[1]
    s=s.replace('< ','<').strip().splitlines()
    for i,key in enumerate(['Se','Se2','SeGe','Se2Ge','Se3']):
        j=s.index(key)
        assert tuple(s[j+1:j+5])==tuple(FPMD[m][i] for m in FPMD)
    print('Table IV check passed.')


def main():
    pars=argparse.ArgumentParser()
    pars.add_argument('--nmr-source')
    pars.add_argument('--fpmd-source')
    args=pars.parse_args()
    if args.nmr_source:
        verify_nmr(args.nmr_source)
    if args.fpmd_source:
        verify_fpmd(args.fpmd_source)
    print('NMR  Ge%    b     b_lo   threshold   unknown_j  j=0      j_margin')
    for rec in NMR:
        vals=nmr_row(rec)
        print('%7d '%rec[0],' '.join('%9.6f'%vals[k] for k in ['b','b_lo','threshold','unknown_j','no_direct','j_margin']))
    print('GeSe9   f_pinned   f_compact_generic   f_compact_any')
    for label in FPMD:
        print('%5s '%label,' '.join('%14.7f'%v for v in fpmd_row(label)))


if __name__=='__main__':
    main()
