"""Ge-Se rigidity, a reproducible interval audit of two ultrasonic series.

Run python3 -B research/gese_evidence.py from Amorphous-Rigidity.
No network access or package installation needed. Numbers in GPa, at.% Ge.
All interval calculations use decimals as rational numbers. The tabulated
errors are taken as a sensitivity scenario, not as probabilistic coverage.
"""
from fractions import Fraction as Q
from itertools import combinations
from typing import NamedTuple

# S.S. Yun et al., Phys. Rev. B 39, 8702 (1989), Table I, p. 8703
# https://eecs.ceas.uc.edu/~boolchp/papers/1989/PRB_89_39_8702.pdf#page=2
# SHA-256 of the five-page author-hosted PDF used in this audit.
YUN_SHA = "6529fb6e17ca41faf8ef80cb730fee523ed54992165d4112481615c8268e6923"
# Selected measurements around 20%. Only x<30 was air-quenched. The 30%
# sample is a control with a different quench. Velocities in km/s, same
# printed half-width 0.02 here. Last four inputs use original kbar units.
# t, v_L, v_T, density (g/cm3, cited by the authors), c_L, dc_L, c_T, dc_T
_RAW = """10 1.88 1.03 4.331 152 3 45.9 1.8
15 1.91 1.03 4.339 158 2 46.1 1.8
18 1.99 1.07 4.344 172 3 49.8 1.9
20 1.97 1.09 4.346 168 3 52.0 2.0
22 2.03 1.17 4.348 180 2 59.4 2.3
26 2.01 1.21 4.328 174 3 63.4 2.4
28 2.08 1.19 4.306 186 3 61.4 2.3
30 2.16 1.20 4.277 199 3 61.4 2.3"""
# For 10%, the first row has both velocities. A second longitudinal-only
# row is not combined. We do not use the two pure Se values as a baseline.
YUN = {int(s.split()[0]):tuple(map(Q,s.split()[1:])) for s in _RAW.splitlines()}

# G. Yang et al., J. Non-Cryst. Solids 377, 54 (2013), Fig. 2a.
# https://hal.science/hal-00860106v1/file/GeSeYang-amended.pdf#page=25
# Native raster, 1491 x 569. Upper and lower error-bar caps in integer pixel
# coordinates measured from the top. Native x positions given as search seeds.
YANG_SHA = "c8695a40ef875f7e5b9ca9c54e87db1457a88d075a00a8837aa81a0b8feae5b4"
YANG_PIXELS = (
    (0,158,410,427),(10,290,397,415),(20,422,380,399),
    (25,488,371,391),(Q(100,3),598,355,377),(36,634,346,369),
    (38,660,337,358),(40,686,314,339),(42,713,293,320),
)


class Box(NamedTuple):
    x: Q
    m: Q
    h: Q

    @property
    def lo(self):
        return self.m-self.h

    @property
    def hi(self):
        return self.m+self.h

    def allows(self,y):
        return self.lo<=y<=self.hi


def yun(t,scale=Q(1),extra=Q(0)):
    *_,g,h=YUN[t]
    return Box(Q(t),g/10,h*scale/10+extra)


def yang(pad=1):
    # 0 and 28 GPa ticks at y=479 and y=22.5. Each cap expanded by pad px.
    return [Box(Q(t),(Q(479)-Q(a+b,2))*Q(56,913),(Q(b-a,2)+pad)*Q(56,913))
            for t,x,a,b in YANG_PIXELS]


def diffbox(a,b):
    return Box(b.x-a.x,b.m-a.m,b.h+a.h)


def second(a,b,c):
    assert c.x-b.x==b.x-a.x
    return Box(b.x,a.m-2*b.m+c.m,a.h+2*b.h+c.h)


def slope(a,b):
    assert a.x<b.x
    return ((b.lo-a.hi)/(b.x-a.x),(b.hi-a.lo)/(b.x-a.x))


def line_window(data):
    # Smallest multiplier of all half-widths allowing a line, and slope interval
    # at multiplier one. Intercept and slope unrestricted in this diagnostic.
    pairs=list(combinations(data,2))
    p=[((b.m-a.m)/(b.x-a.x),(a.h+b.h)/(b.x-a.x)) for a,b in pairs]
    lam=max((s-t)/(u+v) for s,u in p for t,v in p)
    return lam,max(s-u for s,u in p),min(s+u for s,u in p)


def step(x):
    return max(Q(0),x)


def hinge_window(data,tau):
    """All d>=0 for G(x)=a+b*x+d*(x-tau)_+ with a,b>=0.

    Eliminate the intercept, then the pre-threshold slope by pairing lower
    with upper bounds. A None result denotes infeasibility, not a zero bound.
    """
    tau=Q(tau)
    lower=[(Q(0),Q(0))]
    upper=[]
    for y in data:
        if y.x>0:
            upper.append((y.hi/y.x,step(y.x-tau)/y.x))
        else:
            assert y.x==0 and tau>=0 and y.hi>=0
    for a,b in combinations(data,2):
        lo,hi=slope(a,b)
        r=(step(b.x-tau)-step(a.x-tau))/(b.x-a.x)
        lower.append((lo,r))
        upper.append((hi,r))
    dmin=Q(0)
    dmax=None
    for l,r in lower:
        for u,s in upper:
            # l-d*r <= u-d*s
            if s>r:
                d=(u-l)/(s-r)
                dmax=d if dmax is None else min(dmax,d)
            elif s<r:
                dmin=max(dmin,(u-l)/(s-r))
            elif l>u:
                return None
    if dmax is not None and dmin>dmax:
        return None
    return dmin,dmax


def local_share(data):
    """Sharp largest d/(b+d) for the five-point window and tau=20."""
    a,_,_,b,c=data
    assert [v.x for v in data]==[15,18,20,22,26]
    right=(c.hi-b.lo)/4
    g20=b.lo-2*right
    left=(g20-a.hi)/5
    assert right>=left>=0
    d=right-left
    assert all(p.allows(g20+left*(p.x-20)+d*step(p.x-20)) for p in data)
    assert hinge_window(data,20)[1]==d
    return g20,left,right,d,d/right


def contrast(t,dv=Q("0.02")):
    # K-5G/3=M_L-3G. Also test the sign via velocities alone, independent
    # of density. Never combine these two derived data as independent trials.
    vl,vt,rho,l,hl,g,hg=YUN[t]
    c=Box(Q(t),(l-3*g)/10,(hl+3*hg)/10)
    dmin=((vl-dv)/(vt+dv))**2-3
    dmax=((vl+dv)/(vt-dv))**2-3
    # If G,K are common-frequency isotropic moduli and bridge response
    # satisfies K_B=5G_B/3, the nonnegative remainder's minimum fraction
    # is measured w.r.t. total K when c>0 or total G when c<0.
    if dmin>0:
        part=("K",dmin/(dmin+Q(5,3)))
    elif dmax<0:
        part=("G",-Q(3,5)*dmax)
    else:
        part=("-",Q(0))
    return c,(dmin,dmax),part


def compatible(rows,formula):
    return all(b.allows(formula(b.x)) for b in rows)


def witnesses(data):
    """Check a line, a family of kinks, and two exact interpolants."""
    assert compatible(data,lambda t:Q("5.39")+Q(".17")*(t-20))
    # At each data point the expression is piecewise linear in tau. Its
    # endpoint/breakpoint values control the full closed interval [18,22].
    for tau in (18,20,22):
        assert compatible(data,lambda t:Q("5.39")+Q(".16")*(t-20)+
                          Q(".035")*(step(t-tau)-step(20-tau)))
    for t in [18,20,22]:
        u=t-20
        assert yun(t).m==Q("5.20")+Q(".11")*u+Q(".26")*step(u)
        assert yun(t).m==Q("5.20")+Q(".22")*u+Q(".065")*u**2+Q(".005")*u**3
    assert compatible(yang(0),lambda t:Q("3.65")+Q(".096")*t+
                      Q(".284")*step(t-Q(100,3)))


def nums(*vv):
    return " ".join("NA" if x is None else f"{float(x):.6f}" for x in vv)


def main():
    y=[yun(t) for t in YUN]
    sample=y[1:6]
    witnesses(sample)
    print("Yun 297 K. t, G, half-width, cL-3G (lo,hi), (vL/vT)^2-3 (lo,hi), remainder")
    for p in y:
        c,dd,(kind,r)=contrast(p.x)
        print(int(p.x),nums(p.m,p.h,c.lo,c.hi,*dd),kind,nums(r))
    inc=diffbox(yun(20),yun(22))
    sec=second(yun(18),yun(20),yun(22))
    print("20 -> 22: centre, min, max",nums(inc.m,inc.lo,inc.hi))
    print("18,20,22: D2 centre, min, max, lambda",nums(sec.m,sec.lo,sec.hi,sec.m/sec.h))
    for a,b in [(2,5),(1,6),(0,6),(1,7)]:
        data=y[a:b]
        print("window",y[a].x,y[b-1].x,"line scale, slope lo/hi",nums(*line_window(data)),
              "d window at 20",hinge_window(data,20))
    for extra in (0,Q(".01")):
        print("extra",extra,"G20, b, b+d, d, d/(b+d)",
              nums(*local_share([yun(p.x,extra=extra) for p in sample])))
    print("Yang 20 deg C. t, G, augmented bounds (1 px per cap)")
    z=yang()
    for p in z:
        print(nums(p.x,p.m,p.lo,p.hi))
    print("Yang t<=100/3: line multiplier and bounds",nums(*line_window(z[:5])))
    print("Yang all: kink d at 20",hinge_window(z,20),
          "kink d at 100/3",hinge_window(z,Q(100,3)))
    print("Yang slope upper from 20 to 100/3, lower from 36 to 42",
          nums(slope(z[2],z[4])[1],slope(z[5],z[8])[0]))


if __name__=="__main__":
    main()
