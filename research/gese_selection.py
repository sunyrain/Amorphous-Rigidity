"""Reproduce GESE_SELECTION.md with integers and fractions (Python 3.9+).

Default mode is offline and uses only the standard library. It checks the
interval arguments and exact lower witnesses. The optional --source accepts
the open XML of Rowlands et al., Frontiers in Materials (2019), Table 1.
The structural analysis here is conditional on ENSEMBLE.md, not a fit of a
glass-transition composition. The measured error bars are sensitivity inputs.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import xml.etree.ElementTree as ET

if __package__:
    from . import chain_ensemble as ce
    from .gese9 import NMR
else:
    import chain_ensemble as ce
    from gese9 import NMR

# Original table and method. No HTML scraper or third-party data needed.
ROWLANDS = "https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2019.00133/xml/nlm"
XML_SHA = "6dc666e8db462136f152644ee33989927028265f06e58ad3b350d6bc5b87f418"
# Nominal Ge at.%, (central q, fraction of all Se).
OBS = {t:Q(m,1000) for t,_,_,_,m in NMR}
ALL = tuple(OBS)
SIX = ALL[1:]
EPS = Q(".055")
HALF = Q(1,2)
MAX_PHI = Q(1,4)

# At fixed phi the critical q20 lies between these two endpoints.
# The lower endpoint has strictly negative Phi for every nonzero solution.
# The upper endpoint has a positive solution. Verified without a root search.
ROWS = ((".05",".270833",".270834"),
        (".07",".295184",".295185"),
        (".08",".305543",".305544"),
        (".11",".331995",".331996"),
        ("1/9",".332872",".332873"))
# At fixed q the lower bound on phi is on the giant side.
COLUMNS = ((".292",".067111",".067112"),
           (".325",".101412",".101413"),
           (".347",".130104",".130105"),
           (".402",".225614",".225615"))


def verify_xml(path):
    raw=Path(path).read_bytes()
    if sha256(raw).hexdigest()!=XML_SHA:
        raise ValueError("Use the archived Rowlands NLM XML specified in the script")
    root=ET.fromstring(raw)
    def array(table):
        node=root.find(".//table-wrap[@id='"+table+"']")
        return [["".join(c.itertext()) for c in row.iter("td")] for row in node.iter("tr")]
    one,two=array("T1"),array("T2")
    assert one[4][0]=="GeSe3" and one[4][-4:]==["3.04(3)","0.16(5)","3.57(2)","3.2(1)"]
    assert one[7][0]=="GeSe4" and one[7][-2:]==["3.58(2)","2.5(2)"]
    assert two[8][0]=="GeSe3" and two[8][6]=="0.70(2)"
    assert two[12][0]=="GeSe4" and [two[i][6] for i in (13,14)]==["0.90(2)","0.91(2)"]
    body=" ".join("".join(p.itertext()) for p in root.iter("p"))
    for s in ["prepared from the GeSe4 samples","0.2496(3) Ge","0.1998(3) Ge",
              "1,027 K","928 K","0.08(3) for GeSe4"]:
        assert s in body,s
    return True


def constants(t):
    """z=1-a, c=2a-1, a=2*x/(1-x), x=t/100."""
    a=Q(2*t,100-t)
    return 1-a,2*a-1


def preference(t,q,phi):
    """Lower or upper preference at the indicated q. May be <0 outside support."""
    z,c=constants(t)
    assert 0<=q<z
    return q*(q+c-phi)/(z-q)**2


def required(t,q):
    """Intercept and slope in phi of lambda(t,q,phi)."""
    z,c=constants(t)
    assert 0<=q<z
    slope=q/(z-q)**2
    return ((q+c)*slope,-slope,t)


def region(ts=SIX,eps=EPS):
    """Closure of the parameter polygon for the data used here.

    Return projected phi interval and affine lower, upper bounds on lambda.
    Endpoints with lambda=0 or phi=x_min/(1-x_min) require separate care.
    """
    lows=[(Q(0),Q(0),0)]
    highs=[]
    left,right=Q(0),min(Q(t,100-t) for t in ts)
    for t in ts:
        lo,hi=OBS[t]-eps,OBS[t]+eps
        z,_=constants(t)
        if lo>=z or hi<=0:
            return Q(1),Q(0),lows,highs
        if lo>0:
            lows.append(required(t,lo))
        if hi<z:
            highs.append(required(t,hi))
    for a,b,_ in lows:
        for c,d,_ in highs:
            if d>b:
                left=max(left,(a-c)/(d-b))
            elif d<b:
                right=min(right,(a-c)/(d-b))
            elif a>c:
                return Q(1),Q(0),lows,highs
    return left,right,lows,highs


def window(phi,lows,highs):
    return max((a+b*phi,t) for a,b,t in lows),min((a+b*phi,t) for a,b,t in highs)


def admissible(ts,eps,phi,lam):
    a,b,lo,hi=region(ts,eps)
    return (a<=phi<=b and phi<min(Q(t,100-t) for t in ts) and lam>0 and
            window(phi,lo,hi)[0][0]<=lam<=window(phi,lo,hi)[1][0])


def qbounds(t,phi,lam):
    """Outward dyadic bracket. Allows closure at the disjoint-dimer boundary."""
    assert lam>0 and 0<=phi<=Q(t,100-t)
    return ce.predicted_q(Q(t,100),lam,phi)


def excess(q,phi,k):
    """E[(W-k)_+] at 20% Ge."""
    assert 0<=k<=4 and 0<=phi<q<HALF
    return 4-k-(1-(2*q)**(4-k))/(1-2*phi)


def law(q,phi):
    assert 0<=phi<q<HALF
    return ce.weight_law(1-2*q,ce.bias(phi,q))


@lru_cache(None)
def lower(q,phi):
    """Certified positive lower bound on beta, or zero if the test is inconclusive."""
    assert phi<=MAX_PHI
    easy=2*excess(q,phi,0)-6
    if easy>0:
        return easy
    try:
        return max(Q(0),ce.witness(law(q,phi))[0])
    except ValueError:
        return Q(0)


@lru_cache(None)
def small(q,phi):
    """Strict all-roots exclusion, including exact zero-surplus nonzero roots.

    all_roots with a target drops only strictly negative surplus boxes, small
    boxes below the analytic 1/12 bound, empty boxes, or the zero singleton.
    """
    w=law(q,phi)
    return ce.all_roots(w,w,target=(ce.ZERO,ce.ZERO))


def is_large(phi,lam):
    """A lower dyadic q and convex comparison give a sufficient certificate."""
    q,_=qbounds(20,phi,lam)
    return lower(q,phi)


def is_small(phi,lam):
    _,q=qbounds(20,phi,lam)
    return small(q,phi)


def giant_size():
    """Universal first-moment estimate; works for all weights <=4."""
    def H(y,upper):
        return -sum(x*ce.log_bound(x)[int(not upper)] for x in (y,1-y))
    y=Q(".07")
    bound=H(y,True)+4*y*H(Q(3,4),True)-2*H(3*y/4,False)
    assert bound<Q("-.0005303")
    return bound


def crosscheck():
    for row in ROWS:
        phi,l,h=map(Q,row)
        assert small(l,phi) and lower(h,phi)>0
    for row in COLUMNS:
        q,l,h=map(Q,row)
        assert small(q,h) and lower(q,l)>0
    # q25>=0.154, constant lambda and phi. Change only the allowed phi cap.
    for phi in [Q(".084354"),Q(".084355")]:
        lam=preference(25,Q(".154"),phi)
        assert admissible(SIX,EPS,phi,lam)
        if phi==Q(".084354"):
            assert is_large(phi,lam)>0
        else:
            assert is_small(phi,lam)
    # At phi=1/9 the empirical 10% scan reaches the geometric boundary.
    # Use it only as a bound. The small-side witness is strictly interior.
    p=Q(1,9)
    lam=preference(30,Q(".041825"),p)
    assert is_large(p,lam)>0
    phi=p-Q(1,10**8)
    lam=preference(30,Q(".041824"),phi)
    assert admissible(SIX,Q(".037176"),phi,lam) and is_small(phi,lam)
    assert admissible(SIX,Q(".037175"),Q(".08"),Q(4))
    # Joint compatibility of all observations within stated eps is not
    # automatic. Test both sign brackets for the minimum common half-width.
    for ts,lo,hi in [(ALL,".037236",".037237"),(SIX,".020857",".020858")]:
        a,b,_,_=region(ts,Q(lo))
        assert a>b
        a,b,_,_=region(ts,Q(hi))
        assert a<b
    a,b,ls,hs=region(ALL,EPS)
    (lam,t),(u,s)=window(b,ls,hs)
    assert (a,t,s)==(0,25,5) and lam==u and b<Q(".036297")
    assert is_large(b,lam)>0
    return b,lam


# Sufficient tests from the two separate NDIS scans. C only counts distinct
# Ge pairs joined by one corner bridge. T includes edge-sharing pairs once.
PEAKS = (("C20","1.81"),("T20","2.32"),("C25","2.45"),("T25","2.73"))


def counts(t,phi,q):
    z,c=constants(t)
    r=Q(100-t,t)
    corner=2*r*(q+c-phi)
    edge=r*phi
    return corner,edge,corner+edge


def cover(tag,target,limit=MAX_PHI):
    """Cover all phi in [0,limit], proving beta>0 for a lower peak bound.

    A branch not certified at its pessimistic parameter corner is split;
    accepted boxes meet at closed endpoints. No floating-point decisions.
    """
    assert tag in {name for name,_ in PEAKS}
    t=int(tag[1:])
    r=Q(100-t,t)
    z,c=constants(t)
    a=1 if tag[0]=="C" else HALF
    stack=[(Q(0),limit)]
    ok=[]
    while stack:
        left,right=stack.pop()
        q=target/(2*r)-c+a*left
        if q>=z:
            ok.append((left,right))
            continue
        if t==25:
            # At fixed phi, preference increases with q in the admissible
            # region. Evaluate at the target. Bound its factors separately.
            lam=q*(target/(2*r)-(1-a)*right)/(z-q)**2
            q=qbounds(20,right,lam)[0]
        if right<q and lower(q,right)>0:
            ok.append((left,right))
            continue
        if right-left<Q(1,10**7):
            raise ValueError("could not prove this peak bound")
        m=(left+right)/2
        stack.extend([(m,right),(left,m)])
    assert ok[0][0]==0 and ok[-1][-1]==limit
    assert all(x[1]==y[0] for x,y in zip(ok,ok[1:]))
    return len(ok)



def corner_low(target=Q(".22")):
    """No giant for a small CS fraction of *all Se*, given 5-11% ES."""
    stack=[(Q(".05"),Q(".11"))]
    count=0
    while stack:
        l,h=stack.pop()
        if lower(target+h,l)>0:
            if h-l<Q(1,10**6):
                raise ValueError("cannot certify the corner fraction")
            m=(l+h)/2
            stack.extend([(l,m),(m,h)])
        else:
            # Essential: failure of a positive witness alone is inconclusive.
            assert small(target+h,l)
            count+=1
    return count



def next_shell(t,q):
    """Fractions of all Se with two Se neighbours, 0/1/2 Ge one step out."""
    z,_=constants(t)
    p=1-q/z
    return q*(1-p)**2,2*q*p*(1-p),q*p**2


def ge4(phi,q):
    """Fraction of Ge with four distinct Ge partners via single-Se paths."""
    return (1-4*phi)*((q-phi)/(HALF-phi))**4


def ge4_cover(large=True):
    """Global 6% upper-side condition, and 4.5% lower-side condition
    given a 5-11% ES share. Work with fourth powers of rational numbers.
    """
    target=Q(".06" if large else ".045")
    stack=[(Q(0),(1-target)/4)] if large else [(Q(".05"),Q(".11"))]
    count=0
    while stack:
        l,h=stack.pop()
        # q at the target increases with phi throughout the feasible range.
        p=l if large else h
        a,b=p,HALF
        for _ in range(27):
            m=(a+b)/2
            if ge4(p,m)<target:
                a=m
            else:
                b=m
        assert ge4(p,a)<=target<=ge4(p,b)
        if large and h<a and lower(a,h)>0:
            count+=1
            continue
        if not large and not lower(b,l):
            assert small(b,l)
            count+=1
            continue
        if h-l<Q(1,10**6):
            raise ValueError("unable to certify Ge four-partner bound")
        m=(l+h)/2
        stack.extend([(l,m),(m,h)])
    return count


def lower_examples():
    """These strictly subcritical points show the peak tests are nearly tight."""
    result={}
    for tag,p,q,threshold in [
        ("C20",".08",".30554","1.80"), ("T20",".22",".39927","2.31"),
        ("C25",".05",".27083","2.44"), ("T25",".17",".37255","2.72")]:
        t=int(tag[1:])
        phi,q=Q(p),Q(q)
        assert small(q,phi)
        low=qbounds(t,phi,ce.bias(phi,q))[0]
        v=counts(t,phi,low)[0 if tag[0]=="C" else 2]
        assert v>Q(threshold)
        result[tag]=v
    return result


# Fig. 3 is a plotted spectrum, not a quantitative decomposition. Recompute
# diagnostics only on request. No raster or raw NMR spectrum is redistributed.
def digitize(path):
    import pymupdf
    if __package__:
        from .gese9 import NMR_DIGEST
    else:
        from gese9 import NMR_DIGEST
    raw=Path(path).read_bytes()
    if sha256(raw).hexdigest()!=NMR_DIGEST:
        raise ValueError("Expected the Kaseman et al. (2013) author PDF")
    with pymupdf.open(stream=raw,filetype="pdf") as doc:
        def raster(page,dim):
            obj,=[o[0] for o in doc[page-1].get_images() if o[2:4]==dim]
            return pymupdf.Pixmap(doc,obj)
        fig=raster(3,(662,711))
        five=raster(4,(3536,2865))
    assert fig.n==3 and five.n==1
    rgb=fig.samples
    def pixel(x,y):
        k=(662*y+x)*3
        return rgb[k:k+3]
    ticks=[i for i in range(662) if max(pixel(i,624))<150]
    assert ticks==[33+66*j+d for j in range(10) for d in range(2)]
    # Fig. 5 is encoded as a stencil. Origin at the top.
    data=five.samples
    def check_mark(x,y):
        cols=[j for j in range(y-54,y+55)
              if sum(data[3536*j+i]>110 for i in range(x-25,x+26))>=30]
        mid=Q(sum(cols),len(cols))
        assert abs(mid-y)<2
        return 860-80*(mid-154)/(2489-154)
    for y in (154,2489):
        assert data[3536*y+431]>110
    assert 812<check_mark(2608,1525)<814
    assert 794<check_mark(3223,2050)<796
    out={20:{},25:{}}
    for x in range(2,660):
        acc={t:[0,0] for t in out}
        for y in range(216 if x<462 else 522,566):
            r,g,b=pixel(x,y)
            if r>230 and b>230 and abs(r-b)<10 and r-g>24:
                t,d=20,r-g
            elif r>b+20 and abs(r-g)<6 and abs(2*r-b-255)<15:
                t,d=25,r-b
            else:
                continue
            acc[t][0]+=d*y
            acc[t][1]+=d
        for t,(s,w) in acc.items():
            if w:
                out[t][x]=Q(s,w)
    # Remove isolated colour-mixture spikes only when both neighbouring
    # columns are present and agree to within 4 pixels.
    for t,obs in out.items():
        bad=[i for i,v in obs.items() if i-1 in obs and i+1 in obs and
             abs(obs[i-1]-obs[i+1])<=4 and abs(2*v-obs[i-1]-obs[i+1])>12]
        assert bad==([242,248] if t==25 else [])
        for i in bad:
            del obs[i]
    return out


def trace_box(obs):
    """Printed range, conservative boxes per column for reading sensitivity.

    ±1 pixel on resolved lines, and a maximum 7 pixels of vertical change
    per horizontal pixel through unresolved crossings; no extrapolation.
    """
    keys=sorted(i for i in obs if 163<=i<=457)
    assert keys[0]==163 and keys[-1]==457
    h={}
    gaps=[]
    for i,j in zip(keys,keys[1:]):
        assert abs(obs[i]-obs[j])<=7*(j-i)
        gaps.append(j-i-1)
        for x in range(i,j+1):
            y=(obs[i]*(j-x)+obs[j]*(x-i))/(j-i)
            lo=max(obs[i]-7*(x-i),obs[j]-7*(j-x))-1
            hi=min(obs[i]+7*(x-i),obs[j]+7*(j-x))+1
            h[x]=(max(0,543-hi),max(0,Q("545.5")-y),max(0,548-lo))
    assert len(h)==295 and all(l<=m<=u for l,m,u in h.values())
    return h,sum(gaps),max(gaps)


def trace_stats(obs):
    h,gaps,longest=trace_box(obs)
    # Rectangular quadrature; tick-centre calibration x0=495.5±0.5.
    # x=363 is the only ambiguous column for a 400 ppm cut.
    ratios=[]
    for k,x0 in enumerate((Q(496),Q("495.5"),Q(495))):
        low=sum(v[k] for x,v in h.items() if x>=x0-132)
        other=sum(v[2-k] for x,v in h.items() if x<x0-132)
        ratios.append(low/(low+other))
    mu=sum((Q("495.5")-x)*v[1] for x,v in h.items())/(Q(".33")*sum(v[1] for v in h.values()))
    def moment(side):
        # Sign of max/min sum((delta-centre)*height). Independent columns
        # give a conservative bound even if baseline shifts are shared.
        a,b=Q(0),Q(1100)
        x0=495+side
        for _ in range(16):
            m=(a+b)/2
            v=sum((x0-x-Q(".33")*m)*z[2*int((x0-x>Q(".33")*m)==side)]
                  for x,z in h.items())
            if v>0:
                a=m
            else:
                b=m
        return (a,b)[side]
    return gaps,longest,ratios,(moment(0),mu,moment(1))


def projected_cap(t,r=Q(1),alpha=HALF):
    """Max 400-ppm low-wing contribution of CS if the proof has no giant."""
    assert t in (20,25) and r>=1 and 0<=alpha<=1
    C=Q(dict(PEAKS)["C"+str(t)])
    c=C*t/(2*(100-t))
    return alpha*r*c/(1+(r-1)*c)


# Rounded outward summaries, checked on demand against the author's raster.
# t, missing columns, longest gap, low-end wing %, centre %, high-end %,
# centroid lower/nominal/upper ppm. Fractions below are proportions.
FIG3={
    20:(31,9,(".17563",".19044",".21361"),("556.84","567.62","577.46")),
    25:(53,21,(".25775",".27881",".31004"),("493.26","506.57","519.00")),
}


def verify_nmr(path):
    for t,obs in digitize(path).items():
        gaps,longest,a,m=trace_stats(obs)
        g,l,ra,rm=FIG3[t]
        assert (gaps,longest)==(g,l)
        for expected,actual,step in [(ra,a,Q(".00001")),(rm,m,Q(".01"))]:
            lo,centre,hi=map(Q,expected)
            assert 0<=actual[0]-lo<step and 0<=hi-actual[2]<step
            assert abs(actual[1]-centre)<step/2
    return True


def marker_check(t):
    """Lower centroid under illustrative calibration; no rigid fraction estimate."""
    assert t in (20,25)
    qc=OBS[t]-EPS
    smin=Q(805 if t==20 else 788)
    a=Q(2*t,100-t)
    cmax=Q(dict(PEAKS)["C"+str(t)])*a/4
    base=700-300*a
    # Even when all bridges are corner-sharing (phi=0), and under no giant.
    unrestricted=base+(smin-700)*qc
    small_only=base+(smin-700)*qc+200*(2*a-1+qc-cmax)
    return unrestricted,small_only


def sensitivity():
    # q25 and an explicit upper bound on the 25% ES share.
    cap=Q(".07")
    lam=preference(25,Q(".154"),cap)
    assert 0<Q(".21")*Q(2499,7501)<cap
    assert is_large(Q(".087"),lam)>0
    assert is_small(Q(".0871"),lam)
    # A 20% reduction of preference from 25% is still compatible with
    # a giant, and 0.793 is also sufficient at the tested phi cap.
    assert is_large(cap,lam*Q(".793"))>0
    assert is_small(cap,lam*Q(".792"))
    # Sensitivity of C and T to the small positive part of the Ge offset
    # in the 19.98(3)% sample, conditional on fixed lambda and phi.
    assert 8*(2*Q(2001,7999)-HALF)/HALF<Q(".0051")
    for label,phi,q in ce.CASES:
        if label in ("A","B"):
            fixed=ce.bias(phi,q)
            assert admissible(SIX,EPS,phi,fixed)
            assert admissible((5,),EPS,Q(".01"),fixed)
    return lam


def display(*values):
    return " ".join(f"{float(z):.8f}" for z in values)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=Path,help=ROWLANDS)
    ap.add_argument("--nmr-source",type=Path,help="Kaseman et al. (2013), optional PyMuPDF")
    args=ap.parse_args()
    if args.source:
        assert verify_xml(args.source)
    if args.nmr_source:
        assert verify_nmr(args.nmr_source)
    print("Upper bound on the entropy exponent, y=0.07:",display(giant_size()))
    cap,lam=crosscheck()
    print("All seven q, maximum phi and minimum preference:",display(cap,lam))
    print("SIX at a 7% ES cap, minimum preference:",display(sensitivity()))
    print("critical q20, then critical q25/q30 for each fixed phi")
    for row in ROWS:
        p,l,h=map(Q,row)
        endpoints=[]
        for t in (25,30):
            endpoints.extend(qbounds(t,p,ce.bias(p,q))[i] for i,q in enumerate((l,h)))
        print(display(p,l,h,*endpoints))
    print("q20, critical phi interval")
    for row in COLUMNS:
        print(display(*map(Q,row)))
    print("Universal peak bounds and counts of intervals; subcritical witness")
    print("No giant for CS <= .22, phi in [.05,.11]. Intervals:",corner_low())
    print("Four distinct Ge partners, intervals:",ge4_cover(),ge4_cover(False))
    print("Ge four-partner mass and 0/1/2 Ge next-shell SSS masses for A and B")
    for p in [Q(".05"),Q(".11")]:
        print(display(p,ge4(p,Q(".325")),*next_shell(20,Q(".325"))))
    examples=lower_examples()
    for tag,z in PEAKS:
        print(tag,z,cover(tag,Q(z)),display(examples[tag]))
    for tag,z,p in [("T20","2.22",".11"),("T25","2.65",".07")]:
        print(tag,z,"cap",p,"intervals",cover(tag,Q(z),Q(p)))
    print("Model, nominal t, C E T, number of distinct length-two chain partners")
    for label,phi,q in ce.CASES:
        lam=ce.bias(phi,q)
        for t in (20,25):
            v=qbounds(t,phi,lam)[0]
            z,_=constants(t)
            two=2*Q(100-t,t)*z*(1-v/z)**2
            print(label,t,display(*counts(t,phi,v),two))
    print("Fig. 3, conditional minimum spill-in for R=1/1.1, centroid checks")
    for t in (20,25):
        area=Q(FIG3[t][2][0])
        print(t,display(area-projected_cap(t),area-projected_cap(t,Q("1.1")),
                        *marker_check(t)))


if __name__=="__main__":
    main()
