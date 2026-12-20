"""Certified bounds for ENSEMBLE.md.  Python 3.9+, standard library only.

All decisions use integers or Fractions.  Decimal displays are not certificates.
The signs of log bounds in the pairing estimates use a bounded series.
"""
from fractions import Fraction as Q
from math import lcm
from functools import lru_cache
from itertools import product


S = 10**23  # outward rounding grid for the message tails
ZERO = (0,)*4
ONE = (S,)*4


def bias(phi, q20):
    """Fixed preference for a one-Se free chain from q at x=1/5."""
    if q20 is None:
        return Q(1)
    return (q20-phi)*q20 / (Q(1, 2)-q20)**2


def mean(p, b):
    return 1+(1-p)/(p*(1-p+b*p))


def composition(p, b, phi):
    mu = mean(p,b)
    return (1-phi+phi*mu)/(1-phi+(2+phi)*mu)


def invert(x,b,phi,steps=84):
    """Rational bracket for the chemical p from x."""
    if not phi/(1+phi) <= x < Q(1,3):
        raise ValueError("disjoint dimers impossible or no long chains")
    lo,hi=Q(0),Q(1)
    for _ in range(steps):
        m=(lo+hi)/2
        if composition(m,b,phi)<x:
            lo=m
        else:
            hi=m
    return lo,hi


def predicted_q(x,b,phi):
    u,v=invert(x,b,phi)
    return tuple((1-2*x/(1-x))*(1-p) for p in (v,u))


def weight_law(p,b):
    """Integer pmf numerator and denominator, W=(5-length)_+."""
    z=1-p
    v=[w/(z+p*b) for w in [z**4,p*z**3,p*z**2,p*z,p*b]]
    den=lcm(*(i.denominator for i in v))
    ans=[int(i*den) for i in v]
    assert min(ans)>=0 and sum(ans)==den
    return tuple(ans),den


def law_real(w):
    return tuple(Q(k,w[1]) for k in w[0])


# Input p brackets are checked below, without consulting a numerical optimizer.
# For each case the four final integers give a small fixed-point box centre.
BRACKETS = {
    Q(1):             ('0.47729101929962', (897995,814317,668606,422130)),
    Q(120409,23409):  ('0.24136787229712', (779070,708125,591566,479284)),
    Q(30883,7803):    ('0.27677341888635', (797403,721367,602413,474823)),
    Q(143,49):        ('0.31988894563638', (819762,738977,615767,467879)),
    Q(559,245):       ('0.35574796019918', (838247,754769,627104,460540)),
}
CASES = (
    ("U",Q(0),None),
    ("D",Q('.08'),None),
    ("N",Q(0),Q('.347')),
    ("DN",Q('.08'),Q('.347')),
    ("A",Q('.05'),Q('.325')),
    ("B",Q('.11'),Q('.325')),
)


def bracket(b):
    p=Q(BRACKETS[b][0])
    return p,p+Q(1,10**14)


def window(b):
    u,v=bracket(b)
    return u-Q(1,10**8),v+Q(1,10**8)


def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def pmf(a):
    d=[i-j for i,j in zip((S,*a),(*a,0))]
    assert min(d)>=0
    return d


def tails(v):
    h=[0]
    for i in reversed(v):
        h.append(i+h[-1])
    return h[::-1]


def evaluate(a,w,cap=6):
    """Floor/ceil of T(a); two numerator terms of the surplus, scale S^4."""
    v,den=w
    dim=len(a)
    assert len(v)==dim+1 and dim<cap<=3*dim
    f=pmf(a)
    t=conv(conv(f,f),f)
    h=tails(t)
    g=[sum(v[j]*h[cap+i-j] for j in range(i,dim+1)) for i in range(1,dim+1)]
    val=sum(max(i-cap,0)*u for i,u in enumerate(conv(t,f)))
    penalty=2*sum(a[i]*h[cap-i] for i in range(dim))
    e=den*S**2
    return tuple(i//e for i in g),tuple(-(-i//e) for i in g),val,penalty


def all_roots(low_law,high_law,upper=Q(0),target=None,max_nodes=10000):
    """Cover every real fixed point for all intermediate stochastically ordered W.

    If target=None, prove Phi <= upper for every fixed point. Otherwise,
    every nonzero solution has Phi<0 or is in the supplied box. Splits
    share their midpoint: points between adjacent grid integers are never lost.
    """
    assert upper>=0
    stack=[(ZERO,ONE)]
    visited=0
    while stack:
        lo,hi=stack.pop()
        visited+=1
        if visited>max_nodes:
            raise ValueError("could not certify all roots within search budget")
        for _ in range(10):
            if hi[0]*12<S:   # nonzero fixed points have a1 >= 1/12
                break
            a,_,_,c=evaluate(lo,low_law)
            _,b,d,_=evaluate(hi,high_law)
            if d-c<0 or (target is None and (d-c)*upper.denominator<=upper.numerator*S**4):
                break
            if target and all(u<=x<=y<=v for u,v,x,y in zip(*target,lo,hi)):
                break
            ll=tuple(max(i,j) for i,j in zip(lo,a))
            hh=tuple(min(i,j) for i,j in zip(hi,b))
            if any(i>j for i,j in zip(ll,hh)):
                break
            lo,hi=ll,hh
        else:
            width,i=max((y-x,i) for i,(x,y) in enumerate(zip(lo,hi)))
            if width<=1:
                raise ValueError("need finer interval grid")
            mid=(lo[i]+hi[i])//2
            a=tuple(max(mid,x) if j<=i else x for j,x in enumerate(lo))
            b=tuple(min(mid,x) if j>=i else x for j,x in enumerate(hi))
            stack.extend([(lo,b),(a,hi)])
    return visited


def witness(w):
    """Return an invariant order interval with a rigorous surplus lower bound."""
    z=ONE
    for _ in range(210):
        _,q,_,_=evaluate(z,w)
        if q==z:
            break
        z=q
    for steps in (10,100,1000,10000,100000):
        lo=tuple(v-steps for v in z)
        if lo[-1]<0:
            break
        a,_,u,_=evaluate(lo,w)
        _,up,_,v=evaluate(z,w)
        if all(l<=r and b<=h for l,r,b,h in zip(lo,a,up,z)):
            return Q(u-v,S**4),lo,z
    raise ValueError("could not certify the positive branch")


def surplus_interval(w):
    try:
        lower,_,_=witness(w)
    except ValueError:
        lower=Q(0)
    upper=lower+Q(1,10**15) if lower>0 else Q(0)
    all_roots(w,w,upper)
    return max(lower,Q(0)),upper


def no_full_only_giant():
    """Bound 4 times the number of full edges via capacities 16,23."""
    w=(tuple([3]+[0]*15+[5]),8)
    a=(S,)*16
    for _ in range(27):
        a=evaluate(a,w,23)[1]
    # alpha_j <= 3 alpha_{j+7} + 3 alpha_1^2 forces alpha_1 >= 1/39.
    assert 39*a[0]<S
    return Q(a[0],S)


def high_branch(b):
    centre=BRACKETS[b][1]
    low=tuple((v-10)*(S//10**6) for v in centre)
    high=tuple((v+10)*(S//10**6) for v in centre)
    p,q=window(b)
    u,v=weight_law(p,b),weight_law(q,b)
    assert law_real(v)[4]<Q(5,8)
    visited=all_roots(u,v,target=(low,high))
    # Strict inclusion, uniform for the whole chemical window.
    assert all(i<j for i,j in zip(low,evaluate(low,u)[0]))
    assert all(i<j for i,j in zip(evaluate(high,v)[1],high))
    # l-infinity derivative bound. For a mass use tail upper minus next tail lower.
    ll,hh=pmf(low),pmf(high)
    L,H=tails(conv(ll,ll)),tails(conv(hh,hh))
    wl,wh=tails(law_real(u)),tails(law_real(v))
    J=max(sum(3*(wh[k]-wl[k+1])*Q(H[max(0,6+i-k-j)]-L[7+i-k-j],S**2)
              for k in range(i,5) for j in range(1,5)) for i in range(1,5))
    assert J<Q(9,10)
    lower=Q(tails(conv(conv(ll,ll),conv(ll,ll)))[7],S**4)
    upper=Q(tails(conv(conv(hh,hh),conv(hh,hh)))[6],S**4)
    assert lower>Q(865,1000)
    if b==1:
        assert lower>Q(949,1000)
    return visited,J,lower,upper


def certify_threshold(b):
    p,q=bracket(b)
    low,high=weight_law(p,b),weight_law(q,b)
    checked=all_roots(low,low)
    positive,_,_=witness(high)
    assert positive>0
    visits,J,lower,upper=high_branch(b)
    return checked,positive,visits,J,lower,upper


# Rows: y-low, y-high, a, u.  The final density is fixed by composition.
SINGLE = """
.000001 .0000047 .000001173 45.05
.0000047 .0000221 .000005506 30.61
.0000221 .0001041 .0000157 23.56
.0001041 .0004899 .00007372 16
.0004899 .0023048 .0003459 10.88
.0023048 .0108432 .001626 7.388
.0108432 .0510134 .005216 5.525
.0510134 .1106491 .02145 3.888
.1106491 .1629595 .04782 3.19
.1629595 .24 .0702 2.904
"""

# Rows: y-low, y-high, r-low, r-high, a, c, u, v. b=1.
DOUBLE = """
.24 .37 0 .0675 .3899 .1272 1.49 1.203
.24 .305 .0675 .135 .4174 .3796 1.666 1.359
.305 .37 .0675 .135 .5751 .4168 1.581 1.389
.37 .50 0 .0675 .6904 .1513 1.364 1.254
.37 .50 .0675 .135 1.011 .5273 1.465 1.468
"""


def rows(s):
    return [tuple(map(Q,line.split())) for line in s.strip().splitlines()]


def unit_log(x):
    """Bounds for ln(x), 1<=x<=2, by a rational positive series."""
    assert 1<=x<=2
    y=(x-1)/(x+1)
    n=12
    v=sum(2*y**(2*j+1)/(2*j+1) for j in range(n))
    return v,v+2*y**(2*n+1)/((2*n+1)*(1-y*y))


@lru_cache(None)
def log_bound(x):
    x=Q(x)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    x=x/Q(2)**k
    if x<1:
        k-=1
        x*=2
    a,b=unit_log(x)
    u,v=unit_log(Q(2))
    return a+min(k*u,k*v),b+max(k*u,k*v)


def exponent(labels,scales,total,tilts):
    upper=2*log_bound(total)[1]
    for y,a,u in zip(labels,scales,tilts):
        if y>0:
            upper+=y*(3*log_bound(y)[1]-4*log_bound(a)[0]-6*log_bound(u)[0])
    return upper


def pair_certificates():
    """Check rational parameters on 10 intervals and 5 rectangles."""
    def moment(t):
        # Upper chemical endpoint for t>=1; lower endpoint for the small cross-edge t.
        return max(sum(w*t**j for j,w in enumerate(law_real(
            weight_law(window(b)[int(t>=1)],b)))) for b in BRACKETS)
    end=Q('.000001')
    checks=[]
    for y0,y1,a,u in rows(SINGLE):
        assert y0==end<y1 and a>0 and u>=1
        end=y1
        P=1+2*a+a*a*moment(u)
        for y in (y0,y1):
            checks.append(exponent((y,1-y),(a,1),P,(u,1)))
    assert end==Q('.24')
    singles=max(checks)
    assert singles<0
    cells=rows(DOUBLE)
    xs=sorted({x for row in cells for x in row[:2]})
    rs=sorted({x for row in cells for x in row[2:4]})
    assert (xs[0],xs[-1],rs[0],rs[-1])==(end,Q('.5'),0,Q('.135'))
    for y,z in zip(xs,xs[1:]):
        for i,j in zip(rs,rs[1:]):
            assert any(l<=y<z<=h and p<=i<j<=q for l,h,p,q,*_ in cells)
    checks=[]
    t=Q(1,100000)
    for y0,y1,r0,r1,a,c,u,v in cells:
        assert a>0 and c>0 and u>=1 and v>=1
        P=a*a*moment(u)+moment(v)+c*c+2*(a+1)*c+2*a*moment(t)
        for y,r in product((y0,y1),(r0,r1)):
            checks.append(exponent((y,1-y-r,r),(a,1,c),P,(u,v,1)))
    doubles=max(checks)
    assert doubles<0
    return singles,doubles


def x20_densities(phi,q20):
    x=Q(1,5)
    b=bias(phi,q20)
    p=1-2*q20 if q20 else (1-2*phi)/(2*(1-phi))
    assert composition(p,b,phi)==x
    lo,hi=surplus_interval(weight_law(p,b))
    return tuple((1-x)*phi+(x-(1-x)*phi/2)*z for z in (lo,hi))


def histogram(p,b,phi):
    """Total probability of each length 1..5, plus P(length>5), over all chains."""
    x=composition(p,b,phi)
    shared=phi*(1-x)/(2*x)
    z=1-p
    v=[b*p,p*z,p*z*z,p*z**3,p*z**4,z**5]
    return tuple(shared*(i==0)+(1-shared)*w/(z+p*b) for i,w in enumerate(v))


def main():
    print("Upper exponents, single and double sets",*[float(i) for i in pair_certificates()])
    print("Full-only alpha1 after 27 steps",float(no_full_only_giant()))
    for b in BRACKETS:
        n,pos,m,J,lo,hi=certify_threshold(b)
        print("bias",b,"fixed point boxes",n,m,"positive witness >=",float(pos),
              "Jacobian <=",float(J),"fractions",float(lo),float(hi))
    for name,phi,q20 in CASES:
        b=bias(phi,q20)
        i,j=bracket(b)
        lo,hi=(composition(p,b,phi) for p in (i,j))
        print(name,"x_c",lo,hi,"approx",float((lo+hi)/2),"z_c",float(2+lo+hi),
              "f20",*[float(v) for v in x20_densities(phi,q20)])
        print("  q",*[round(float(predicted_q(Q(t,100),b,phi)[1]),6)
                       for t in (10,13,17,20,25,30)])


if __name__=="__main__":
    main()
