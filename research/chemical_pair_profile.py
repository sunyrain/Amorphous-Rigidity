"""Uniform-in-orientation Ge-centred contact bounds for chemical_pair_budget.

Only integer arithmetic or Fraction is used for the assertions.  Lengths in A.
The nominal shell hypotheses are stated in CHEMICAL_PAIR_BUDGET.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, comb, factorial, lcm

A = F(47,8)
CHANNEL = ((355,13),(360,49),(395,22),(415,16))
UNIT = 10**7          # numerator for lower values
SCALE = 1000          # profile interpolation abscissae
START, END = 3400, 4650
DEG = 106             # cos Taylor lower bound, degree 2 mod 4


@lru_cache(None)
def numerator():
    """Polynomial r sum_b c_b P[A(r-b)], before orientational averaging."""
    assert DEG % 4 == 2
    p = [F(0)]*(DEG+2)
    for n in range(0, DEG+1, 2):
        val = (-1)**(n//2)*A**n*F(4**(n+4)-4*2**(n+4),8*factorial(n+4))
        for j in range(n+1):
            p[j+1] += val*comb(n,j)*F(
                sum(c*(-b)**(n-j) for b,c in CHANNEL),100**(n-j+1))
    return tuple(p)


def moment(n, radius):
    """Even projection moment of the difference of two uniform solid balls."""
    assert n>=0 and n%2==0
    return F(9*2**(n+3),(n+1)*(n+3)*(n+4)*(n+6))*radius**n


@lru_cache(None)
def polynomial(radius):
    """Integer Horner evaluation of r g_R(r) at r = j / SCALE."""
    p = numerator()
    m = {n:moment(n,radius) for n in range(0,len(p),2)}
    t = [sum(p[k]*comb(k,j)*m[k-j] for k in range(j,len(p),2))
         / SCALE**j for j in range(len(p))]
    d = lcm(*(x.denominator for x in t))
    a = tuple(x.numerator*(d//x.denominator) for x in reversed(t))
    return d,a


def contact(j, poly):
    d,a = poly
    val = 0
    for c in a:
        val = val*j+c
    return max(0,val*(SCALE*UNIT)//(d*j))


class Minimum:
    """Immutable integer sparse table for intervals of profile grid points."""
    def __init__(self,x):
        rows = [x]
        k = 1
        while 2*k <= len(x):
            a = rows[-1]
            rows.append([min(l,r) for l,r in zip(a,a[k:])])
            k *= 2
        self.rows=rows

    def __call__(self,l,r):
        if l<START or r>END:
            return 0
        assert l<=r
        j=(r-l+1).bit_length()-1
        v=self.rows[j]
        return min(v[l-START],v[r-START+1-(1<<j)])


@lru_cache(None)
def profile(i):
    """Lower values at ball radius i / 100, i in 0..12."""
    p = polynomial(F(i,100))
    return Minimum([contact(j,p) for j in range(START,END+1)])


def sqrt_bound(f, scale):
    k = isqrt((f.numerator*scale**2)//f.denominator)
    return k,k+1


def cosine_boxes(n):
    """For y=cos(psi) in [1/2,1], bound -cos(120deg-psi)."""
    assert n%2==0
    def v(j):
        s,t = sqrt_bound(F(3*(n*n-j*j)),10**6)
        w=j*10**6
        return (w-t)//2, (w-s+1)//2
    for i in range(n//2,n):
        yield i*10**6,(i+1)*10**6,v(i)[0],v(i+1)[1]


def bracket(p,q,unit):
    """Bounds on 1000 sqrt(t/unit), for p<=t<=q."""
    assert p>=0
    return isqrt((p*SCALE*SCALE)//unit), isqrt((q*SCALE*SCALE)//unit)+1


@lru_cache(None)
def terminal_ranges(d0=3550,d1=3610,eta=30,ny=2000):
    """Integer enclosing intervals at each cell of (d,cos psi).

    The Ge partner is at d. Two further Se distances are tested with eta in
    units of 0.001 A. All values used to generate a bracket are rational.
    """
    assert d0>=3500 and d1<=3650
    L=F(237,100)
    boxes=tuple(cosine_boxes(ny))
    a=10**9
    b=ny*10**6
    def at(j):
        d=F(j,SCALE)
        B=L*L+4*d*d/3
        C2=8*d*d*(4*L*L-d*d)/9
        lo,hi=sqrt_bound(C2,a)
        return int(a*B),int(a*B)+1,lo,hi
    result=[]
    for j in range(d0,d1):
        lo,_,_,c1=at(j)
        _,hi,c0,_=at(j+1)
        # B increases and C decreases on this d interval.
        for x,y,p,q in boxes:
            first=bracket(lo*b-c1*y,hi*b-c0*x,a*b)
            second=bracket(lo*b+min(c0*p,c1*p),
                           hi*b+max(c0*q,c1*q),a*b)
            result.append((j,j+1,first[0]-eta,first[1]+eta,
                           second[0]-eta,second[1]+eta))
    return tuple(result)


@lru_cache(None)
def focused():
    """All R in [0,.12], independently for each arm but common within its group."""
    boxes=terminal_ranges()
    rows=[]
    for i in range(13):
        p=profile(i)
        mixed=p(3540,3600)
        cs=min(p(a,b)+p(c,d)+p(e,f) for a,b,c,d,e,f in boxes)
        rows.append((F(mixed,UNIT),F(cs,UNIT)))
    # For U=X-Y with X,Y independent uniform unit balls, E|U|^2=6/5.
    # On radii >= 3.40-.24, second directional derivatives <= 47.
    assert A*A*F(4,3)<47
    assert 7/(F('3.4')-F('.24'))<47
    assert A*A*F(4,3)<49
    error=F(47,8)*(F(1,SCALE)**2 + F(6,5)*F(1,100)**2)
    mc=min(x[0] for x in rows)-error
    sc=min(x[1] for x in rows)-3*error
    return mc,sc,tuple(rows)


if __name__=='__main__':
    a,b,rows=focused()
    print('Per-R lower grid sums', [(round(float(x),6),round(float(y),6))
                                   for x,y in rows])
    print('Mixed, ordinary CS',float(a),float(b))
