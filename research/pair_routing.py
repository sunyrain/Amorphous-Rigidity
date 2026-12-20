"""Two-point identical chemical laws with opposite three-dimensional elasticity.

Rational arithmetic checks all 12-bit word probabilities, not Monte Carlo.
Read PAIR_ROUTING.md for the infinite-sample argument.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import comb

if __package__:
    from . import composition_onset_series as cs
else:
    import composition_onset_series as cs

WORDS=tuple(product((0,1),repeat=12))
PAIRS=tuple(combinations(range(12),2))
# 10*d+s encodes the numbers of active direct sites and series sites.
def directions(word):
    return tuple(word[4*i:4*i+4]for i in range(3))


def tags(word):
    return tuple(10*sum(x[:2])+sum(x[2:]) for x in directions(word))


def grade3(word):
    """Return integer H and S weights with common normalization 96000."""
    assert sum(word)==3
    v=tags(word)
    pattern=tuple(sorted(v))
    c,M=400,2664
    if pattern==(0,0,21):
        low,delta=M,4*c
    elif pattern==(0,0,12):
        low,delta=4*c,-4*c
    elif pattern in ((0,1,2),(0,1,20)):
        j=word[4*v.index(1)+3]
        if pattern==(0,1,2):
            low,delta=2*c*j,2*c
        else:
            low,delta=M+4*c-2*c*j,-2*c
    elif pattern==(1,1,10):
        r=v.index(10)
        d=word[4*r+1]
        b,h=[word[4*i+3]for i in range(3)if i!=r]
        level=(b^d)+(h^d) if r<2 else 2*(b^h)
        low,delta=c*level,c
    elif pattern==(1,1,1):
        low,delta=3*c,-3*c
    elif pattern==(0,10,11):
        low,delta=1,0
    else:
        low,delta=0,0
    return low+delta,low


@lru_cache(None)
def conditional(N,k,hard):
    """Conditional law of the 12-bit cell given its total k."""
    assert N in (388,395)
    d={}
    for w in WORDS:
        if sum(w)!=k:
            continue
        p=tuple(sorted(tags(w)))
        if k==3:
            v=F(grade3(w)[0 if hard else 1],96000)
        elif k==1 and N==388:
            v=F(int(p==(0,0,10)),6)
        elif k==2 and N==388:
            v=F(int(p==(0,0,2)),3)
        elif k==2:
            v={(0,0,2):F(1,6),(0,10,10):F(1,24)}.get(p,F())
        elif k==4:
            v=F(int(p==(0,11,11)),48)
        else:
            raise ValueError(k)
        if v:d[w]=v
    assert sum(d.values())==1
    return d


# Bare weights before the common chemical activity z^k.
RULES={
    'fixed':(395,{3:F(1)}),
    'small':(388,{1:F(14,25),2:F(7,25),3:F(4,25)}),
    'window':(395,{2:F(1,1000),3:F(499,500),4:F(1,1000)}),
}


def law(name,hard,z=F(1),eps=F(0)):
    """Add an optional common product background, then tilt by z^k."""
    N,weights=RULES[name]
    assert z>0 and 0<=eps<=1
    q=F(N-380,60)
    ans=defaultdict(F)
    for k,m in weights.items():
        for w,p in conditional(N,k,hard).items():
            ans[w]+=(1-eps)*m*p*z**k
    if eps:
        for w in WORDS:
            k=sum(w)
            ans[w]+=eps*(z*q)**k*(1-q)**(12-k)
    Z=sum(ans.values())
    return Z,{w:p/Z for w,p in ans.items() if p}


def statistics(mu):
    single=[F(0)]*12
    double=[F(0)]*66
    local=Counter()
    total=Counter()
    occupied=Counter()
    for w,v in mu.items():
        assert v>0
        blocks=directions(w)
        local[tuple(map(sum,blocks))]+=v
        total[sum(w)]+=v
        occupied[tuple(map(cs.through,blocks))]+=v
        for i,b in enumerate(w):
            single[i]+=v*b
        for t,(i,j) in enumerate(PAIRS):
            double[t]+=v*w[i]*w[j]
    assert sum(total.values())==1
    # Cubic coordinate permutations are only needed for the open-edge masks.
    open_number=Counter()
    for g,v in occupied.items():
        open_number[sum(g)]+=v
    for g in product((0,1),repeat=3):
        assert comb(3,sum(g))*occupied[g]==open_number[sum(g)]
    return tuple(single),tuple(double),local,total,open_number


def match(mu,nu):
    assert Counter(mu.values())==Counter(nu.values())
    x,y=statistics(mu),statistics(nu)
    assert x[:4]==y[:4]
    return x[0],x[3],x[4],y[4]


def soft_test(occupied):
    """3m+2*sqrt(r)<1, using only rationals."""
    a=sum(k*v for k,v in occupied.items())
    r=sum(F(k*(k-1),6)*v for k,v in occupied.items())
    return a<1 and (1-a)**2>4*r


def hard_test(occupied):
    return occupied[0]==0 and occupied[2]+occupied[3]>0


def check(name,z=F(1),eps=F(0)):
    z0,m0=law(name,True,z,eps)
    z1,m1=law(name,False,z,eps)
    assert z0==z1
    first,k,h,s=match(m0,m1)
    N=RULES[name][0]
    mean=sum(first)
    if z==1:
        assert (76+mean)/N==F(1,5)
    if z==1 or N==395:
        assert set(first)=={mean/12}
    return (76+mean)/N,h,s


if __name__=='__main__':
    for k in (2,3,4):
        m=conditional(395,k,True)
        n=conditional(395,k,False)
        f,counts,h,s=match(m,n)
        print('k',k,'support',len(m),'one-site',set(f),'H',dict(h),'S',dict(s))
    print('K=3 grade multiplicities',sorted(Counter(grade3(w)[0] for w in WORDS if sum(w)==3).items()))
    for name in RULES:
        x,h,s=check(name)
        print(name,x,'H',dict(h),'S',dict(s))
        assert hard_test(h) and soft_test(s)
