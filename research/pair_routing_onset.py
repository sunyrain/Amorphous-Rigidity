"""All site insertion thresholds continuous. Exact one-out rigidity onset.

The formulas are rational checks, not percolation simulations. See
ROUTING_ONSET.md for the critical tree, variational and composition arguments.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import comb

if __package__:
    from . import pair_routing as pr
else:
    import pair_routing as pr


def critical_grades(w):
    """grade3 with c=3, M=20 and no two-child 00 10 11 row."""
    p=tuple(sorted(pr.tags(w)))
    if p==(0,10,11):
        return 0,0
    uses_M=p in ((0,0,21),(0,1,20))
    v=tuple(3*x+8*uses_M for x in pr.grade3(w))
    assert all(x%400==0 for x in v)
    return tuple(x//400 for x in v)


@lru_cache(None)
def base(hard):
    out={}
    for w in pr.WORDS:
        if sum(w)==3:
            m=critical_grades(w)[0 if hard else 1]
            if m:
                out[w]=F(m,720)
    assert sum(out.values())==1
    return out


def check_base():
    h,s=base(True),base(False)
    single,k,X,Y=pr.match(h,s)
    assert k=={3:1} and set(single)=={F(1,4)}
    assert X=={1:1} and Y=={1:F(9,10),0:F(1,10)}
    for w in pr.WORDS:
        if sum(w)==3:
            u,v=pr.grade3(w)
            assert h.get(w,0)-s.get(w,0)==F(u-v,96000)
    return Counter(h.values())


def composition(t,N=395):
    """t in [-1,1] equals minus thinning fraction or extra filling fraction."""
    return (79+(3 if t<0 else 9)*t)/F(N)


def prob_mask(x,t):
    """Conditional Bernoulli change of a single four-site direction."""
    d,s=sum(x[:2]),sum(x[2:])
    if t<0:
        return 1-(-t)**d*(1-(s==2)*(1+t)**2)
    return 1-(d==0)*(1-t)**2*(1-t**(2-s))


def gate_counts(hard,t):
    """Law of the three open directions, exact, with exchangeability check."""
    assert -1<=t<=1
    masks=Counter()
    for w,u in base(hard).items():
        p=tuple(prob_mask(x,t)for x in pr.directions(w))
        for g in product((0,1),repeat=3):
            v=u
            for a,b in zip(p,g):
                v*=a if b else 1-a
            masks[g]+=v
    out=Counter()
    for g,v in masks.items():
        out[sum(g)]+=v
    for g,v in masks.items():
        assert v*comb(3,sum(g))==out[sum(g)]
    assert sum(out.values())==1 and min(out.values())>=0
    return out


def closed_counts(hard,t):
    """Generating polynomial of J, coefficients in ascending degree."""
    t=F(t)
    assert -1<=t<=1
    if t<=0:
        a=-t
        p=(a+a*a)/2+(0 if hard else (1-a)**3/F(10))
        return Counter({0:p,1:1-p})
    u=(1-t)**2*(1-t*t)
    v=(1-t)**3
    out=Counter()
    # u and v mean failure probabilities in originally empty or
    # singly occupied series directions with both direct sites off.
    for r,s,n in ((u,u,4),(u,v,8),(v,v,3)):
        out[1]+=F(n,15)*r*s
        out[2]+=F(n,15)*(r*(1-s)+s*(1-r))
        out[3]+=F(n,15)*(1-r)*(1-s)
    if not hard:
        for j,b in enumerate((v*v,2*v*(1-v),(1-v)**2)):
            out[j]+=v*b/10
            out[j+1]-=v*b/10
    return out


def nullity(hard,t,N=395):
    """Exact when t<=0, or in H. S at t>0 gives a lower bound only."""
    t=F(t)
    p=F(11,20)*(1-t)**2 if t>0 else 1-(1+t)/2+(1+t)**2/F(20)
    J=closed_counts(hard,t)
    clusters=max(0,1-sum(k*v for k,v in J.items()))
    return N-320+18*p+6*clusters


def mass_tails(hard,t):
    j=closed_counts(hard,t)
    return tuple(sum(j[k]for k in range(i,4))for i in (1,2,3))


def primary_choices(t,z=F(0)):
    """PGFs for 1 and 2 specified extra crossing directions at one vertex."""
    t,z=F(t),F(z)
    assert 0<=t<=1 and 0<=z<=1
    u=(1-t)**2*(1-t*t)
    v=(1-t)**3
    p=(8*u+7*v)/15
    r=(4*u*u+8*u*v+3*v*v)/15
    return p+(1-p)*z, r+2*(p-r)*z+(1-2*p+r)*z*z


def cycle_pgf(t,z=F(0),steps=56):
    """Exact rational enclosures for E[z^N] from the two cubic roots.

    N is the number of extra coarse edges crossing the finite cut below
    a primary edge. Each counts one fundamental cycle through that edge.
    """
    u,v=primary_choices(t,z)
    if u==1 or v==0:
        return v,v
    roots=[]
    for k in (1,2):
        lo,hi=F(0),F(1)
        def residual(x):
            return (2*u+v*x**3-3*x)if k==1 else(v+2*u*x**3-3*x*x)
        for _ in range(steps):
            x=(lo+hi)/2
            if residual(x)>0:lo=x
            else:hi=x
        assert residual(lo)>=0>=residual(hi)
        roots.append((lo,hi))
    return v*min(x for x,y in roots)**3,v*max(y for x,y in roots)**3


def cycle_fraction(t,steps=56):
    a,b=cycle_pgf(t,steps=steps)
    return 1-b,1-a


def dilute_mass(k):
    """Limit of P(N=k | N>0) as t decreases to zero."""
    assert k>0
    return F(comb(2*k,k),(2*k-1)*4**k)


def directed_data(t):
    """Backward survival and equal-share current for 0<t<=1."""
    t=F(t)
    assert 0<t<=1
    j=closed_counts(True,t)
    p=(j[1]+2*j[2]+3*j[3])/3
    q=1-j[1]/3
    a=j[1]+j[2]/2+j[3]/3
    # The two roots below are bracketed by monotonicity to the right
    # of their respective unique nonnegative zeros.
    roots=[]
    for i in (1,2):
        def residual(x):
            return p*(x*x+x+1)-1 if i==1 else q*x*x-(1-q)*(x+1)
        if residual(F())==0:
            roots.append((F(),F()))
            continue
        lo,hi=F(),F(1)
        for _ in range(64):
            x=(lo+hi)/2
            if residual(x)<0:lo=x
            else:hi=x
        assert residual(lo)<=0<=residual(hi)
        roots.append((lo,hi))
    theta_low=1-max(x[1]for x in roots)**3
    theta_high=1-min(x[0]for x in roots)**3
    return p,q,a,theta_low,theta_high,F(2,3)/(1-a),(1-a)/(2*a)


def two_walkers(t,m):
    """Exact finite-horizon forward difference walk from separation zero."""
    _,_,a,_,_,mass,_=directed_data(t)
    law={(0,0):F(1)}
    ret=[]
    steps=((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))
    for n in range(m+1):
        ret.append((law.get((0,0),F()),mass-(mass-1)*law.get((0,0),F())))
        next_law=Counter()
        for x,p in law.items():
            wait=a if x==(0,0)else F(1,3)
            if not p:continue
            next_law[x]+=wait*p
            for u,v in steps:
                next_law[x[0]+u,x[1]+v]+=(1-wait)*p/6
        assert sum(next_law.values())==1
        law=next_law
    return ret


def predecessor_counts(A):
    """Conditional law of next Z given the entire finite planar set A.

    Indices use the basis f1-f3,f2-f3. A predecessor y may select y,
    y+(1,0), y+(0,1) on this layer. Return both exact law and mixed count.
    """
    k=Counter((i-d,j-e)for i,j in A for d,e in ((0,0),(1,0),(0,1)))
    z=Counter({0:F(1)})
    for v in k.values():
        out=Counter()
        for m,p in z.items():
            out[m]+=p*F(3-v,3)
            out[m+1]+=p*F(v,3)
        z=out
    return z,sum(0<v<3 for v in k.values())


def cycle_constants():
    """Worst-case rational factors for the cut / martingale bounds.

    For the upper branch sqrt(t)<=1/30, use K<=1/(11 sqrt(t))+1.
    For the lower branch use 1/(12 sqrt(t))<=K<=1/(6 sqrt(t)).
    """
    hi=11+F(9,30)+F(9*27,2)*(F(1,11)+F(1,30))
    lo=F(9,4*12)*(1-F(27,2*36))
    assert hi<30 and lo>F(1,12)
    return lo,hi


def rational_tests():
    cycle_constants()
    for t in (F(147,100000),F(9302,100000)):
        j=closed_counts(False,t)
        assert pr.soft_test(j) if t<F(1,100) else bernoulli_bound(j)
    # Independent polynomial identity / symmetry witness. Each open mask
    # probability has degree <= 12 on either side of 0. Test 13 distinct
    # points in each interval, including boundaries and every orientation.
    for k in range(-12,13):
        for hard in (True,False):
            t=F(k,12)
            r,s=closed_counts(hard,t),gate_counts(hard,t)
            assert all(r[j]==s[j]for j in range(4))


def bernoulli_bound(j,p=F(348,1000)):
    """Stochastic domination of three independent p-bonds."""
    return all(sum(j[k] for k in range(r,4))>=sum(
        comb(3,k)*p**k*(1-p)**(3-k)for k in range(r,4))for r in (1,2,3))


def bracket(test,hard=False):
    lo,hi=F(0),F(1)
    assert not test(gate_counts(hard,lo)) and test(gate_counts(hard,hi))
    for _ in range(40):
        m=(lo+hi)/2
        if test(gate_counts(hard,m)):
            hi=m
        else:
            lo=m
    return lo,hi


def full_counts(hard,t):
    """Cross-check by generating all 8 thinnings or 512 fillings per base state."""
    result=Counter()
    for w,p in base(hard).items():
        idx=tuple(i for i,v in enumerate(w)if bool(v)==(t<0))
        for k in range(len(idx)+1):
            m=p*abs(t)**k*(1-abs(t))**(len(idx)-k)
            if not m:
                continue
            for flips in combinations(idx,k):
                y=list(w)
                for i in flips:
                    y[i]=1-y[i]
                result[tuple(y)]+=m
    return result


if __name__=='__main__':
    rational_tests()
    print('critical grades',sorted((int(720*p),n)for p,n in check_base().items()))
    for t in (F(-1,10),F(0),F(1,1000),F(1,10)):
        print(t,float(100*composition(t)),'at.%')
        for hard in (True,False):
            j=gate_counts(hard,t)
            print('H' if hard else 'S',dict(j),'soft-test',pr.soft_test(j),
                  'hard-test',pr.hard_test(j)or bernoulli_bound(j))
    for test in (lambda j:not pr.soft_test(j),bernoulli_bound):
        a,b=bracket(test)
        print('S',float(a),float(b),float(100*composition(a)),float(100*composition(b)))
    for t in (F(1,10**8),F(1,10**6),F(1,10**4),F(1,1000),F(1,100)):
        a,b=cycle_fraction(t)
        print('extra rate',float(t),'tree cycle density',float(a),float(b))
        _,_,_,lo,hi,m,c=directed_data(t)
        print('directed density',float(lo),float(hi),'second moment',float(m),
              'scalar lower',float(c))
