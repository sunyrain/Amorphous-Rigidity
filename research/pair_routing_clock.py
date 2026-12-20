"""A continuum of exactly located critical compositions on the same
two-site threshold-process laws. All probabilities checked as rationals.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
if __package__:
    from . import pair_routing_onset as ro
    from . import pair_routing_moments as rm
else:
    import pair_routing_onset as ro
    import pair_routing_moments as rm
pr=ro.pr
Q0=F(1,4)
Q1=F(11,40)


def groups(w):
    return tuple(sorted(pr.tags(w)))


@lru_cache(None)
def table(hard):
    """Joint law (W, m). W = three early sites. m = lone middle site or -1."""
    own,other=ro.base(hard),ro.base(not hard)
    ans=Counter()
    for w,p in own.items():
        tag=pr.tags(w)
        kind=groups(w)
        common=min(p,other.get(w,0))
        extra=p-common
        if common:
            if kind==(0,1,2):
                i=4*tag.index(2)
                ans[w,i]+=common/2
                ans[w,i+1]+=common/2
            elif kind==(1,1,10):
                i=4*tag.index(10)
                ans[w,i+w[i]]+=common
            else:
                ans[w,-1]+=common
        if extra:
            if kind in ((0,1,2),(0,1,20)):
                assert hard==(kind==(0,1,2))
                i=4*tag.index(0)
                ans[w,i+2]+=extra/4
                ans[w,i+3]+=extra/4
                ans[w,-1]+=extra/2
            elif kind in ((1,1,10),(1,1,1)):
                assert hard==(kind==(1,1,10))
                n=tag.count(1)
                for k,v in enumerate(tag):
                    if v==1:
                        i=4*k+2
                        ans[w,i+w[i]]+=extra/n
            else:
                ans[w,-1]+=extra
    assert all(p>0 and(m==-1 or not w[m]) for (w,m),p in ans.items())
    assert sum(ans.values())==1
    return ans


def final(w,m):
    return tuple(int(v or i==m)for i,v in enumerate(w))


def codes(w,m):
    # 0=late, 1=early, 2=middle
    return tuple(2 if i==m else v for i,v in enumerate(w))


def count_history(mu):
    count=Counter()
    for (w,m),p in mu.items():
        count[tuple(map(sum,pr.directions(w))),m//4]+=p
    return count


def restricted(mu,I):
    ans=Counter()
    for (w,m),p in mu.items():
        u=tuple(2 if i==m else w[i]for i in I)
        ans[u]+=p
    return ans


def masks(mu,updated):
    a=Counter()
    for (w,m),p in mu.items():
        y=final(w,m) if updated else w
        a[tuple(pr.cs.through(b)for b in pr.directions(y))]+=p
    return a


def check_thresholds():
    h,s=table(True),table(False)
    assert count_history(h)==count_history(s)
    for mu in (h,s):
        assert sum(p for (w,m),p in mu.items()if m!=-1)==F(3,10)
        for i in range(12):
            assert restricted(mu,(i,))=={(0,):F(29,40),(1,):Q0,(2,):Q1-Q0}
    for i,j in pr.PAIRS:
        assert restricted(h,(i,j))==restricted(s,(i,j))
    for hard in (True,False):
        mu=table(hard)
        for updated in (True,False):
            k=masks(mu,updated)
            v=Counter()
            for mask,p in k.items():
                v[sum(mask)]+=p
            for g in product((0,1),repeat=3):
                assert k[g]*(3 if sum(g)in(1,2)else 1)==v[sum(g)]
            trip=sum(p for (w,m),p in mu.items()if all((final(w,m)if updated else w)[5:8]))
            assert trip==F(int(not hard),60)+F(int(updated),120)
    return h,s


def support():
    """All changed triple marginals plus a check of fourth-order supports."""
    h,s=check_thresholds()
    d={I for I in combinations(range(12),3)if restricted(h,I)!=restricted(s,I)}
    n=0
    for I in combinations(range(12),4):
        if restricted(h,I)!=restricted(s,I):
            n+=1
            assert any(T in d for T in combinations(I,3))
    return d,n


def late_tags(hard):
    """Joint distribution of all three ordered (d,s) records at q1."""
    ans=Counter()
    for (w,m),p in table(hard).items():
        ans[pr.tags(final(w,m))]+=p
    return ans


def late_law(t,hard):
    out=Counter()
    for (w,m),p in table(hard).items():
        pp=[ro.prob_mask(x,t)for x in pr.directions(final(w,m))]
        for g in product((0,1),repeat=3):
            v=p
            for x,y in zip(pp,g):
                v*=x if y else 1-x
            out[g]+=v
    return out


def stage(z,r,N=396):
    """Exact middle interval data at given z (sample law), r (insertion fraction)."""
    z,r=F(z),F(r)
    assert 0<=z<=1 and 0<=r<=1
    out=Counter()
    T=F(0)
    for hard,low,high in ((True,z,F(1)),(False,F(0),z)):
        mu=table(hard)
        for updated,a,b in ((False,max(r,low),high),(True,low,min(high,r))):
            if a>=b: continue
            for (w,m),p in mu.items():
                x=final(w,m)if updated else w
                out[sum(pr.cs.through(y)for y in pr.directions(x))]+=p*(b-a)
                if all(x[5:8]):T+=p*(b-a)
    assert out[0]==max(0,z-r)/F(10)
    assert out[2]==max(0,r-z)/F(10)
    assert out[3]==0 and sum(out.values())==1
    assert T==z/60+r/120
    return (79+F(3,10)*r)/N,out,T


def triple_audit():
    """Four unregistered shape windows detect disjoint cell events."""
    for hard,updated in product((True,False),repeat=2):
        mu=table(hard)
        total=F()
        for (w,m),p in mu.items():
            y=final(w,m) if updated else w
            n=sum(all(y[i]for i in T)for T in rm.WINDOWS)
            assert n<=1
            total+=p*n
        for T in rm.WINDOWS:
            v=sum(p for (w,m),p in mu.items()if all((final(w,m)if updated else w)[i]for i in T))
            assert total==4*v and v==F(int(not hard),60)+F(int(updated),120)
            if updated:
                a=sum(p for (w,m),p in mu.items()if m!=-1 and all(final(w,m)[i]for i in T))
                assert a==F(1,120)


def sampling_risks(conditioned=False):
    """3-way classifier at x=.2; optionally condition on exact finite count."""
    from math import comb
    def truncated(n,p):
        a,b=p.numerator,p.denominator
        return [comb(n,k)*a**k*(b-a)**(n-k)for k in range(124)],b**n
    out=[]
    for i,z in enumerate((F(0),F(2,3),F(1))):
        if conditioned:
            x,m=truncated(320,F(1,9))
            y,n=truncated(1280,z/12)
            v=[sum(x[j]*y[k-j]for j in range(k+1))for k in range(124)]
            d=m*n
        else:
            v,d=truncated(1600,F(1,45)+z/15)
        correct=(sum(v[:65]),sum(v[65:]),d-sum(v))[i]
        out.append(F(d-correct,d))
    return tuple(out)


def modes(z,r,N=396):
    z,r=F(z),F(r)
    return N-320+18*(F(11,20)-r/60)+F(3,5)*max(0,z-r)


def return_coeff(m):
    """Coefficient of v^m in the planar Green function G(v)."""
    from math import comb
    return F(sum((comb(m,i)*comb(m-i,j))**2
                 for i in range(m+1)for j in range(m-i+1)),9**m)


if __name__=='__main__':
    triple_audit()
    for exact in (False,True):
        print('sampling, exact-count condition',exact,tuple(map(float,sampling_risks(exact))))
    for h in (True,False):
        d=table(h)
        print('H' if h else 'S','states',len(d),'before',masks(d,False),'after',masks(d,True))
        print('late',sorted(late_tags(h).items()))
    D,n=support()
    print('changed',len(D),n)
    print('types',Counter(groups(tuple(int(i in J)for i in range(12)))for J in D))
    for ge in (False,True):
        d,t,u=rm.visible_list(ge,D)[0]
        print('min radius',float(d)**.5/1e6,t,u)
    for N in (395,396):
        d=rm.lengths(N,changed=D)
        print(N,tuple(map(min,zip(*d.values()))))
    for z in (F(0),F(2,3),F(1)):
        x,j,T=stage(z,F(2,3))
        print('z',z,'x',x,'J',dict(j),'Ge triple',T)
