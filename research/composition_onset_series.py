"""Series and parallel independent Ge substitutions on the same coordinates.

All arithmetic affecting acceptance is integer / rational. The two probability
assignments can be coupled to match the *whole* edge-by-edge count field.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
if __package__:
    from . import composition_onset as co
else:
    import composition_onset as co

PATH=co.ROOT/'composition_onset_series.json'
A=F(6,25)
B=F(2,75)


def geometry(path=PATH):
    f=co.Geometry(path)
    assert [sorted(s) for s in f.bodies]==[list(range(58))]+[
        list(range(58+6*j,64+6*j)) for j in range(3)]
    assert len(f.gates)==12 and len(f.chains)==len(f.alts)==14
    assert all([len(r)-len(c[0]) for r in c]==[0,-1,1,-2,2]for c in f.alts)
    core={co.pair(i,j)for i,j in f.core}
    adj=[set() for _ in range(76)]
    for i,j in core:
        adj[i].add(j)
        adj[j].add(i)
    host=f.bodies[0]
    btri=sum(len(adj[i]&adj[j])for i,j in core)
    assert btri==18 and all(not adj[i]&adj[j] for i,j in core if i in host)
    nA=0
    for d,g in enumerate(co.AXES):
        sat=f.bodies[d+1]
        for k in range(4*d,4*d+4):
            (u,v,x,y),h=f.gates[k]
            assert h==(co.Z if k%4==2 else g)
            assert {x,y}<=host and co.pair(x,y) in core
            assert {u,v}<=(host if k%4<2 else sat)
            nA+=co.pair(u,v) in core
        for s in (0,1):
            u,v,h,m=f.chains[2*d+s]
            assert u in sat and v in host and h==(g if s else co.Z)
    assert all(i in host and j in host and h==co.Z for i,j,h,m in f.chains[6:])
    assert nA==8
    for k in range(12):
        _,_,_,u,v,a,b=co.gateslots(k)
        for i,j in ((u,a),(v,b)):
            assert co.norm2(co.sub(f.pos[i],f.pos[j]))<1730000**2
    return f


def root_counts(N,k):
    """Colored induced radius-2 types, including the within-shell edge."""
    off=12-k
    return {
        'Ge3_ring5':2*off, 'Ge3_plain':76-4*k-2*off, 'Ge4':5*k,
        'Se1_ring5':off, 'Se1_plain':114+4*k-off,
        'Se2_ring5':2*off, 'Se_end_longer':2*off+28,
        'Se_middle3':off, 'Se_near':28, 'Se_deep':N-306,
    }


def short_cycles(k):
    """Length 5,6,7. 6 fixed prism triangles, 8 A pairs, k active B pairs."""
    return 12-k,14+k,0


def through(bits):
    x,y,z,t=bits
    return int(x or y or (z and t))


def isolated(bits):
    return int(not any(bits[2:]))


def probabilities(a,b):
    rows=defaultdict(dict)
    for bits in product((0,1),repeat=4):
        c,d=sum(bits[:2]),sum(bits[2:])
        rows[c+d][bits]=a**c*(1-a)**(2-c)*b**d*(1-b)**(2-d)
    return rows


def h(a,b):
    return 1-(1-a)**2*(1-b*b)


def coupling(a=A,b=B):
    """Exact monotone transport of all 16 patterns within equal-count classes."""
    assert 0<=b<=a<=1
    high,low=probabilities(a,b),probabilities(b,a)
    mass=defaultdict(F)
    for count in range(5):
        # At k=1 transport the 'through' event. At k=2 transport isolation.
        key=lambda x:(through(x),isolated(x),x)
        hi=sorted(high[count],key=key)
        lo=sorted(low[count],key=key)
        assert sum(high[count].values())==sum(low[count].values())
        i=j=0
        H=high[count].copy()
        S=low[count].copy()
        while i<len(hi) and j<len(lo):
            x,y=hi[i],lo[j]
            t=min(H[x],S[y])
            if t:
                assert through(x)>=through(y)
                assert isolated(x)-isolated(y)>=through(x)-through(y)
                mass[x,y]+=t
            H[x]-=t
            S[y]-=t
            i+=H[x]==0
            j+=S[y]==0
        assert sum(H.values())==sum(S.values())==0
    assert sum(mass.values())==1
    for j,r in enumerate((high,low)):
        for group in r.values():
            for bits,target in group.items():
                assert sum(v for pair,v in mass.items() if pair[j]==bits)==target
    extra=sum(v for (x,y),v in mass.items() if sum(x)==2 and isolated(x)>isolated(y))
    assert extra==(a-b)*(a+b-2*a*b)
    return dict(mass)


def excess(a=A,b=B):
    """Two rigorous lower bounds on the extra nullity per cell of the harder law."""
    return (18*(a-b)*(a+b-2*a*b),
            6*((1-h(a,b))**6-1+h(b,a)+3*((1-b)**2-(1-a)**2)))


def onset(N,mode,target):
    """Bracket the threshold in Ge atomic percent by 52 rational bisections."""
    lo,hi=F(0),F(1)
    for _ in range(52):
        p=(lo+hi)/2
        a,b={'direct':(p,p/9),'series':(p/9,p),'equal':(p,p)}[mode]
        if h(a,b)<target:
            lo=p
        else:
            hi=p
    v=F(12) if mode=='equal' else F(20,3)
    return tuple(100*(76+v*p)/N for p in (lo,hi))


def activity_onset(N,ratio,target,direct=True):
    """Constant ratio of occupation odds, common chemical potential varies."""
    def rates(t):
        return ratio*t/(1+(ratio-1)*t),t
    lo,hi=F(0),F(1)
    for _ in range(52):
        t=(lo+hi)/2
        a,b=rates(t)
        if (h(a,b) if direct else h(b,a))<target:
            lo=t
        else:
            hi=t
    return tuple(100*(76+6*sum(rates(t)))/N for t in (lo,hi))


if __name__=='__main__':
    f=geometry()
    print('slots/bonds/incompatible',len(f.pos),len(f.bonds),len(f.incompatible))
    print('geometry',f.distances(),f.angles(),f.star_check())
    print('rank',sorted(f.ranks().items()))
    print('coupling entries',len(coupling()))
    print('open probabilities',h(A,B),h(B,A))
    print('extra nullity per cell',tuple(map(float,excess())))
    for N in (380,388):
        for mode in ('direct','series','equal'):
            print(N,mode,tuple(float(onset(N,mode,p)[0])
                       for p in (F(216,1000),F(24881182,10**8),F(348,1000))))
    for ratio in (3,9,F(219,19)):
        for direct in (True,False):
            print('odds',ratio,'direct' if direct else 'series',
                  tuple(float(activity_onset(388,ratio,p,direct)[0])
                        for p in (F(216,1000),F(24881182,10**8),F(348,1000))))
