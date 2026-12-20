"""Exact complementary-energy certificates for CR6, including Theorem 83.

Distances are measured in angstroms. The common lower energy weight is
for fractional bond stretch and for changes in the cosine of each angle.
All comparisons deciding a bound use fractions. The decimals printed by
the standalone program are only for readability.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import comb
if __package__:
    from . import critical_shared as s,critical_mechanics as c,diamond_geometry as d
else:
    import critical_shared as s,critical_mechanics as c,diamond_geometry as d

V=16*F(265,100)**3
PAIRS=tuple(combinations(range(4),2))


def star_data(w,side,mask):
    paths=[s.line(i,l) for i,l in enumerate(mask)]
    arms=[d.sub(t[-2],t[-1]) if side else t[1] for t in paths]
    loads=tuple(w[6*i:6*i+6] for i in range(4))
    moments=tuple(c.scale(-1,c.torque_about(q,t[-1])[3:]) if side else q[3:]
                  for q,t in zip(loads,paths))
    assert all(d.dot(x,m)==0 for x,m in zip(arms,moments))
    assert not any(map(sum,zip(*moments)))
    return arms,moments


@lru_cache(maxsize=None)
def star_certificate(w,side,mask):
    arms,moments=star_data(w,side,mask)
    target=sum(moments,())
    A=[]
    W=[]
    for a,b in PAIRS:
        h=d.cross(arms[a],arms[b])
        row=[d.Z]*4
        row[a]=h
        row[b]=c.scale(-1,h)
        A.append(sum(row,()))
        W.append(s.norm2(arms[a])*s.norm2(arms[b]))
    cols=c.red(A)[1]
    assert len(cols)==5
    L=tuple(tuple(row[k] for row in A) for k in cols)
    G=tuple(tuple(sum(i*j/v for i,j,v in zip(u,t,W)) for u in L) for t in L)
    reduced,piv,_=c.red(tuple(row+(target[k],) for k,row in zip(cols,G)))
    assert piv==tuple(range(5))
    y=tuple(r[-1] for r in reduced)
    T=tuple(d.dot(r,y)/v for r,v in zip(c.T(L),W))
    assert c.lin(c.T(A),T)==target
    cost=sum(v*t*t for v,t in zip(W,T))
    assert cost==sum(y[j]*target[k] for j,k in enumerate(cols))
    return T,cost


def chain_cost(w,i,l):
    path=s.line(i,l)
    f=w[6*i:6*i+3]
    m=w[6*i+3:6*i+6]
    cost=F(0)
    for x,y in zip(path,path[1:]):
        v=d.sub(y,x)
        u=d.sub(m,d.cross(x,f))
        assert d.dot(u,v)==0
        cost+=d.dot(f,v)**2
    for a,b,t in zip(path,path[1:],path[2:]):
        u=d.sub(b,a)
        v=d.sub(t,b)
        sin2=1-F(d.dot(u,v)**2,s.norm2(u)*s.norm2(v))
        m_local=d.sub(m,d.cross(b,f))
        assert not d.dot(m_local,u) and not d.dot(m_local,v)
        cost+=s.norm2(m_local)/sin2
    return cost


def two_se_cost(w):
    return (sum(chain_cost(w,i,2) for i in range(4))+
            sum(star_certificate(w,j,(2,)*4)[1] for j in (0,1)))


def bernstein(w):
    bond={l:sum(chain_cost(w,i,l) for i in range(4)) for l in (2,1)}
    b=[]
    for k in range(5):
        total=sum(star_certificate(w,side,mask)[1]
                  for mask in product((1,2),repeat=4) if mask.count(1)==k
                  for side in (0,1))
        b.append(total/comb(4,k)+((4-k)*bond[2]+k*bond[1])/4)
    assert b[0]==two_se_cost(w)
    return tuple(b)


def split_half(b):
    rows=[b]
    while len(rows[-1])>1:
        t=rows[-1]
        rows.append(tuple((x+y)/2 for x,y in zip(t,t[1:])))
    return tuple(t[0] for t in rows),tuple(t[-1] for t in reversed(rows))


@lru_cache(maxsize=1)
def certificate():
    _,w,z=s.equilibrium()
    b=bernstein(w)
    pieces=[b]
    for _ in range(3):
        pieces=[r for q in pieces for r in split_half(q)]
    bound=max(map(max,pieces))
    assert bound<F(209016,1000)
    responses=tuple((S[0][0]-S[1][1],S[0][1]) for S in map(c.stresses,(w,z)))
    amplitude=responses[0][0]**2/4+responses[0][1]**2
    assert amplitude>F(755,10) and amplitude/(210*V)>F(12,10000)
    separate=tuple(k*k/(210*V) for k in responses[0])
    assert separate[0]>F(225,10**5)
    assert separate[1]>F(63,10**5)
    aug=tuple(a+e for a,e in zip(responses,((1,0),(0,1))))
    inverse=c.red(aug)[0]
    basis=tuple(c.lin(c.T((w,z)),r[-2:]) for r in inverse)
    for k,u in enumerate(basis):
        S=c.stresses(u)
        assert (S[0][0]-S[1][1],S[0][1])==tuple(int(j==k) for j in range(2))
    costs=tuple(map(two_se_cost,basis))
    assert sum(costs)<126_000_000
    joint=1/(126_000_000*V)
    assert joint>F(26,10**12)
    return b,bound,separate,costs,joint


if __name__=="__main__":
    b,bound,separate,costs,joint=certificate()
    print("Bernstein",tuple(map(float,b)))
    print("three bisections upper bound",float(bound))
    print("both scalar lower bounds",tuple(map(float,separate)))
    print("unit-shear test field costs",tuple(map(float,costs)))
    print("joint lower bound",float(joint))
