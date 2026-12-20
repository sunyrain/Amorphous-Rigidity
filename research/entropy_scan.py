"""Exact finite checks for Theorem 81. No simulations of an infinite graph."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
from collections import defaultdict


def fraction(q):
    return (76+12*q)/395


def gate(q):
    return 1-(1-q)**2*(1-q*q)


def fixed(q):
    if q <= F(1,4):
        return 2*q
    return 1-F(1,2)*(4*(1-q)/3)**3


def open_word(w):
    return w[0] or w[1] or (w[2] and w[3])


def classify(q, prior):
    total, open_p, iso = F(0), F(0), F(0)
    singles = [F(0) for _ in range(4)]
    for chosen in range(4):
        p = ([q]*4 if prior == 0 else
             [min(1,4*q) if j==chosen else max(F(0),(4*q-1)/3) for j in range(4)])
        for w in product(range(2), repeat=4):
            m = F(1,4)*prod(pj if b else 1-pj for pj,b in zip(p,w))
            total += m
            open_p += m*open_word(w)
            iso += m*int(not (w[2] or w[3]))
            for j,b in enumerate(w):
                singles[j] += m*b
    return total, open_p, iso, singles


def opposite_cuts():
    return [(x, (395*x-76)/12, gate((395*x-76)/12))
            for x in (F(39,200),F(1,5),F(11,50))]


def polynomial_bound():
    lo,hi=F(19572,100000),F(19784,100000)
    assert gate((395*lo-76)/12) < F(216,1000)
    assert gate((395*hi-76)/12) > F(3473,10000)
    return lo,hi


def binary_block(m, p, alpha=F(0)):
    return {w:p**sum(w)*(1-p)**(m-sum(w)) + alpha*prod(2*b-1 for b in w)
            for w in product(range(2),repeat=m)}


def moment(P, p, ids):
    return sum(m*prod(w[i]-p for i in ids) for w,m in P.items())


def local_lift_example():
    """A correlated mask selecting overlapping subsets of a four-edge block.

    With probability 1/8 the full old sample is read, otherwise a uniformly
    random pair is read. For a disjoint alternative, one of four triples or
    six pairs gets a local correction. The two moments orders are 1 and 3.
    """
    p=F(2,5)
    ids=range(4)
    old=binary_block(4,p)
    for w in old:
        old[w] += F(1,2000)*sum(prod(2*w[i]-1 for i in s)
                               for n in (2,3) for s in combinations(ids,n))
    targets=[t for n in (2,3) for t in combinations(ids,n)]
    masks=[(tuple(ids),F(1,8))]+[(t,F(7,48)) for t in combinations(ids,2)]
    result=defaultdict(F)
    rate=F(1,20)
    for target in targets:
        # The old field is used in one half of the experiment.
        rho=sum(c for s,c in masks if set(target)<=set(s))/2
        alpha=-rho*moment(old,p,target)/rate
        adjusted=binary_block(len(target),p,alpha)
        assert min(adjusted.values())>0
        for w in old:
            extra=prod(p if w[j] else 1-p for j in ids if j not in target)
            result[w]+=rate*adjusted[tuple(w[i] for i in target)]*extra
    for s,m in masks:
        for w,prob in old.items():
            rest=[j for j in ids if j not in s]
            for z,t in binary_block(len(rest),p).items():
                word=list(w)
                for j,b in zip(rest,z):
                    word[j]=b
                result[tuple(word)]+=m*prob*t/2
    return p,old,result


def beta(edges):
    vertices={v for e in edges for v in e}
    label={v:v for v in vertices}
    cycles=0
    for i,j in edges:
        a,b=label[i],label[j]
        if a==b:
            cycles+=1
        else:
            label={t:u if u!=b else a for t,u in label.items()}
    return cycles


def cycle_test():
    """Discrete time integral of a signed clock on a shielded four-cycle.

    The exterior graph can join two opposite vertices, join none, or have
    an unrelated cycle. Test both sides of the temporal support in (81.12).
    """
    A=(0,0,1,0,-1,0,0,0)
    B=(0,1,0,0,0,0,-1,0)
    assert sum(A)==sum(B)==0
    delta={v:A[v[0]]*B[v[1]]*B[v[2]]*B[v[3]]
           for v in product(range(8),repeat=4) if A[v[0]]*B[v[1]]*B[v[2]]*B[v[3]]}
    assert sum(delta.values())==0
    C=[(0,1),(1,2),(2,3),(3,0)]
    J=[(0,4),(2,5)]
    all_changes=[]
    for exterior in ([],[(4,5)],[(4,5),(5,6),(6,4)]):
        changes=[]
        for t in range(9):
            res=0
            # Outer clocks are confined to the last 1/8 under the signed term.
            for v,z in delta.items():
                edges=exterior+(J if t==8 else [])+[e for e,a in zip(C,v) if a<t]
                res+=z*beta(edges)
            changes.append(res)
            assert res==sum(A[:t])*sum(B[:t])**3==sum(A[:t])
        all_changes.append(tuple(changes))
    return delta,all_changes


def hats(n=20):
    nodes=sorted({v for i in range(1,n+1)
                  for v in (F(1,2**i),1-F(1,2**i))})
    for a,c,b in zip(nodes,nodes[1:],nodes[2:]):
        s=b-a
        left,right=a-s/10,b+s/10
        assert min(left,1-right)>=s/5
        assert min(c-a,b-c)>=s/3
        yield a,c,b,s,left,right


if __name__=="__main__":
    print("x, q, independent opening probability")
    for x,q,u in opposite_cuts():
        print(x,q,u,float(u))
    print("strict composition bounds",*polynomial_bound())
    p,old,new=local_lift_example()
    print("old/new third moment",moment(old,p,range(3)),moment(new,p,range(3)))
    print("relative cycle counts",cycle_test()[1])
    print("scale checks",len(list(hats(50))))
