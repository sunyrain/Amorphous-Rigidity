"""Finite layer and shape certificate for DIAMOND_DEFECTS.md.

The edge (a, i) points from a lower level vertex a (coordinate sum 0)
to a+e_i (sum 1). The sum-zero translation lattice has one AB cell.
Only the standard library is used.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, isqrt

E = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def add(x, y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))


def invert(x):
    return sub(E[0], x)


def invert_edge(edge):
    a,i=edge
    return invert(add(a,E[i])),i


def layer(a,b):
    """Cost lower bound for a nonempty honeycomb layer."""
    if not a+b:
        raise ValueError('empty layers must be compressed first')
    d=abs(a-b)
    s=max(3*d, 1+isqrt(3*(2*(a+b)+d*d)-1))
    return s+(s-d)%2


def relaxation(limit=36):
    """Return the maximal volume and all near-maximal layer profiles."""
    candidates=tuple((b,a,layer(a,b))
                     for b,a in product(range(limit//2+1), repeat=2)
                     if a+b)

    @lru_cache(None)
    def steps(cost,prev):
        return tuple((b,a,s,cost-abs(b-prev)-s)
                     for b,a,s in candidates if abs(b-prev)+s+a<=cost)

    @lru_cache(None)
    def volume(cost,prev=0):
        assert prev<=cost<=limit
        return max([0]+[b+a+volume(rest,a)
                        for b,a,_,rest in steps(cost,prev)])

    def paths(cost,need,prev=0):
        if need<=0:
            yield ()
        for b,a,s,rest in steps(cost,prev):
            if b+a+volume(rest,a)>=need:
                for path in paths(rest,need-b-a,a):
                    yield ((b,a,s),)+path

    return volume,paths


def cube(width,level):
    """Two successive sum levels in a translated [0,width]^4 box."""
    lo=(0,0,0,level)
    return frozenset(sub(x,lo) for x in product(range(width+1),repeat=4)
                     if sum(x) in (level,level+1))


def edges(vertices):
    """Return internal and outgoing sets in oriented edge coordinates."""
    touch=Counter((v if sum(v)==0 else sub(v,E[i]),i)
                  for v in vertices for i in range(4))
    assert set(touch.values()) <= {1,2}
    return (frozenset(e for e,m in touch.items() if m==2),
            frozenset(e for e,m in touch.items() if m==1))


def negative_edges(c=(2,0,0,0), mirror=False):
    """28 touched edges of a maximal minimal-deficit witness, explicitly."""
    assert sum(c)==2
    a={sub(sub(c,E[i]),E[j]) for i,j in combinations(range(4),2)}
    touched={(v,i) for v in a for i in range(4)}
    touched.update((sub(sub(c,E[i]),E[i]),i) for i in range(4))
    return frozenset(map(invert_edge,touched) if mirror else touched)


def positive_edges(t=(-3,0,0,0), mirror=False):
    """52 internal edges of a maximal first positive witness, explicitly."""
    assert sum(t)==-3
    inside={(add(t,x),i) for x in product(range(3),repeat=4)
            if sum(x)==3 for i in range(4) if x[i]<2}
    return frozenset(map(invert_edge,inside) if mirror else inside)


def edges3d(edge_set):
    """Convert a four-index edge set to the (z, i) labels in (D7)."""
    return frozenset(((-a[1],-a[2],-a[3]),i) for a,i in edge_set)


def overlap(first,second,allow_zero=True):
    """Maximum intersection over translations. Counts by one edge alignment."""
    shifts=Counter(sub(a,b) for a,i in first for b,j in second if i==j)
    if not allow_zero:
        shifts.pop((0,0,0,0),None)
    return max(shifts.values(),default=0)


def profile_summary(paths,budget,need):
    result=Counter()
    for path in paths(budget,need):
        count=sum(a+b for b,a,s in path)
        vertical=budget-sum(s for b,a,s in path)
        used=sum(abs(a[1]-b[0]) for a,b in zip(path,path[1:]))
        used+=path[0][0]+path[-1][1]
        assert used==vertical
        leaf=min(sum(path[0][:2]),sum(path[-1][:2]))==1
        result[count,len(path),vertical,leaf]+=1
    return result


def fused_shapes():
    """Two 6-rings sharing edge (0,i), all translation classes."""
    zero=(0,0,0,0)
    for i in range(4):
        detours={}
        for j,k in product(range(4),repeat=2):
            if len({i,j,k})!=3:
                continue
            v=[zero]
            for f in (j,k,i,j,k):
                v.append((sub if sum(v[-1]) else add)(v[-1],E[f]))
            assert v[-1]==E[i]
            detours[j,k]=frozenset(v)
        for ((j,k),first),((r,s),second) in combinations(detours.items(),2):
            if j!=r and k!=s:
                yield first | second


def motif_coefficients(n):
    """Bivariate expansion of twice the score of the n-edge motif.

    p is the favorable probability, q the adverse probability. The two
    orientations have the same expectation. At n=28 add the fused rings.
    """
    assert n in (28,52)
    k=n-3
    terms={(k,0):comb(n,3),(k,1):12*(n-2),(k,2):6*(n-2),
           (k+1,0):n*(n-1),(k+1,1):n*(n-1)+12,(k+1,2):12,
           (k+2,0):3*n,(k+2,1):2*n,(k+3,0):4}
    out=Counter()
    for (i,j),factor in terms.items():
        for degree in range(n-i-j+1):
            for a in range(degree+1):
                out[i+a,j+degree-a]+=(
                    2*factor*(-1)**degree*comb(n-i-j,degree)*comb(degree,a))
    if n==28:
        out[28,0]+=36*29
        out[29,0]-=36*27
        out[28,1]-=36*29
    return dict(sorted(out.items()))


def second_shell():
    _,paths=relaxation(38)
    for budget,need in [(18,11),(38,36)]:
        kinds=Counter()
        for p in paths(budget,need):
            if min(sum(p[0][:2]),sum(p[-1][:2]))==1:
                continue
            vertical=p[0][0]+p[-1][1]
            vertical+=sum(abs(u[1]-v[0]) for u,v in zip(p,p[1:]))
            assert vertical+sum(s for b,a,s in p)==budget
            vol=sum(a+b for b,a,s in p)
            kinds[vol,len(p),vertical]+=1
            if len(p)==4:
                assert p==((3,5,8),(5,5,8),(5,5,8),(5,3,8))
        print('non-singleton ends', budget, sorted(kinds.items()))
    sets=list(fused_shapes())
    assert len(set(sets))==len(sets)==36
    touch=[]
    for v in sets:
        a,b=edges(v)
        assert (len(v),len(a),len(b))==(10,11,18)
        touch.append(a | b)
    mixed=max(overlap(a,negative_edges(mirror=m)) for a in touch for m in (0,1))
    two=max(overlap(a,b,a!=b) for a in touch for b in touch)
    print('largest fused-ring overlap with old motif or distinct new motif',
          mixed,two)
    assert (mixed,two)==(21,24)
    for n in (28,52):
        coeffs=motif_coefficients(n)
        print('p^a q^b', n, coeffs)
        print('p=q', [sum(v for (a,b),v in coeffs.items() if a+b==j)
                       for j in range(n-3,n+3)])



def switch_geometry():
    """Explicit shared core in (D16)-(D17), represented by four-index points."""
    c=(2,0,0,0)
    K={sub(c,e) for e in E} | {sub(sub(c,i),j) for i,j in combinations(E,2)}
    P={sub((1,-1,2,2),x) for x in product(range(3),repeat=4)
       if sum(x) in (3,4)}
    a=(1,-1,0,0)
    b=add(a,E[2])
    return K,P,a,b


def switch_labels(hard=True):
    """Return all 98 nonzero Y labels in a single isolated D3 packet."""
    K,P,a,b=switch_geometry()
    negative=frozenset.union(*edges(K)) - frozenset.union(*edges({a,b}))
    positive=edges(P)[0] - frozenset.union(*edges({a,b}))
    assert len(negative)==24 and len(positive)==48 and not (negative & positive)
    labels={e:-1 for e in negative}
    labels.update({e:1 for e in positive})
    sign=-1 if hard else 1
    labels[a,2]=sign
    labels[(64,-64,0,0),2]=-sign
    for j in range(2,26):
        labels[(64*j,-64*j,0,0),j%4]=-1
    assert len(labels)==98 and sum(labels.values())==0
    return labels


def tree_count(points,tree,pinned):
    """Verify spanning and absence of cycles, including parallel edges."""
    vs=set(points) | ({None} if pinned else set())
    assert len(tree)==len(vs)-1
    parent={p:p for p in vs}

    def root(p):
        while p!=parent[p]:
            p=parent[p]
        return p

    for a,i in tree:
        b=add(a,E[i])
        x=root(a if a in points else None)
        y=root(b if b in points else None)
        assert x!=y
        parent[x]=y
    assert len(set(map(root,vs)))==1
    return len(tree)


def check_switch():
    K,P,a,b=switch_geometry()
    U=K-{a}
    V=P-{a,b}
    I=sorted(frozenset.union(*edges(U)))
    F=sorted(edges(V)[0])
    assert len(I)==26 and len(F)==48
    assert K & P=={a}
    assert frozenset.union(*edges(K)) & edges(P)[0]=={(a,2),(a,3)}
    assert (I[1],I[2])==((a,0),(a,1))
    first='001210212022012101120010221'
    second='211020112100012212021201200'
    omit='200101222110221010102221211000102002021021211021'
    assert len(first)==len(second)==len(I)+1 and len(omit)==len(F)
    groups=[]
    for i,code in enumerate((first,second),1):
        row=I+[I[i]]
        for color in '012':
            tree=[e for digit,e in zip(code,row) if digit==color]
            tree_count(U,tree,True)
            groups.extend(tree)
    core=[]
    for color in '012':
        tree=[e for digit,e in zip(omit,F) if digit!=color]
        tree_count(V,tree,False)
        core.extend(tree*2)
    assert len(groups)==54 and len(core)==192
    H,S=map(switch_labels,(True,False))
    for labels in (H,S):
        assert Counter(groups)==Counter({e:3+labels.get(e,0) for e in I})
        assert Counter(core)==Counter({e:3+labels.get(e,0) for e in F})
        assert sum(3+labels.get(e,0) for e in edges(P-{a})[0])==198
        assert Counter((i,v) for (_,i),v in labels.items())==Counter(
            {(i,v):12+(i==2) for i in range(4) for v in (-1,1)})
    assert {e for e in H if H[e]!=S[e]}=={(a,2),((64,-64,0,0),2)}
    print('switch tree capacities',len(groups),len(core))
    print('switch label counts',Counter(H.values()),Counter(S.values()))



def guard_edges():
    return frozenset((p,i) for p in ((2,0,-1,-1),(-1,-3,2,2)) for i in (0,1))


def guarded_labels(hard=True):
    """The two switches of D4 in one 4 x 4 x 4 array of spacing 128."""
    K,P,a,b=switch_geometry()
    packet=switch_labels(hard)
    core={k:y for k,y in packet.items() if abs(k[0][1])<10}
    assert len(core)==73
    def offset(j):
        x,y,z=128*(j%4),128*((j//4)%4),128*(j//16)
        return (x+y+z,-x,-y,-z)
    labels=core.copy()
    for (x,i),s in core.items():
        if (x,i) not in guard_edges():
            labels[add(x,offset(1)),i]=-s if (x,i)==(a,2) else s
    for j in range(2,50):
        labels[offset(j),j%4]=-1
    assert len(labels)==190 and sum(labels.values())==0
    return labels


def guard_distances(start):
    """Shortest paths after deleting the switch and four distant bridges."""
    from heapq import heappop,heappush
    _,_,a,b=switch_geometry()
    removed=guard_edges() | {(a,2)}
    labels=guarded_labels()
    length={start:0}
    paths={start:Counter({():1})}
    queue=[(0,start)]
    while queue:
        d,v=heappop(queue)
        if d!=length[v] or d>=25:
            continue
        for edge in edges({v})[1]-removed:
            x,i=edge
            other=add(x,E[i]) if x==v else x
            n=2-labels.get(edge,0)
            cand=d+n+1
            if cand<length.get(other,26):
                length[other]=cand
                paths[other]=Counter()
                heappush(queue,(cand,other))
            if cand==length.get(other) and cand<=13:
                paths[other].update({w+(n,):c for w,c in paths[v].items()})
    far=[w for p in ((2,0,-1,-1),(-1,-3,2,2))
         for w in (p,add(p,E[0]),add(p,E[1]))]
    return [length[w] for w in far], [paths[w] for w in far[-2:]]


def check_guard():
    H,S=guarded_labels(),guarded_labels(False)
    assert set(H)==set(S) and sum(H[e]!=S[e] for e in H)==2
    for labels in (H,S):
        assert Counter((i,s) for (x,i),s in labels.items())==Counter(
            {(i,s):23+(i>=2)+(i==2) for i in range(4) for s in (-1,1)})
    _,_,a,b=switch_geometry()
    d_a,_=guard_distances(a)
    d_b,paths=guard_distances(b)
    assert d_a==[15,17,17,25,15,15] and d_b==[18,20,20,23,13,13]
    assert all(dict(p)=={(2,1,1,1,1,1):9} for p in paths)
    volume,_=relaxation(66)
    assert (volume(62),volume(66))==(79,87)
    print('guarded packet',len(H),d_a,d_b,'S minus H paths',18)


def main():
    maxv,paths=relaxation()
    print('max volume for d = 2..18')
    volumes=[maxv(2*d) for d in range(2,19)]
    print(volumes)
    assert volumes==[1,2,3,4,6,8,10,12,14,16,18,20,22,26,28,31,35]
    for cost,need in ((14,8),(16,9),(34,31),(36,33)):
        hist=profile_summary(paths,cost,need)
        print('cut, required volume', cost,need)
        print(' (volume, layers, vertical cut, end singleton) : paths')
        for k,v in sorted(hist.items()):
            print(' ',k,':',v)

    neg=cube(1,2)
    pos=cube(2,3)
    # The negative box above uses c=(1,1,1,-1).
    assert negative_edges((1,1,1,-1))==frozenset.union(*edges(neg))
    assert positive_edges((0,0,0,-3))==edges(pos)[0]
    for v,marked,critical in ((neg,negative_edges,25),(pos,positive_edges,48)):
        inside,cut=edges(v)
        print('shape',len(v),len(inside),len(cut))
        m=marked()
        mm=marked(mirror=True)
        a,b=overlap(m,m,False),overlap(m,mm)
        print('largest distinct overlaps, equal or opposite types',a,b)
        assert max(a,b)<critical
    print('per AB pair:', 2*comb(28,25),2*comb(52,48),2*comb(52,49))
    second_shell()
    check_switch()
    check_guard()


if __name__=='__main__':
    main()
