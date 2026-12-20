"""Integer geometry certificate for Theorem 89, including the actual interfaces.

The layer-dependent step belongs to the *upper* layer. This makes the bond
in direction 3 of an A site independent of the type of the B site below it.
The choice of every chain in a P layer can be made independently.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product, combinations
from math import acos, degrees, sqrt
import json

if __package__:
    from .chemical_mixed_geometry import (
        add, sub, mul, dot, cross, det3, pd, move, shift, ZERO, UNIT)
else:
    from chemical_mixed_geometry import (
        add, sub, mul, dot, cross, det3, pd, move, shift, ZERO, UNIT)

SPEC = Path(__file__).with_name('data') / 'chemical_exchange_geometry.json'
ROW = ('D6', 'R6', 'R5', 'P')
CONTACTS = tuple((m, ROW[(i+t) % 4])
                 for i, m in enumerate(ROW) for t in (0, 1))
N = (1, 1, -1)
FREQ = (20, 20, 49, 1)
S = UNIT


def load():
    data = json.loads(SPEC.read_text())
    assert data['unit'] == '1e-8 angstrom'
    T = {m: tuple(map(tuple, (data['T1'], data['T2'], data[m]['T3']))) for m in ROW}
    P = {m: {k: tuple(v) for k, v in data[m]['positions'].items()} for m in ROW}
    for m in ROW:
        assert P[m]['B'] == ZERO
        assert all(len(x) == 3 and all(type(y) is int for y in x)
                   for x in T[m] + tuple(P[m].values()))
    assert T['P'] == ((0,530000000,530000000), (530000000,0,530000000),
                      (530000000,530000000,0))
    return T, P


def lengths(m, i):
    if m == 'P':
        return (1, 2, 3)
    return (1 if i else int(m[1]),)


def head(m, i):
    return 'A'+str(i % 2) if m == 'D6' else 'A'


def se(i, l, k):
    return f's{i}{l}{k}'


def ge(k):
    return k[0] in 'AB'


def paths(m):
    for i in range(4):
        for j in lengths(m, i):
            yield ((head(m, i),) + tuple(se(i,j,k) for k in range(j))
                   + ('B',)), mul(-1, shift(i))
    if m == 'D6':
        for k in ('S0', 'S1'):
            yield ('A0', k, 'A1'), ZERO


def oriented(m, a, n, b, z):
    if (z[2],z[1],z[0]) > ZERO or (z == ZERO and a < b):
        return (m,a,n,b,z)
    return (n,b,m,a,mul(-1,z))


def topology(P):
    bonds = {}
    for m in ROW:
        seen = set()
        for ps, off in paths(m):
            seen.update(ps)
            for a,b in zip(ps,ps[1:]):
                z = off if b == 'B' else ZERO
                for n in ([l for l,u in CONTACTS if u == m] if z[2] else [m]):
                    key = oriented(m,a,n,b,z)
                    assert key not in bonds
                    bonds[key] = (237 if ge(a) or ge(b) else 235)*S//100
        assert seen == P[m].keys()
    return bonds


def sq(v):
    return dot(v,v)


def check_layers(T, P):
    pp = sum((list(p.values()) for p in P.values()), [])
    x = [dot(p,N) for p in pp]
    h = [dot(t[2],N) for t in T.values()]
    gap = 2*min(h)-max(x)+min(x)
    assert gap > 0 and gap**2 > 3*(5*S)**2
    for i in range(2):
        extent = max(p[i] for p in pp) - min(p[i] for p in pp)
        assert extent < 8*S and max(abs(t[2][i]) for t in T.values()) < 8*S
    assert 4*530000000-16*S > 5*S
    volumes = [det3(*T[m]) for m in ROW]
    tot = dot(FREQ,volumes)
    rho = F(1000*S**3, tot)
    assert abs(rho-F('0.03359')) < F(1,10**11)
    return volumes, rho, gap


def compatible(m,a,b,z):
    if m == 'P' and z == ZERO and a.startswith('s') and b.startswith('s'):
        return a[1] != b[1] or a[2] == b[2]
    return True


def check_pairs(T, P):
    expected = topology(P)
    assert len(expected) == 84
    found = set()
    shortest = interface = (10*S)**2
    longest = 0
    count = 0
    groups = tuple((m,m,0) for m in ROW) + tuple((m,n,1) for m,n in CONTACTS)
    for m,n,k in groups:
        for i,j in product(range(-3,4),repeat=2):
            z = (i,j,k)
            if (k,j,i)<ZERO:
                continue
            t = move(T[n],z)
            for a,x in P[m].items():
                for b,y in P[n].items():
                    if z == ZERO and a >= b:
                        continue
                    if not compatible(m,a,b,z):
                        continue
                    count += 1
                    d = sq(sub(add(y,t), x))
                    key = (m,a,n,b,z)
                    if d*16 < 121*S*S:
                        assert key in expected
                        r = expected[key]
                        assert (r-3)**2 < d < (r+3)**2
                        longest = max(longest,d)
                        found.add(key)
                    else:
                        assert 10**6*d > (2909*S)**2, key
                        shortest = min(shortest,d)
                        if m != n:
                            interface = min(interface,d)
    assert found == expected.keys()
    assert shortest*100000**2 > (290956*S)**2
    assert interface*100000**2 > (291164*S)**2
    return count,len(found),shortest,interface,longest


def stars(T, P):
    for m in ROW:
        for ls in product(*(lengths(m,i) for i in range(4))):
            for a in sorted(set(head(m,i) for i in range(4))):
                arms = [P[m][se(i,l,0)] for i,l in enumerate(ls) if head(m,i) == a]
                if m == 'D6':
                    arms.extend([P[m]['S0'],P[m]['S1']])
                yield m, a, tuple(sub(x,P[m][a]) for x in arms)
    for m,n in CONTACTS:
        u = (m,m,m,n)
        for ls in product(*(lengths(u[i],i) for i in range(4))):
            yield m, 'B', tuple(add(P[u[i]][se(i,l,l-1)], move(T[u[i]],shift(i)))
                                for i,l in enumerate(ls))


def angle(a,b):
    d,den = dot(a,b), sq(a)*sq(b)
    assert 10000*d*d < (93 if d < 0 else 27)**2*den
    return degrees(acos(d/sqrt(den)))


def check_stars(T,P):
    g = []
    v = 100*S**3
    total = 0
    for m,a,u in stars(T,P):
        total += 1
        assert len(u)==4
        for w in combinations(u,3):
            t = abs(det3(*w))
            v = min(v,t)
            assert t*100 > 191*S**3
        g.extend(angle(x,y) for x,y in combinations(u,2))
    D = P['D6']
    ring = abs(det3(*(sub(D[k],D['A0']) for k in ('A1','S0','S1'))))
    assert 100*ring > 313*S**3
    assert all(sq(sub(D[k],D['A0'])) < (3999*(S//1000))**2
               for k in ('A1','S0','S1'))
    assert total == 201, total
    return total,min(g),max(g),v,ring


def check_axes(T,P):
    angles = []
    ranks = []
    for m in ROW:
        for ps,z in paths(m):
            start = P[m][ps[0]]
            q = [sub(P[m][k],start) for k in ps]
            q[-1] = add(q[-1],move(T[m],z))
            assert max(map(sq,q)) < (7*S)**2
            angles.extend(angle(sub(a,b),sub(c,b)) for a,b,c in zip(q,q[1:],q[2:]))
            rows = [mul(237*S//100, sub(b,a))+cross(a,sub(b,a)) for a,b in zip(q,q[1:])]
            if len(rows)>6:
                rows = list(zip(*rows))
            d = (237*S//100)*(2371*S//1000)
            mat = [[100**2*dot(r,s)-int(i==j)*(24*d)**2
                    for j,s in enumerate(rows)] for i,r in enumerate(rows)]
            assert pd(mat) > 0,(m,ps)
            ranks.append(len(rows))
    assert len(ranks) == 26
    return len(ranks),min(angles),max(angles)


# Auxiliary letters used only for the separated substitutions of D4.
E0 = (1,0,0)
U0 = (0,1,1)
V0 = (3,-2,-2)
C0 = (1,1,0)
CENTER = C0, 's232'
ES = E0, 's210'
FS = U0, 's031'
# In each local packet x=1 means the short e. y=1 means the original F.
# H uses (0,1),(1,0), S uses (1,1),(0,0).
def slots():
    e = {x: tuple((E0,se(2,l,k)) for k in range(l))
         for x,l in [(1,1),(0,3)]}
    f = {y: tuple((z,se(i,l if y else 2,k)) for z,l in [(U0,3),(V0,1)]
                  for i in (0,1) for k in range(l if y else 2)) for y in (0,1)}
    return e,f


def radius(x):
    """Exact squared lengths from integer milliangstroms."""
    return (x*(S//1000))**2


def guard(T, P):
    if __package__:
        from .diamond_defects import guarded_labels
    else:
        from diamond_defects import guarded_labels
    H,Smap = (guarded_labels(x) for x in (True,False))
    e,f = slots()
    row,pts = T['P'],P['P']
    vk = (128,0,0)
    for labels,xx in ((H,(0,1)),(Smap,(1,0))):
        def chain(z,i):
            return 2-labels.get(((sum(z),-z[0],-z[1],-z[2]),i),0)
        for dx,x,y in ((ZERO,xx[0],1),(vk,xx[1],0)):
            assert chain(add(dx,C0),2) == 3
            for z,name in e[x]+f[y]:
                assert chain(add(dx,z),int(name[1])) == int(name[2])
    # Check translation equality outside the five special bridges on both packets.
    for labels in (H,Smap):
        def core(dx):
            out = {}
            for (v,i),w in labels.items():
                z = sub(mul(-1,v[1:]),dx)
                if max(map(abs,z)) <= 12:
                    out[z,i] = w
            return out
        orig,rep = core(ZERO),core(vk)
        assert {k for k in orig.keys() | rep.keys() if orig.get(k) != rep.get(k)} == (
            {(E0,2)} | {(z,i) for z in (U0,V0) for i in (0,1)})
    assert set(k for k in H if H[k]!=Smap[k]) == {
        ((1,-1,0,0),2), ((129,-129,0,0),2)}
    def point(a):
        z,k=a
        return add(move(row,z),pts[k])
    def d(a,b):
        return sq(sub(point(a),point(b)))
    E,Fm = sum(e.values(),()),sum(f.values(),())
    assert len(E) == 4 and len(Fm) == 16
    crosspairs = sorted((d(a,b),a,b) for a in E for b in Fm)
    q,ae,af = crosspairs[0]
    assert (ae,af) == (ES,FS)
    assert radius(12208) < q < radius(12209)
    assert 100*q < (122083*(S//1000))**2
    assert crosspairs[1][0] > radius(12534)
    # Possible roots form a superset. Only the third Se count at C0 is used.
    assert all(sq(sub(p,pts['A'])) < (5*S)**2 for p in pts.values())
    assert 4*530000000-10*S > 11*S
    hits = []
    for h in product(range(-3,4),repeat=3):
        z = add(E0,h)
        for k in pts:
            if z == C0 and k.startswith('s2') and k[2] != '3':
                continue
            root = z,k
            A = sorted((d(root,a),a) for a in E)
            B = sorted((d(root,b),b) for b in Fm)
            far = max(A[0][0],B[0][0])
            if far < radius(6700):
                hits.append((root,A,B))
    assert len(hits)==1 and hits[0][0] == CENTER
    root,A,B = hits[0]
    assert A[0][1] == ES and B[0][1] == FS
    assert radius(6227) < A[0][0] < radius(6228)
    assert radius(6642) < B[0][0] < radius(6643)
    assert radius(6330) < A[1][0] < radius(6340)
    assert A[2][0] > radius(7490) and B[1][0] > radius(7280)
    assert ES in e[1] and ES not in e[0] and FS in f[1] and FS not in f[0]
    return q,crosspairs[1][0],A[0][0],B[0][0]


def run():
    T,P=load()
    volumes,rho,gap=check_layers(T,P)
    pairs,hits,rmin,rface,rmax=check_pairs(T,P)
    count,amin,amax,v,ring=check_stars(T,P)
    n,bmin,bmax=check_axes(T,P)
    q=guard(T,P)
    print('layer volumes', [v/S**3 for v in volumes])
    print('mean density at 20%',float(rho),'two-layer gap',gap/S/sqrt(3))
    print('candidate pairs, bond types',pairs,hits)
    print('nonbond, interface, max bond',sqrt(rmin)/S,sqrt(rface)/S,sqrt(rmax)/S)
    print('Ge stars, degree range, triple min, ring',count,amin,amax,v/S**3,ring/S**3)
    print('chain types, Se angle range',n,bmin,bmax)
    print('two nearest crossed pairs, distances from joint root',
          [sqrt(x)/S for x in q])


if __name__=='__main__':
    run()
