"""Integer audit of the independent six-ring chemistry in CHEMICAL_CLOSURE.md.

All decisions use exact integer/rational arithmetic. The printed distances and
angles are floating descriptions of rigorously tested inequalities. This
standalone checker uses no optimizer or numerical library.
"""
from fractions import Fraction as Fr
from itertools import product, combinations
from math import sqrt, acos, degrees
from pathlib import Path
import json
import sys

WIDE = __name__ == "__main__" and "--wide" in sys.argv[1:]
FILE = "chemical_ring_wide.json" if WIDE else "chemical_ring_geometry.json"
PATH = Path(__file__).resolve().parents[1]/"research"/"data"/FILE
record = json.loads(PATH.read_text())
D = record["unit_A_denominator"]
basis = tuple(map(tuple, record["lattice_rows"]))
X = tuple(map(tuple, record["sites"]))
shifts = (record["g_replacements"], record["s_replacements"])
alternative = {int(i): (j, tuple(a)) for j, block in enumerate(shifts)
               for i, a in block.items()}
assert D == 10**9 and len(X) == 108
assert set(alternative) == {0, 12, 13, 16, 17, 22, 25, 30}
assert set(shifts[0]).isdisjoint(shifts[1])
assert set(shifts[1]) == {"30"}

O = (0, 0, 0)
E = (O, (1,0,0), (0,1,0), (0,0,1))
reps = tuple(product(range(3), (0,), range(2)))


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def norm2(x):
    return dot(x,x)


def cross(a,b):
    return tuple(a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3))


def det3(a,b,c):
    return dot(a, cross(b,c))


def det(q):
    """Bareiss determinant with integer pivoting."""
    a = [list(r) for r in q]
    sign, prev, n = 1, 1, len(a)
    for i in range(n-1):
        for j in range(i,n):
            if a[j][i]:
                if j!=i:
                    a[i],a[j] = a[j],a[i]
                    sign = -sign
                break
        else:
            return 0
        for t in range(i+1,n):
            for k in range(i+1,n):
                num = a[i][i]*a[t][k]-a[i][k]*a[t][i]
                assert num%prev == 0
                a[t][k] = num//prev
        prev = a[i][i]
    return sign*a[-1][-1]


def representative(z):
    x,y,t = z
    return (x-y-t//2)%3, 0, t%2


def lift(t):
    return tuple(dot(t,col) for col in zip(*basis))


def ge(z, typ):
    u = representative(z)
    return 2*reps.index(u)+typ, sub(z,u)


def types(z,j):
    """Find the candidate ring from its six geometric vertices; no fitted graph."""
    a = z
    b = sub(z,E[j])
    found = []
    if j != 3:
        for e in (O, E[1], sub(E[1],E[2])):
            y = sub(z,e)
            if representative(y)[0] != 0:
                continue
            seq = (y, y, add(y,E[1]), sub(add(y,E[1]),E[2]),
                   sub(add(y,E[1]),E[2]), sub(y,E[2]), y)
            for k in range(6):
                if (seq[k],seq[k+1]) == ((a,b) if k%2==0 else (b,a)):
                    found.append((y,k))
    if not found:
        return [(1,None,15)]
    assert len(found) == 1
    y,k = found[0]
    out = [(1 if k%2 == 0 else 5, y, 1)]
    if k == 3:
        out += [(l,y,1<<(l-1)) for l in (2,3,4)]
    else:
        out.append((3,y,14))
    return out


def key(u,v):
    (i,r),(j,t) = u,v
    if i < j:
        return i,j,sub(t,r)
    return j,i,sub(r,t)


def graph():
    labels = [(None,15)]*12
    bonds, branches = {}, []
    stars = [dict() for _ in X]
    for z in reps:
        for j in range(4):
            for l, owner, mask in types(z,j):
                start = len(labels)
                labels += [(owner,mask)]*l
                chain = [ge(z,0)] + [(i,O) for i in range(start,start+l)]
                chain.append(ge(sub(z,E[j]),1))
                branches.append(chain)
                for u,v in zip(chain,chain[1:]):
                    k = key(u,v)
                    assert k not in bonds
                    bonds[k] = (237 if k[0]<12 else 235)*D//100
                    for (i,r),(m,t) in ((u,v),(v,u)):
                        leg = j if i<12 else (u[0] == i)
                        stars[i].setdefault(leg,[]).append((m,sub(t,r)))
    assert len(labels) == len(X) and len(bonds)==136 and len(branches)==40
    return labels,bonds,branches,stars


labels,bonds,branches,stars = graph()


def compatible(items):
    owners = {}
    for i,t in items:
        y,mask = labels[i]
        if y is None:
            continue
        a = add(y,t)
        owners[a] = owners.get(a,15)&mask
        if not owners[a]:
            return False
    return True


def choices(items):
    """A bit belongs to a translated primitive motif, not to an atom number."""
    keys = sorted({(alternative[i][0],t) for i,t in items if i in alternative})
    for bits in product((0,1),repeat=len(keys)):
        env = dict(zip(keys,bits))
        coords = []
        for i,t in items:
            v = X[i]
            if i in alternative and env[alternative[i][0],t]:
                v = alternative[i][1]
            coords.append(add(v,lift(t)))
        yield env, coords


vol = det3(*basis)
assert vol > 0
dual = tuple(cross(basis[i-2],basis[i-1]) for i in range(3))


def images(i,j):
    """All physical translations with possible distance <= 4.12 Angstrom."""
    r = 412*D//100
    out = set()
    def options(a):
        return [X[a],alternative[a][1]] if a in alternative else [X[a]]
    for a,b in product(options(i),options(j)):
        v = sub(b,a)
        steps = []
        for c in dual:
            A, B = dot(v,c), r*sum(map(abs,c))
            steps.append(range(-((A+B)//vol), (B-A)//vol+1))
        for t in product(*steps):
            if i==j and t <= O:
                continue
            if representative(t)==O:
                out.add(t)
    return out


def audit_images():
    all_bonds, ge_pairs, se_pairs = set(),set(),set()
    cnt = 0
    err, near, sfar = 0.,100.,100.
    gg,ss = (0,9,(-3,0,0)), (30,53,(-2,0,2))
    fixed_ss = (16,107,(-3,0,0))
    for i in range(len(X)):
        for j in range(i,len(X)):
            for t in images(i,j):
                group = [(i,O),(j,t)]
                if not compatible(group):
                    continue
                k = i,j,t
                for env, (a,b) in choices(group):
                    cnt += 1
                    q = norm2(sub(a,b))
                    if k in bonds:
                        all_bonds.add(k)
                        l = bonds[k]
                        assert (l-100)**2 < q < (l+100)**2
                        err = max(err,abs(sqrt(q)-l)/D)
                        continue
                    assert q > ((2899 if WIDE else 2935)*D//1000)**2, (k,env,sqrt(q)/D)
                    near = min(near,sqrt(q)/D)
                    if j<12 and q <= (412*D//100)**2:
                        ge_pairs.add(k)
                        l = (388 if k==gg and env[0,O] else 358)*D//100
                        assert (l-100)**2 < q < (l+100)**2, (k,sqrt(q)/D)
                    if i>=12:
                        if k in {ss,fixed_ss}:
                            se_pairs.add(k)
                            l = (3225 if k==ss and env[1,O] else 3075)*D//1000
                            assert (l-100)**2 < q < (l+100)**2
                        else:
                            assert q > ((3155 if WIDE else 3159)*D//1000)**2, (k,env,sqrt(q)/D)
                            sfar = min(sfar,sqrt(q)/D)
    assert all_bonds == set(bonds)
    assert len(ge_pairs)==12 and gg in ge_pairs
    for i,j,t in ge_pairs:
        for _, (a,b) in choices([(i,O),(j,t)]):
            assert norm2(sub(a,b)) < (412*D//100)**2
    assert se_pairs == {ss,fixed_ss}
    assert all(labels[i][0] is None for k in se_pairs for i in k[:2])
    return dict(images=cnt, max_bond_error=err, min_nonbond=near,
                min_remaining_SeSe=sfar)


def audit_stars():
    cnt = [0,0]
    angles = [[],[]]
    volume = 1 << 200
    for i,star in enumerate(stars):
        idx = int(i>=12)
        assert len(star) == (4 if i<12 else 2)
        for legs in product(*star.values()):
            items = [(i,O),*legs]
            if not compatible(items):
                continue
            for _,points in choices(items):
                cnt[idx]+=1
                rays = [sub(y,points[0]) for y in points[1:]]
                if i<12:
                    v = max(abs(det3(*xyz)) for xyz in combinations(rays,3))
                    volume = min(volume, v)
                    assert v > D**3
                for u,v in combinations(rays,2):
                    w = dot(u,v)
                    norm_product = norm2(u)*norm2(v)
                    limits = [(811,159), (840,246)] if WIDE else [(744,159), (778,192)]
                    bound = limits[idx][int(w>=0)]
                    assert (1000*w)**2 < bound**2*norm_product
                    angles[idx].append(degrees(acos(w/sqrt(norm_product))))
    return dict(Ge_stars=cnt[0], Se_stars=cnt[1],
                Ge_angles=(min(angles[0]),max(angles[0])),
                Se_angles=(min(angles[1]),max(angles[1])),
                min_Ge_triplet_volume=volume/D**3)


def audit_screws():
    cnt = 0
    for chain in branches:
        assert compatible(chain)
        for _,points in choices(chain):
            cnt += 1
            points = [sub(y,points[0]) for y in points]
            axes = [sub(b,a)+cross(a,b) for a,b in zip(points,points[1:])]
            assert det([[dot(u,v) for u in axes] for v in axes]) > 0
    return dict(chain_cases=cnt)


def audit_counts():
    density = Fr(10*D**3,vol)
    assert abs(density - Fr(3359,100000)) < Fr(1,10**9)
    beta = Fr(28,125)
    q = 1-(5+beta)/8
    ge_window = (12-Fr(12,25))/6
    se_window = (1+Fr(407,625))/24
    assert (q,ge_window,se_window)==(Fr(347,1000), Fr(48,25), Fr(43,625))
    return dict(density=float(density), q=float(q),
                GeGe=float(ge_window), SeSe=float(se_window))


def chemistry_probability(items, env):
    """Only at x=1/5. A ring then uses either I or the middle II length."""
    prob = Fr(1)
    owners = {}
    for i,t in items:
        y, mask = labels[i]
        if y is not None:
            owners[add(y,t)] = owners.get(add(y,t),15)&mask
    for mask in owners.values():
        prob *= Fr(97*bool(mask&1) + 28*bool(mask&4),125)
    for (kind,_),value in env.items():
        p = [Fr(12,25), Fr(218,625)][kind]
        prob *= p if value else 1-p
    return prob


def audit_wide():
    result = [Fr(0)]*4
    eps = 10**100
    for i in range(len(X)):
        for j in range(i,len(X)):
            if i<12<=j:
                continue
            for t in images(i,j):
                items = [(i,O),(j,t)]
                if not compatible(items):
                    continue
                for env,(a,b) in choices(items):
                    q = norm2(sub(a,b))
                    prob = chemistry_probability(items,env)
                    if not prob:
                        continue
                    for k,(lo,hi) in enumerate([(340,380),(289,315),(274,330),(274,332)]):
                        if (k==0) != (i<12):
                            continue
                        l,h = lo*D//100,hi*D//100
                        if l*l <= q <= h*h:
                            result[k] += prob/(6 if i<12 else 24)
                        eps = min(eps,abs(q-l*l),abs(q-h*h))
    assert result[0]==Fr(48,25) and result[1]==Fr(43,625)
    expected = ((Fr(179417,625000),Fr(3963419,1875000)) if WIDE else
                (Fr(4546579,1875000),Fr(487799,187500)))
    assert tuple(result[2:]) == expected
    assert 10000*eps > D**2
    return dict(SeSe_wide_exact=str(result[2]), SeSe_wide=float(result[2]),
                SeSe_332=str(result[3]),SeSe_332_float=float(result[3]),
                min_squared_radius_gap=eps/D**2)


def audit():
    return {**audit_images(), **audit_stars(),
            **audit_screws(), **audit_counts(), **audit_wide()}


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ['--wide']):
        raise SystemExit('Expected no arguments or --wide')
    print(json.dumps(audit(),indent=2))
