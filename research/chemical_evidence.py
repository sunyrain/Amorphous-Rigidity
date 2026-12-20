"""GeSe4 NMR and star feasibility. The default checks need only the stdlib.

Run from the project root with python3 -B research/chemical_evidence.py.
Only --generate-covers needs SciPy. The resulting dual inequalities are
checked directly on integer coordinates and rational weights.
"""
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path

DATA = Path(__file__).with_name("data")
WITNESSES = DATA / "chemical_evidence" / "covers.json"
CENTRES = DATA / "gese_md_elastic" / "antipas_ge_se4.csv"
DIGEST = "7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08"
BOXES = ((45042000, 45016000, 45028000), (45042210, 45016220, 45028420))
RADII = (275, 300, 310, 315, 320)  # hundredths of an angstrom

# Each row contains the displacements of the four edge colors on Z/n,
# the k labels for A(c), then B(c). Every column is an actual direction.
CERTS = (
    ('0000','2110','0112'),
    ('0001','0211 2200','2011 0220'),
    ('0000','2110','1012'),
    ('0123','2200 2020 1111 0202 2002','2200 0022 0022 1111 0220'),
    ('0123','1120 1111 0112 1021 2101','1021 0211 1111 1210 1201'),
    ('0000','2011','2200'),
    ('0001','2200 1201','2020 0211'),
    ('0000','2110','1021'),
    ('0011','1012 2110','2101 1021'),
    ('0013','2110 0022 2101 1111','1210 1111 1201 0022'),
    ('0013','1111 1012 2200 1021','2200 0112 1111 0121'),
    ('0011','1111 1111','2200 0022'),
    ('0001','0202 1021 1210','1210 0121 0202'),
    ('0011','2200 1111 0022','2200 0022 1111'),
)


def margins(y):
    """Nonnegative margins in (8q,8C,h0,h3,h4)."""
    t, c, h0, h3, h4 = y
    h2 = t-1+h0-2*h3-3*h4
    h1 = 1-h0-h2-h3-h4
    return (h0, h1, h2, h3, h4, t-4*h3-8*h4, c, t-c, 8-3*t-c)


def solution(rows):
    a = [list(map(F, r)) for r in rows]
    for i in range(len(a)):
        k = next((j for j in range(i, len(a)) if a[j][i]), None)
        if k is None:
            return None
        a[i], a[k] = a[k], a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for k in range(len(a)):
            if k != i:
                a[k] = [x-a[k][i]*y for x,y in zip(a[k],a[i])]
    return tuple(row[-1] for row in a)


def vertices():
    # Five independent active facets among nine. No floating point.
    base = margins([0]*5)
    cols = [margins([int(i == j) for i in range(5)]) for j in range(5)]
    matrix = [[a-b for a in row]+[-b] for row,b in zip(zip(*cols),base)]
    points = set()
    for rows in combinations(matrix, 5):
        y = solution(rows)
        if y is not None and min(margins(y)) >= 0:
            points.add(y)
    return points


def template(cert):
    shifts, a, b = cert
    shifts = list(map(int, shifts))
    a, b = ([tuple(map(int, word)) for word in side.split()] for side in (a, b))
    n = len(a)
    assert len(b) == n and len(shifts) == 4 and shifts[0] == 0
    assert gcd(n,*shifts) == 1
    assert all(len(x) == 4 and max(x) <= 2 and sum(x) == 4 for x in a+b)
    j = [0]*(2*n)
    links = Counter()
    for i, row in enumerate(a):
        for d, x in enumerate(row):
            z = (i-shifts[d])%n
            length = x+b[z][d]
            assert 1 <= length <= 4
            links[length] += 1
            if length == 1:
                j[i] += 1
                j[n+z] += 1
    assert sum(k*v for k,v in links.items()) == 8*n
    y = (F(links[1], n), F(links[3], n), *(F(j.count(t), 2*n) for t in (0,3,4)))
    assert margins(y)[:5] == tuple(F(j.count(t), 2*n) for t in range(5))
    return y


def closed_c4(A,B,C,h):
    """Exact feasibility of the projection onto three NNN and five Ge bins."""
    q = A+B+C
    if len(h) != 5 or sum(h) != 1 or sum(i*v for i,v in enumerate(h)) != 8*q:
        return False
    return A == 0 and min(margins((8*q, 8*C, h[0], h[3], h[4]))) >= 0


def c1stars(A,B,C,z):
    """Fractions of 1115,1124,1133,1223,2222 at a critical C1 Ge."""
    return (8*A, 4*(B-2*A), z, 8*C-2*z, 1-4*B-8*C+z)


def c1local(A,B,C):
    return min(A,C,B-2*A,F(1,4)-B-C) >= 0


def nnn(p):
    """Chain number fractions, indexed from 1. No unbound selenium."""
    assert sum(p.values()) == 1 and sum(i*v for i,v in p.items()) == 2
    A = sum(max(0,i-4)*v for i,v in p.items())*F(1,2)
    B = sum(v for i,v in p.items() if i >= 4)
    C = p.get(3,0)*F(1,2)
    excess = sum(max(0,i-5)*v for i,v in p.items())*F(1,2)
    assert A+B+C == p.get(1,0)*F(1,2)
    return A,B,C,excess


def geometric(q):
    t = 2*q
    return q*t*t, q*2*t*(1-t), q*(1-t)**2


def nmr_budgets():
    # Bureau et al. (2003), Table 1, a line. Lower end with ±4 points.
    # Kibalchenko et al. (2011), Table 2 and accompanying assignment.
    a = F(42,100)
    grouped = (F(33,100),F(24,100),F(43,100))
    for name,Q in [('C1',F(3,8)),('C4',F(1,3))]:
        ratio = a*(1-Q)/(Q*(1-a))
        tv = sum(abs(x-y) for x,y in zip(grouped,(Q,1-2*Q,Q)))/2
        assert tv == grouped[2]-Q
        yield name, Q, a-Q, ratio, tv


def coordinates():
    assert sha256(CENTRES.read_bytes()).hexdigest() == DIGEST
    with CENTRES.open() as fp:
        rows = list(DictReader(fp))
    assert [int(r['id']) for r in rows] == list(range(1,3001))
    assert [r['species'] for r in rows] == ['Ge']*600+['Se']*2400
    return [tuple(int(r[k]) for k in 'xyz') for r in rows]


def candidates(coords,box,R):
    """Exact periodic squared distance search. Bucket widths >= R."""
    assert min(box) > 12*R
    n = [L//R for L in box]
    buckets = defaultdict(list)
    out = {}
    offsets = list(product((-1,0,1),repeat=3))
    for i,p in enumerate(coords):
        key = tuple(x%L*k//L for x,L,k in zip(p,box,n))
        for off in offsets:
            near = tuple((x+d)%k for x,d,k in zip(key,off,n))
            for j in buckets.get(near,()):
                sq = sum(((a-b+L//2)%L-L//2)**2 for a,b,L in zip(p,coords[j],box))
                if sq <= R*R:
                    out[j,i] = sq
        buckets[key].append(i)
    return out


def chains(edges):
    """All consecutive Se sets with some distinct terminal Ge pair.

    A five-chain is called paired if each end admits three further
    single-Se bridges to distinct Ge, avoiding the five Se of the chain.
    Simultaneous availability of the two stars is deliberately relaxed.
    """
    neigh = [set() for i in range(3000)]
    ge = [set() for i in range(3000)]
    for i,j in edges:
        if i >= 600:
            neigh[i].add(j)
            neigh[j].add(i)
        elif j >= 600:
            ge[j].add(i)
            neigh[i].add(j)

    def three(v,used):
        choices = [ge[s]-{v} for s in neigh[v]-used if len(ge[s]) >= 2]
        return any(len(a|b) >= 2 and len(a|c) >= 2 and len(b|c) >= 2 and
                   len(a|b|c) >= 3 for a,b,c in combinations(choices,3))

    possible = {v for v in range(600) if three(v,set())}
    eligible = set()
    paths = {3:set(),4:set(),5:set(),'paired':set()}

    def visit(seq):
        i, j = seq[0],seq[-1]
        k = len(seq)
        if k >= 3 and i < j and ge[j] and len(ge[i]|ge[j]) >= 2:
            key = tuple(sorted(seq))
            paths[k].add(key)
            if k == 5:
                used = set(seq)
                left = {u for u in ge[i]&possible if three(u,used)}
                right = {v for v in ge[j]&possible if three(v,used)}
                if left and right and len(left|right) >= 2:
                    paths['paired'].add(key)
                    eligible.update(u for u in left if right-{u})
                    eligible.update(v for v in right if left-{v})
        if k < 5:
            for x in neigh[j]:
                if x not in seq:
                    visit(seq+(x,))
    for s in range(600,3000):
        if ge[s]:
            visit((s,))
    return paths, len(possible), len(eligible)


def constraints(paths):
    c4 = {row: length-2 for length in (3,4) for row in paths[length]}
    return {
        'short4': c4,
        'short5': {**c4,**{row:3 for row in paths[5]}},
        'paired5': {**c4,**{row:3 for row in paths['paired']}},
        'count4': {row:1 for row in paths[4]},
        'count5': {row:1 for row in paths[5]},
    }


def make_cover(rows):
    """A numerical suggestion only. Repair, then verify rationally."""
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    keys = sorted(rows)
    i,j = zip(*[(k,v-600) for k,row in enumerate(keys) for v in row])
    A = csr_matrix(([1]*len(i),(i,j)),shape=(len(keys),2400))
    res = linprog([1]*2400,-A,[-rows[k] for k in keys])
    assert res.success
    lam = {600+i:max(F(0), F(float(v)).limit_denominator(1000)) for i,v in enumerate(res.x)}
    for row in keys:
        d = rows[row]-sum(lam[i] for i in row)
        if d > 0:
            lam[row[0]] += d
    out = defaultdict(list)
    for i,a in sorted(lam.items()):
        if a:
            out[str(a)].append(i+1)
    return dict(sorted(out.items()))


def verify_cover(rows,encoded):
    """Decode with one-based source ids and check every path inequality."""
    lam = defaultdict(F)
    for k,ids in encoded.items():
        a = F(k)
        assert a > 0
        for j in ids:
            assert 601 <= j <= 3000 and j-1 not in lam
            lam[j-1] = a
    assert all(sum(lam[i] for i in row) >= w for row,w in rows.items())
    return sum(lam.values())


def long_bonds(q,eligible,U):
    """Lower bounds per 3000-site cell. C4 only makes sense for q<=1/3."""
    Q = q*2400
    F5 = max(F(0),Q-600)
    # x+y, the number of long 3-5 chains, is at least L.
    L = max(F(0),F5-U['count5'],(Q-U['short5'])/3)
    c1 = max(L,(F5-F(eligible,2)+L)/2)
    c4 = max(F(0),(Q-U['short4'])/2,(4*q-1)*1200-U['count4'])
    return c1, c4 if q <= F(1,3) else None


def rmc(generate=False):
    coords = coordinates()
    covers = {} if generate else json.loads(WITNESSES.read_text())
    tables = [candidates(coords,box,10000*max(RADII)) for box in BOXES]
    result = {}
    for r in RADII:
        e1,e2 = ({e for e,s in t.items() if s <= (10000*r)**2} for t in tables)
        assert e1 == e2
        paths, possible, eligible = chains(e1)
        rows = constraints(paths)
        if generate:
            covers[str(r)] = {k:make_cover(d) for k,d in rows.items()}
        bounds = {k:verify_cover(d,covers[str(r)][k]) for k,d in rows.items()}
        result[r] = (len(e1),tuple(map(len,paths.values())),possible,eligible,bounds)
    if generate:
        WITNESSES.parent.mkdir(parents=True,exist_ok=True)
        WITNESSES.write_text(json.dumps(covers,sort_keys=True,separators=(',',':'))+'\n')
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate-covers',action='store_true')
    flags = parser.parse_args()
    ledger = [template(cert) for cert in CERTS]
    assert len(set(ledger)) == 14 and set(ledger) == vertices()
    print('8q 8C h0 h1 h2 h3 h4')
    for y in ledger:
        print(' '.join(map(str,y[:2]+margins(y)[:5])))
    print('NMR hypothesis, q ceiling, leakage, response ratio, grouped TV')
    for row in nmr_budgets():
        print(*row)
    print('r, pairs, path counts, Ge counts, certified upper bounds')
    for r, (edges, paths, u,v,bounds) in rmc(flags.generate_covers).items():
        print(r, edges, paths, u, v, {k:str(t) for k,t in bounds.items()})
        print('long bonds at q>=.292:', *long_bonds(F(292,1000),v,bounds))
