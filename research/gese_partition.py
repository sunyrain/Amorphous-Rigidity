"""Partition and compact-motion certificates for archived periodic contact envelopes.

All geometric decisions are integer. The only compiled step is a sparse
prime-field elimination (gese_partition.cpp). A model of covalent bonds is
NOT reconstructed. See GESE_PARTITION.md for quantifiers and the proof.
"""
import argparse
import csv
import json
import subprocess
from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache
from hashlib import sha256
from heapq import heapify, heappop, heappush
from itertools import combinations, product
from pathlib import Path
from typing import NamedTuple

DATA = Path(__file__).resolve().parent / 'data' / 'gese_partition'
CENTRES = DATA.parent / 'gese_md_elastic' / 'antipas_ge_se4.csv'
CSV_HASH = '7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08'
LMP_HASH = 'f832b8e47bc8ea4fe14489b7118ef532f84bc99218aa9e6af946584c8d01beee'
REPORTED = (45042000, 45016000, 45028000)
IMAGE_MODE = (45042210, 45016220, 45028420)
P = 1000000007
ZERO = (0, 0, 0)


class Cell(NamedTuple):
    name: str
    frame: int
    unit: int
    box: tuple
    x: list
    ge: list


def antipas(image=False):
    assert sha256(CENTRES.read_bytes()).hexdigest() == CSV_HASH
    with CENTRES.open() as fp:
        rows = list(csv.DictReader(fp))
    assert [int(a['id']) for a in rows] == list(range(1, 3001))
    assert [a['species'] for a in rows] == ['Ge']*600+['Se']*2400
    box = IMAGE_MODE if image else REPORTED
    x = [tuple(int(a[k]) % b for k, b in zip('xyz', box)) for a in rows]
    return Cell('image' if image else 'header', 1, 10**6, box, x,
                [a['species'] == 'Ge' for a in rows])


def liu(path):
    """Read the authors' INITIAL condition. Certify all 27 translations."""
    assert sha256(path.read_bytes()).hexdigest() == LMP_HASH
    u, L = 100000, 1535000
    lines = path.read_text().splitlines()
    assert lines[2] == '3240 atoms' and lines[14] == 'Atoms # atomic'
    assert all(t.split()[:2] == ['-15.35', '30.7'] for t in lines[5:8])
    blocks = defaultdict(list)
    for idx, line in enumerate(lines[16:], 1):
        k, typ, *raw = line.split()
        assert idx == int(k) and typ in ('1', '2') and len(raw) == 3
        x = [Decimal(y)*u for y in raw]
        assert all(int(y) == y and -L <= y < 2*L for y in x)
        blocks[typ, tuple(int(y) % L for y in x)].append(tuple(int(y)//L for y in x))
    assert len(blocks) == 120
    assert all(sorted(b) == list(product(range(-1, 2), repeat=3)) for b in blocks.values())
    ge = [t == '1' for t, _ in blocks]
    assert sum(ge) == 40
    return Cell('GeSe2_input', 1, u, (L,)*3, [x for _, x in blocks], ge)


def md(path):
    if __package__:
        from .gese_evidence_atoms import frames
    else:
        from gese_evidence_atoms import frames
    for label, fr, box, x, ge in frames(path):
        yield Cell('Ge'+label, fr, 1000, tuple(box.tolist()), list(map(tuple, x.tolist())),
                   list(map(bool, ge.tolist())))


def add(x, y):
    return x[0]+y[0], x[1]+y[1], x[2]+y[2]


def sub(x, y):
    return x[0]-y[0], x[1]-y[1], x[2]-y[2]


def times(u, x):
    return u*x[0], u*x[1], u*x[2]


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def mod(x):
    return x[0] % P, x[1] % P, x[2] % P


def lift(box, g):
    return box[0]*g[0], box[1]*g[1], box[2]*g[2]


def contacts(cell, radius):
    """All nearest images up to radius. Sort by distance then archive IDs."""
    x, b = cell.x, cell.box
    assert min(b) > 4*radius and len(set(x)) == len(x)
    n = tuple(L//radius for L in b)
    bins, pairs = defaultdict(list), []
    stencil = list(product(range(-1, 2), repeat=3))
    for j, p in enumerate(x):
        q = tuple(a*m//L for a, m, L in zip(p, n, b))
        for shift in stencil:
            key = tuple((v+t) % m for v, t, m in zip(q, shift, n))
            for i in bins.get(key, ()):
                d = sub(p, x[i])
                g = tuple(-((2*a+L)//(2*L)) for a, L in zip(d, b))
                d = add(d, lift(b, g))
                if dot(d, d) <= radius**2:
                    pairs.append((dot(d, d), i, j, g))
        bins[q].append(j)
    return sorted(pairs)


@lru_cache(maxsize=None)
def phase(g):
    return pow(2, g[0], P)*pow(3, g[1], P)*pow(5, g[2], P) % P


def ordering(n, pairs):
    """Greedy minimum degree only chooses a permutation, never a rank."""
    nbr = [set() for _ in range(n)]
    for i, j in pairs:
        if i != j:
            nbr[i].add(j)
            nbr[j].add(i)
    heap = [(len(t), i) for i, t in enumerate(nbr)]
    heapify(heap)
    out = [-1]*n
    k = 0
    while heap:
        d, i = heappop(heap)
        if out[i] != -1 or d != len(nbr[i]):
            continue
        out[i] = k
        k += 1
        for j in nbr[i]:
            nbr[j].update(nbr[i])
            nbr[j].remove(i)
            nbr[j].discard(j)
            heappush(heap, (len(nbr[j]), j))
    assert sorted(out) == list(range(n))
    return out


def solve(exe, n, rows):
    text = f'{len(rows)} {n}\n'+'\n'.join(
        str(len(r))+' '+' '.join(f'{j} {u}' for j, u in r) for r in rows)
    out = subprocess.run([str(exe)], input=text.encode(), check=True,
                         stdout=subprocess.PIPE).stdout.splitlines()
    rank = int(out[0])
    v = list(map(int, out[1].split()))
    assert len(v) == n and 0 <= rank <= min(len(rows), n)
    assert all(sum(v[i]*a for i, a in r) % P == 0 for r in rows)
    return rank, v


def stars_bars(cell, pairs):
    stars = [[] for _ in cell.x]
    bars = []
    for sq, i, j, g in pairs:
        d = add(sub(cell.x[j], cell.x[i]), lift(cell.box, g))
        assert dot(d, d) == sq > 0
        stars[i].append((j, g, d))
        stars[j].append((i, times(-1, g), times(-1, d)))
        bars.append((i, j, g, d))
    for s in stars:
        for (j, a, x), (k, b, y) in combinations(s, 2):
            assert cross(x, y) != ZERO
            bars.append((j, k, sub(b, a), sub(y, x)))
        if len(s) >= 3:
            normal = cross(s[0][2], s[1][2])
            assert any(dot(normal, p[2]) for p in s[2:])
    return stars, bars


def modular_motion(exe, n, bars):
    perm = ordering(n, ((i, j) for i, j, _, _ in bars))
    rows = []
    for i, j, g, d in bars:
        a, b = 3*perm[i], 3*perm[j]
        r = [(a+t, -v % P) for t, v in enumerate(d) if v % P]
        r.extend((b+t, v*phase(g) % P) for t, v in enumerate(d) if v % P)
        rows.append(r)
    rk, v = solve(exe, 3*n, rows)
    return rk, [tuple(v[3*t:3*t+3]) for t in perm]


def spin(i, star, v):
    """Recover the unique angular velocity, checking every arm."""
    if len(star) < 2:
        return None
    arms = [(d, mod(sub(times(phase(g), v[j]), v[i]))) for j, g, d in star]
    (x, u), (y, w) = arms[:2]
    a = times(pow(dot(x, x), -1, P), cross(x, u))
    b = cross(x, y)
    j = next(k for k in range(3) if b[k] % P)
    t = (w[j]-cross(a, y)[j])*pow(b[j], -1, P)
    omega = mod(add(a, times(t, x)))
    assert all(mod(cross(omega, d)) == dv for d, dv in arms)
    return omega


def connected(vertices, edges):
    """Connected components with a lift and the gains of closed walks."""
    adj = defaultdict(list)
    for i, j, g in edges:
        adj[i].append((j, g))
        adj[j].append((i, times(-1, g)))
    h = {}
    for i in sorted(vertices):
        if i in h:
            continue
        q, gains = [i], set()
        h[i] = ZERO
        for j in q:
            for k, g in adj[j]:
                hk = add(h[j], g)
                if k not in h:
                    h[k] = hk
                    q.append(k)
                elif h[k] != hk:
                    gains.add(sub(hk, h[k]))
        yield q, {k: h[k] for k in q}, gains


class Cert(NamedTuple):
    blocks: list
    lift: dict
    pinned: set
    locked: set
    rank: int
    twist: int
    cross: int


def certify(exe, cell, pairs):
    n = len(cell.x)
    st, bars = stars_bars(cell, pairs)
    r, v = modular_motion(exe, n, bars)
    omega = [spin(i, s, v) for i, s in enumerate(st)]
    A = {i for i in range(n) if omega[i] == v[i] == ZERO}
    free_edges = [(i, j, g) for _, i, j, g in pairs
                  if i not in A and j not in A and omega[i] is not None
                  and omega[j] is not None and omega[i] == mod(times(phase(g), omega[j]))]
    B, off, block = [], {}, {}
    for ids, levels, G in connected(set(range(n))-A, free_edges):
        assert not G
        block.update(dict.fromkeys(ids, len(B)))
        off.update(levels)
        B.append(sorted(ids))
    # Internal equalities require the actual integer gain, not its residue.
    m = 0
    for _, i, j, g in pairs:
        if i in A and j in A:
            continue
        if i in block and j in block and block[i] == block[j] and sub(off[j], off[i]) == g:
            continue
        m += 1
    gauge = sum((3, 1, 0)[min(2, len(s))] for s in st)
    top = 6*(n-len(B))+5*m
    assert r == top-3*n+gauge, (cell.name, cell.frame, len(pairs), r, top, gauge)
    Z = A | {j for i in A for j, _, _ in st[i]}
    assert Z == {i for i in range(n) if v[i] == ZERO}
    # No star outside A is fully clamped. The only degree-0/1 exception
    # could rotate at fixed atomic velocities; those spins are free gauges.
    assert all(i not in Z or len(s) < 2 or any(j not in Z for j, _, _ in s)
               for i, s in enumerate(st) if i not in A)
    return Cert(B, off, A, Z, r, top, m)


def report(cell, all_pairs, m, tag, cert):
    assert all_pairs[m-1][0] < all_pairs[m][0]
    ge, n = cell.ge, len(cell.ge)
    deg = [0]*n
    for _, i, j, _ in all_pairs[:m]:
        deg[i] += 1
        deg[j] += 1
    A, Z = cert.pinned, cert.locked
    return dict(label=cell.name, frame=cell.frame, unit=cell.unit, n=n, Ge=sum(ge),
                rule=tag, m=m, last_sq=all_pairs[m-1][0], next_sq=all_pairs[m][0],
                last_a=all_pairs[m-1][1]+1, last_b=all_pairs[m-1][2]+1,
                wrong=sum(d != 2+2*g for d, g in zip(deg, ge)),
                isolated=deg.count(0), leaves=deg.count(1),
                blocks=len(cert.blocks), largest=max(map(len, cert.blocks), default=0),
                cross=cert.cross, rho=cert.twist, r=cert.rank, null=3*n-cert.rank,
                stars=len(A), star_Ge=sum(ge[i] for i in A),
                star_wrong=sum(deg[i] != 2+2*ge[i] for i in A),
                atoms=len(Z), atom_Ge=sum(ge[i] for i in Z))


def reduced_hinges(cell, pairs, before):
    """Old balanced blocks -> twists at each block's own cell origin."""
    assert not before.pinned
    owner = {i: b for b, group in enumerate(before.blocks) for i in group}
    s = before.lift
    out = []
    for _, i, j, g in pairs:
        b, c = owner[i], owner[j]
        h = sub(add(s[i], g), s[j])
        if b == c and h == ZERO:
            continue
        x = add(cell.x[i], lift(cell.box, s[i]))
        d = add(sub(cell.x[j], cell.x[i]), lift(cell.box, g))
        out.append((b, c, h, x, lift(cell.box, h), d, i, j))
    return out


def hinge_rows(S):
    """Three endpoint equalities and two relative rotation constraints."""
    result = []
    for b, c, h, x, H, d, _, _ in S:
        z = phase(h)
        k = next(i for i in range(3) if d[i] % P)

        def rotate(r, u, p, j, f):
            r[6*u+3+(j+1) % 3] += f*p[(j+2) % 3]
            r[6*u+3+(j+2) % 3] -= f*p[(j+1) % 3]

        for t in range(5):
            j = t if t < 3 else (k+t-2) % 3
            r = Counter()
            if t < 3:
                r[6*b+j] += 1
                r[6*c+j] -= z
                rotate(r, b, x, j, 1)
                rotate(r, c, sub(x, H), j, -z)
            else:
                rotate(r, b, d, j, 1)
                rotate(r, c, d, j, -z)
            result.append([(i, v % P) for i, v in r.items() if v % P])
    return result


def stress(exe, S, n):
    perm = ordering(n, ((b, c) for b, c, *_ in S))
    key = [tuple(sorted((perm[b], perm[c]))) for b, c, *_ in S]
    order = sorted(range(len(S)), key=key.__getitem__)
    rows = [[] for _ in range(6*n)]
    for j, row in enumerate(hinge_rows([S[k] for k in order])):
        for i, a in row:
            rows[i].append((j, a))
    rk, v = solve(exe, len(S)*5, rows)
    active = sorted(order[j] for j in range(len(S)) if any(v[5*j:5*j+5]))
    return rk, active


def spans_lattice(G):
    from math import gcd
    # Index of a full rank sublattice, zero if the rank is <3.
    return gcd(*(abs(dot(a, cross(b, c))) for a, b, c in combinations(G, 3))) == 1


def crossing(exe, cell, pairs, before, after):
    """Finite-support stresses force generic locking across the old blocks."""
    assert after.pinned and not before.pinned
    B = before.blocks
    A = after.pinned
    assert all(not (set(b) & A) or set(b) <= A for b in B)
    S = reduced_hinges(cell, pairs, before)
    rho, J = stress(exe, S, len(B))
    assert 6*(len(cell.x)-len(B))+rho == after.twist
    links = [S[j][:3] for j in J]
    ids = {k for i, j, g in links for k in (i, j)}
    [(comp, _, loop)] = list(connected(ids, links))
    assert spans_lattice(loop)
    forced = {i for b in comp for i in B[b]}
    assert forced <= A
    tail = {i for i, b in enumerate(B) if b[0] in A and i not in ids}
    rest = []
    for group, _, cycles in connected(tail, (h[:3] for h in S if h[0] in tail and h[1] in tail)):
        assert not cycles
        rest.append([len(group), sum(len(B[i]) for i in group)])
    assert sum(r[1] for r in rest) + len(forced) == len(A)
    st, _ = stars_bars(cell, pairs)
    star_degrees = Counter(('Ge' if cell.ge[i] else 'Se', len(st[i])) for i in A)
    return dict(source=cell.name, m=len(pairs), blocks=len(B), hinges=len(S),
                reduced_rank=rho, stresses=5*len(S)-rho, support=len(J),
                support_blocks=len(comp), forced=len(forced), forced_Ge=sum(cell.ge[i] for i in forced),
                cycles=sorted(map(list, loop)), remainder=sorted(rest), pinned=len(A),
                pinned_atoms=len(after.locked), star_degrees=sorted([k, d, v] for (k, d), v in star_degrees.items()),
                incident_pairs=[[S[j][-2]+1, S[j][-1]+1] for j in J],
                pinned_ids=sorted(i+1 for i in A), atom_ids=sorted(i+1 for i in after.locked))


def scan(exe, cell, cuts, counts, critical=0):
    pairs = contacts(cell, cell.unit*32//10)
    rules = [(sum(d <= c*c for d, *_ in pairs), str(c)) for c in cuts]
    rules += [(m, 'ordered') for m in counts]
    out, saved = [], {}
    for m, tag in sorted(rules):
        cert = certify(exe, cell, pairs[:m])
        out.append(report(cell, pairs, m, tag, cert))
        if m in (critical-1, critical):
            saved[m] = cert
    info = None
    if critical:
        info = crossing(exe, cell, pairs[:critical], saved[critical-1], saved[critical])
    return out, info


def emit(dest, rows, out):
    if out:
        with (out/dest).open('w', newline='') as fp:
            writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    else:
        with (DATA/dest).open() as fp:
            assert list(csv.DictReader(fp)) == [{k: str(v) for k, v in r.items()} for r in rows]
    print(dest, len(rows), 'certificates')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('solver', type=Path)
    p.add_argument('--liu', type=Path, help='local GeSe2.dat, initial state only')
    p.add_argument('--md', type=Path, help='Materials Cloud 2023.35 v1 traj.zip')
    p.add_argument('--out', type=Path, help='write regenerated tables instead of comparing')
    a = p.parse_args()
    if a.out:
        a.out.mkdir(parents=True, exist_ok=True)
    if a.liu:
        rows, _ = scan(a.solver, liu(a.liu), [260000, 275000, 290000], [])
        emit('input.csv', rows, a.out)
    if a.md:
        rows = []
        for cell in md(a.md):
            rows += scan(a.solver, cell, [2900], [])[0]
        emit('md.csv', rows, a.out)
    if not a.liu and not a.md:
        rows, info = [], []
        for image in (False, True):
            out, data = scan(a.solver, antipas(image),
                             [2750000, 2850000, 2900000, 3000000, 3100000],
                             [3499, 3500, 3508, 3509, 3518, 3600], 3509)
            rows += out
            info.append(data)
        emit('rmc.csv', rows, a.out)
        path = (a.out or DATA)/'crossing.json'
        if a.out:
            path.write_text(json.dumps(info, separators=(',', ':'))+'\n')
        else:
            assert json.loads(path.read_text()) == info
        print('crossing', [(r['source'], r['support'], r['forced'], r['remainder']) for r in info])


if __name__ == '__main__':
    main()
