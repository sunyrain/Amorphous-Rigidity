"""Verify Ge-star rank bounds with Se conflicts and finite lifted clusters.

Only integers and the standard library are needed to check the archived
certificates.  See GESE_VALENCE_RANK.md.  The search is separate.
"""
import argparse
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

if __package__:
    from . import gese_valence_bulk as vb
else:
    import gese_valence_bulk as vb

gp = vb.gp
DATA = gp.DATA


def geometry(cutoff, image=False):
    c = gp.antipas(image)
    assert type(cutoff) is int and cutoff > 0 and 13*cutoff < min(c.box)
    bonds = [(i, j, q) for _, i, j, q in gp.contacts(c, cutoff)
             if not (c.ge[i] and c.ge[j])]
    routes = sorted(vb.paths.make_routes(bonds, c.ge))
    assert len(set(routes)) == len(routes)
    adj = vb.paths.graph(routes)
    return bonds, routes, adj


def corrections(blocks, adj):
    """Each block selects at most one image of each primitive Ge label."""
    vertex = defaultdict(int)
    pair = defaultdict(int)
    for lam, r, pos in blocks:
        assert type(lam) is int and lam > 0 and type(r) is int
        assert all(len(p) == 4 and all(type(x) is int for x in p) for p in pos)
        d = {i: (x, y, z) for i, x, y, z in pos}
        assert len(d) == len(pos) and r in d and all(i in adj for i in d)
        for i, t in d.items():
            if i != r:
                vertex[i] += 6*lam
            for j, g in adj[i].items():
                if j > i and d.get(j) == gp.add(t, g):
                    pair[i, j] += lam
    return vertex, pair


def entries(routes, cap):
    return lambda: vb.options(routes, cap)


def unions(gen):
    other = defaultdict(int)
    n = 0
    for i, legs in gen():
        n += 1
        for _, _, b, m in legs:
            other[i, b] |= m
    return other, n


def verify(gen, routes, adj, proof):
    """Check every star separately and every compatible pair of mask classes."""
    den, price = proof['den'], proof['price']
    assert type(den) is int and den > 0
    assert all(type(t) is int and t >= 0 for t in price)
    vertex, pair = corrections(proof['blocks'], adj)
    other, n = unions(gen)
    slots = {}
    edge = defaultdict(lambda: ({}, {}))
    bundles = {}
    seen = set()
    upper = 0
    for i, legs in gen():
        seen.add(i)
        total = vertex[i]
        for j, w, b, m in legs:
            mask = m & other[j, b]
            k = slots.setdefault((i, b, mask), len(slots))
            total += price[k]
            edge[b][int(i > j)][mask] = price[k]
            if b not in bundles:
                a, z = sorted((i, j))
                for idx in b:
                    p, g = routes[idx]
                    assert p[0] == a and p[-1] == z and adj[a][z] == g
                assert w == min(6, sum(7-len(routes[u][0]) for u in b))
                bundles[b] = (a, z, w)
            else:
                assert bundles[b] == (min(i, j), max(i, j), w)
        upper = max(upper, total)
    assert len(slots) == len(price)
    count = 0
    for b, (left, right) in edge.items():
        i, j, w = bundles[b]
        need = w*max(0, den-pair[i, j])
        for m, x in left.items():
            for u, y in right.items():
                if not m & u:
                    count += 1
                    assert x+y >= need, (b, i, j, x, y, need)
    assert upper < 6*den
    gap = Fraction(6*den-upper, den)
    return dict(stars=n, labels=len(seen), bundles=len(bundles), slots=len(slots),
                checks=count, blocks=len(proof['blocks']), max_integer=upper,
                denominator=den, charge=str(Fraction(upper, den)), gap=str(gap),
                free_cap=6//gap)


def check_case(proof, both=True):
    cutoff, cap, d = proof['cutoff'], proof['cap'], proof.get('depth', 0)
    assert type(cap) is int and cap in (0, 4)
    assert type(d) is int and d == 0
    bonds, routes, adj = geometry(cutoff)
    digest = sha256(repr(routes).encode('ascii')).hexdigest()
    assert digest == proof['sha256']
    if both:
        b2, r2, _ = geometry(cutoff, True)
        assert set(bonds) == set(b2) and routes == r2
    out = verify(entries(routes, cap), routes, adj, proof)
    return dict(cutoff=cutoff, ge_cap=cap, depth=d, contacts=len(bonds),
                paths=len(routes), **out)


def run(base=DATA, one=None):
    assert __debug__, 'checks require Python assertions'
    cases = json.loads((base/'rank_certificate.json').read_text())
    if one:
        cases = [c for c in cases if c['cutoff'] == one]
        assert cases
    res = []
    for proof in cases:
        out = check_case(proof)
        print(out, flush=True)
        res.append(out)
    return res


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cutoff', type=int)
    p.add_argument('--base', type=Path, default=DATA)
    opts = p.parse_args()
    run(opts.base, opts.cutoff)
