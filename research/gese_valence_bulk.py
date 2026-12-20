"""Exact two-end charge and optimality witnesses for unknown Ge-Se assignments.

Default verification of the archived RMC case uses only the standard library.
SciPy is used only for optional discovery, NumPy for the optional MD reader.
"""
import argparse
import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path

if __package__:
    from . import gese_partition as gp
    from . import gese_force_paths as paths
else:
    import gese_partition as gp
    import gese_force_paths as paths

DATA = gp.DATA
RMC = [(2883475, 0), (2893350, 0), (2893350, 4), (3000000, 0),
       (3100000, 4), (3100000, 0), (3150000, 0)]


def inventory(cell, cutoff):
    assert min(cell.box) > 13*cutoff
    bonds = [(i, j, g) for _, i, j, g in gp.contacts(cell, cutoff)]
    assert all(not (cell.ge[i] and cell.ge[j]) for i, j, _ in bonds)
    routes = sorted(paths.make_routes(bonds, cell.ge))
    assert len(routes) == len(set(routes))
    paths.graph(routes)  # checks that parallel paths have the same image
    return bonds, routes


def options(routes, cap):
    """Every disjoint star. Stop a bundle once its total reaches six."""
    masks = [sum(1 << v for v in p[1:-1]) for p, _ in routes]
    pool = defaultdict(list)
    for k, (p, _) in enumerate(routes):
        for i, j in ((p[0], p[-1]), (p[-1], p[0])):
            pool[i].append((k, j, 7-len(p)))
    for i in sorted(pool):
        row = pool[i]

        def visit(start, n, used, links):
            yield i, tuple((j, w, b, used ^ u) for j, (w, b, u) in links.items())
            if cap and n == cap:
                return
            for t in range(start, len(row)):
                k, j, value = row[t]
                if masks[k] & used:
                    continue
                w, b, u = links.get(j, (0, (), 0))
                if w == 6:
                    continue
                nxt = (min(6, w+value), b+(k,), u | masks[k])
                yield from visit(t+1, n+1, used | masks[k], {**links, j: nxt})

        yield from visit(0, 0, 0, {})


def pack(entries):
    bundles = {}
    rows = []
    for i, legs in entries:
        row = []
        for j, w, b, _ in legs:
            index, expected = bundles.setdefault(b, (1+len(bundles), w))
            assert w == expected
            row.append(index if i < j else -index)
        rows.append(tuple(row))
    return rows, [t[1] for t in bundles.values()]


def scale(vals):
    den = lcm(*(v.denominator for v in vals))
    return [den] + [int(v*den) for v in vals]


def assemble(routes, cap):
    return pack(options(routes, cap))


def discover(rows, weights):
    """Only a candidate. 'verify' independently certifies BOTH bounds."""
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    import numpy as np
    n = len(weights)
    c = np.r_[np.zeros(n), 1.]
    data, cols, start, rhs = [], [], [0], []
    for row in rows:
        y = 0
        for i in row:
            data.append(1 if i > 0 else -1)
            cols.append(abs(i)-1)
            if i < 0:
                y -= weights[-i-1]
        data.append(-1)
        cols.append(n)
        rhs.append(y)
        start.append(len(cols))
    A = csr_matrix((data, cols, start), shape=(len(rows), n+1))
    sol = linprog(c, A, rhs, bounds=[(0, w) for w in weights]+[(0, None)],
                  method='highs')
    assert sol.success
    def rational(a):
        return Fraction(float(a)).limit_denominator(10**7)
    split = scale([rational(x) for x in sol.x[:-1]])
    mass = {j: rational(-t) for j, t in enumerate(sol.ineqlin.marginals) if t < -1e-10}
    _, *counts = scale(list(mass.values()))
    return [split, list(map(list, zip(mass.keys(), counts)))]


def verify(rows, weights, proof):
    split, sparse = proof
    den, *low = split
    assert len(low) == len(weights) and den > 0
    assert all(type(t) is int for t in split)
    high = [w*den-x for w, x in zip(weights, low)]
    assert min(low+high) >= 0
    charges = [0]+low+high[::-1]
    upper = Fraction(max(sum(charges[tag] for tag in row) for row in rows), den)
    count, total = Counter(), 0
    for j, mult in sparse:
        assert type(j) is type(mult) is int and 0 <= j < len(rows) and mult > 0
        total += mult
        for tag in rows[j]:
            count[tag] += mult
    lower = Fraction(sum(w*min(count[i], count[-i]) for i, w in enumerate(weights, 1)), total)
    assert upper == lower, (upper, lower)
    return upper


def step6(states):
    """One local update. All touching-set inequalities are non-strict."""
    back = defaultdict(list)
    for i, s, mask, legs, penalties in states:
        for j, _, b, _ in legs:
            back[i, b].append((s-penalties.get(j, 0), mask))
    for row in back.values():
        row.sort(reverse=True)
    out = []
    for i, s, mask, legs, _ in states:
        diff = {}
        for j, w, b, other in legs:
            v = next((a for a, m in back[j, b] if not (m & other)), None)
            if v is None:
                break
            diff[j] = max(0, 6+w-v)
        else:
            loss = sum(diff.values())
            if s-loss >= 6:
                out.append((i, s, mask, legs, {j: loss-z for j, z in diff.items()}))
    return out


def backup(routes):
    """Used for three MD frames where a charge alone is inconclusive."""
    states = []
    masks = [sum(1 << v for v in p[1:-1]) for p, _ in routes]
    for i, legs in options(routes, 0):
        s = sum(w for _, w, _, _ in legs)
        if s >= 6:
            mask = sum(masks[k] for _, _, b, _ in legs for k in b)
            states.append((i, s, mask, legs, {}))
    for step in range(1, 100):
        new = step6(states)
        if new == states:
            break
        states = new
    else:
        raise AssertionError('increase local depth')
    same = {k for _, _, _, legs, _ in states for _, _, b, _ in legs for k in b}
    g = paths.summary([routes[k] for k in sorted(same)])
    return step, states, g


def instances(archive):
    if not archive:
        for cutoff, cap in RMC:
            c = gp.antipas()
            e, r = inventory(c, cutoff)
            other, rv = inventory(gp.antipas(True), cutoff)
            # Both box conventions have exactly the same graph and gains.
            assert set(e) == set(other) and r == rv
            yield c, cutoff, cap, e, r
    else:
        for c in gp.md(archive):
            if c.name != 'Ge40Se60':
                break
            e, r = inventory(c, 2903)
            yield c, 2903, 0, e, r


def run(archive=None, out=None):
    prefix = 'split_md' if archive else 'split_rmc'
    base = (out or DATA)/prefix
    store = {} if out else json.loads(base.with_suffix('.json').read_text())
    summary = []
    for cell, cutoff, cap, bonds, routes in instances(archive):
        key = f'{cell.name}-{cell.frame}-{cutoff}-{cap}'
        digest = sha256(repr(routes).encode()).hexdigest()
        rows, weights = assemble(routes, cap)
        if out:
            store[key] = [digest, discover(rows, weights)]
        assert store[key][0] == digest
        max_charge = verify(rows, weights, store[key][1])
        gap = 6-max_charge
        extra = {}
        if archive and gap <= 0:
            d, states, info = backup(routes)
            extra = dict(depth=d, survivors=len(states), largest=info['largest'])
            if info['h']:
                rr, ww = pack((i, legs) for i, s, mask, legs, penalties in states)
                if out:
                    store[key+'-filtered'] = discover(rr, ww)
                charge = verify(rr, ww, store[key+'-filtered'])
                assert charge < 6
                extra['filtered'] = str(charge)
        result = dict(label=cell.name, frame=cell.frame, unit=cell.unit,
                      cutoff=cutoff, Ge_cap=cap, contacts=len(bonds), paths=len(routes),
                      stars=len(rows), bundles=len(weights), denominator=store[key][1][0][0],
                      support=len(store[key][1][1]), charge=str(max_charge), gap=str(gap),
                      free_bound=6//gap if gap > 0 else '',
                      depth=extra.get('depth', ''), survivors=extra.get('survivors', ''),
                      largest=extra.get('largest', ''), filtered=extra.get('filtered', ''))
        summary.append(result)
        print(key, max_charge, 'gap', gap, extra)
    if out:
        base.with_suffix('.json').write_text(json.dumps(store, separators=(',', ':'))+'\n')
    gp.emit(prefix+'.csv', summary, out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--md', type=Path, help='Materials Cloud 2023.35 v1 traj.zip')
    p.add_argument('--out', type=Path, help='search again and export independently checked certificates')
    a = p.parse_args()
    if a.out:
        a.out.mkdir(parents=True, exist_ok=True)
    run(a.md, a.out)
