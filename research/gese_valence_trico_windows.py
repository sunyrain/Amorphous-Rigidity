"""Finite checks for the k-window extension on the Antipas cell.
Infinite-volume separation, rank matching and stiffness are proved in the note.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod
from pathlib import Path

if __package__:
    from . import gese_valence_trico as vt
else:
    import gese_valence_trico as vt

gp = vt.gp


def cycle(exe, image):
    c = gp.antipas(image)
    ids = [12, 884, 1306, 244, 1512, 1904]
    idx = {i: k for k, i in enumerate(ids)}
    h = {i: gp.ZERO if i in (12, 884, 1512) else (0, 0, -1) for i in ids}
    x = {i: gp.add(c.x[i], gp.lift(c.box, h[i])) for i in ids}
    p = vt.TRIANGLES-vt.ADD | vt.DEL
    cols = [vt.TRIANGLES, p, vt.TRIANGLES | p]
    gains = {(i, j): g for _, i, j, g in gp.contacts(c, 3_249_083)}
    ans = []
    for E in cols:
        assert all(gp.sub(h[j], h[i]) == gains[i, j] for i, j in E)
        rows = gp.hinge_rows([(idx[i], idx[j], gp.ZERO, x[i], gp.ZERO,
                               gp.sub(x[j], x[i]), idx[i], idx[j]) for i, j in E])
        r, _ = gp.solve(exe, 36, rows)
        ans.append(r)
    assert ans == [24, 30, 30]
    return ans


def laws(d, M=None):
    assert d >= 1
    M = 16 if M is None else M
    assert M >= 16
    nodes = (0, 1)+tuple(j*j*M for j in range(1, d+1))
    m = nodes[-1]
    numerator = prod(-y for y in nodes[1:])
    w = [F(numerator, prod(x-y for y in nodes if x != y)) for x in nodes]
    assert w[0] == 1
    for j in range(1, d+1):
        assert abs(w[j+1]) == F(2*factorial(d)**2,
                                (j*j*M-1)*factorial(d-j)*factorial(d+j))
    # Testing integer moments certifies equality for every polynomial of
    # degree <= d, including all labelled slot-pattern likelihoods.
    for t in range(d+1):
        assert sum(a*x**t for a, x in zip(w, nodes)) == 0
    Z = sum(a for a in w if a > 0)
    pos = {x: a/Z for x, a in zip(nodes, w) if a > 0}
    neg = {x: -a/Z for x, a in zip(nodes, w) if a < 0}
    assert sum(pos.values()) == sum(neg.values()) == 1
    assert 0 not in neg and pos[0] > F(15, 19)
    return m, pos, neg


def falling(x, r):
    return prod(x-j for j in range(r))


def patterns(d):
    m, pos, neg = laws(d)
    for i in range(d+1):
        for j in range(d-i+1):
            def prob(law):
                return sum(t*falling(x, i)*falling(m-x, j)
                           for x, t in law.items())/falling(m, i+j)
            assert prob(pos) == prob(neg)


def lattice_grid(period):
    """Check the three tube systems on a small torus, in units of slot cubes."""
    assert period % 3 == 0 and period >= 12
    zero = (0, 0, 0)
    lines = {zero}
    for i in range(3):
        lines.update(tuple(t*(j == i) for j in range(3)) for t in range(1, period))
    grids = [{tuple((t+s) % period for t in p) for p in lines}
             for s in (0, period//3, 2*period//3)]
    assert len(set.union(*grids)) == 3*(1+3*(period-1))
    for A, B in combinations(grids, 2):
        for x in A:
            for y in B:
                diff = [abs(a-b) for a, b in zip(x, y)]
                assert max(min(t, period-t) for t in diff) >= period//3


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('solver', type=Path)
    args = ap.parse_args()
    for image in (False, True):
        print(gp.antipas(image).name, cycle(args.solver.resolve(), image))
    for d in (1, 2, 3, 5, 8):
        patterns(d)
    for d in (2, 4, 8, 16, 32):
        m, pos, neg = laws(d)
        print('d', d, 'slots', m, 'open', float(pos[0]), 'closed law has zero', 0 in neg)
    for period in (12, 15, 24):
        lattice_grid(period)


if __name__ == '__main__':
    main()
