"""Validate one explicit family of periodically lifted Ge-Se cells.

The stored positions are rational. All comparisons with the distance
cutoff, rank lower bounds, and rank upper bounds use integer arithmetic.
Only the printed summaries of lengths and angles use floating point.
"""
from itertools import product,combinations
from functools import lru_cache
import sys
import math
import json
from pathlib import Path
if __package__:
    from . import periodic_case as c
else:
    import periodic_case as c

CODES = ("012","012","012","01","01","01")
U = 1_000_000
CUTOFF = 2_750_000
COORDS = c.DATA/"positions380.json"
PAIR = c.DATA/"refined380.json"
MATCH = c.DATA/"matched380.json"
DUO = ("000000", "000100")


def codes():
    for digits in product(*CODES):
        yield "".join(digits)


def getrules(code):
    if len(code)!=6 or any(k not in a for k,a in zip(code,CODES)):
        raise ValueError("expected three ternary and three binary digits")
    short = [ed for ed,k in zip(c.SPEC["short"],code[4:]) if k=="1"]
    return list(c.paired(code[:3]))+short, code[3]=="1"


@lru_cache(None)
def database(source):
    db = json.loads(Path(source).read_text())
    assert db["units"]=="1e-6 angstrom" and db["side"]>2*CUTOFF
    assert len(db["base"])==c.N
    if db.get("scope")=="pair" and Path(source)!=COORDS:
        assert set(db["changes"])=={DUO[1]} and len(db["changes"][DUO[1]])==10
    else:
        assert set(db["changes"])=={x for x in codes() if x.count("0")==5}
    return db


def coordinates(code,source=COORDS):
    getrules(code)
    cell = database(source)
    if cell.get("scope")=="pair" and code not in DUO:
        raise ValueError("these coordinates describe only the two 20% states")
    pos = list(map(tuple,cell["base"]))
    touched = set()
    for j,k in enumerate(code):
        if k=="0":
            continue
        name = "0"*j+k+"0"*(5-j)
        for a,u in cell["changes"][name].items():
            i = int(a)
            assert i not in touched and pos[i]!=tuple(u)
            touched.add(i)
            pos[i]=tuple(u)
    assert all(len(u)==3 and all(type(x) is int for x in u) for u in pos)
    return cell["side"],pos


def distance_vector(side,p,i,j,g):
    return tuple(y-x+side*t for x,y,t in zip(p[i],p[j],g))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


@lru_cache(maxsize=200000)
def nearest(p,q,side):
    g = tuple((x-y+side//2)//side for x,y in zip(p,q))
    z = tuple(y-x+side*h for x,y,h in zip(p,q,g))
    return dot(z,z),g


def check_geometry(coords,ge,bonds):
    side,p = coords
    assert side>10*U
    found = set()
    short = side**2
    low,high=side**2,0
    for i,j in combinations(range(c.N),2):
        d2,g = nearest(p[i],p[j],side)
        if d2<CUTOFF**2:
            found.add((i,j,g))
            low = min(low,d2)
            high = max(high,d2)
        else:
            short = min(short,d2)
    actual = {(i,j,g) if i<j else (j,i,c.neg(g)) for i,j,g in bonds}
    assert found==actual and len(actual)==len(bonds)
    # These are deliberately looser than the extrema printed by the program.
    assert 2_300_000**2<=low<=high<=2_430_000**2 and short>2_890_000**2
    adj = c.adjacency(ge,bonds)
    angles = [[],[]]
    for i,nb in enumerate(adj):
        for (j,g),(k,h) in combinations(nb,2):
            u = distance_vector(side,p,i,j,g)
            v = distance_vector(side,p,i,k,h)
            a,b = dot(u,v), dot(u,u)*dot(v,v)
            assert a*a<b
            angles[int(i in ge)].append(math.degrees(math.acos(a/math.sqrt(b))))
    return (math.sqrt(low)/U,math.sqrt(high)/U,math.sqrt(short)/U,
            min(angles[1]),max(angles[1]),min(angles[0]),max(angles[0]))


def check(code,source=COORDS,prime=c.PRIME):
    edits,sw = getrules(code)
    coords = coordinates(code,source)
    ge,bonds = c.atom_graph(edits,sw)
    geom = check_geometry(coords,ge,bonds)
    r = c.verify(code,edits,sw,prime,coords=coords)
    t = sum(ch!="0" for ch in code[:3])
    v = code[:3].count("2")
    w = code[4:].count("1")
    assert r[:3]==(76+t+w,27-3*t,387+8*t+11*w)
    assert r[4]==1110+3*t and r[6]==min(6,6*int(sw)+2*v+5*w)
    assert r[7]==(int(r[6]>0),)*4
    return r,geom


def report(source=COORDS,prime=c.PRIME):
    print("state Ge internal rows defect A A+ elastic xy yz zx bulk")
    metrics = []
    for code in (DUO if database(source).get("scope")=="pair" else codes()):
        r,g = check(code,source,prime)
        print(code,*r[:7],*r[7],flush=True)
        metrics.append(g)
    print("# bond min/max, nonbond min, Ge angles min/max, Se angles min/max")
    print("#",*[round(op(vec),6) for vec,op in zip(zip(*metrics),(min,max,min,min,max,min,max))])


if __name__=="__main__":
    report(*sys.argv[1:2])
