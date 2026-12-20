"""Exact enclosures for torque-weight dependence, using the Schur verifier."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
if __package__:
    from . import periodic_schur as p
else:
    import periodic_schur as p
pg=p.pg
SOURCES=(pg.COORDS,pg.PAIR)
SCALE=10**22
ARCHIVE=pg.c.DATA/'shear_anchors.json'
BRACKETS=[
 [('0.000006920','0.000006922'),('0.00001860','0.00001861'),('0.02685','0.02687')],
 [('0.000005273','0.000005275'),('0.05815','0.05817')]
]
BASE='0 1e-8 1e-7 1e-6 3e-6 1e-5 3e-5 1e-4 4e-4 0.001 0.004 0.01 0.05 0.1 0.25 0.5 1'.split()


def todo():
    for h in range(2):
        xs=sorted(set(BASE+[t for pair in BRACKETS[h] for t in pair]),key=F)
        for x in xs:
            for code in pg.DUO:
                yield h,code,x


def enclosure(y):
    a,b=y
    assert b>=a
    return a*SCALE//1,-(-b*SCALE//1)


def point(task):
    h,code,s=task
    x=F(s)
    y,d=p.response(code,SOURCES[h],x)
    lo,hi=enclosure(y)
    l,r=(0,0) if d is None else enclosure([x*t for t in d])
    assert hi-lo<=2 and r-l<=2,(task,lo,hi,l,r)
    return [*task,lo,hi,l,r]



def check(task,record):
    value=point(task)
    assert value[:3]==record[:3]
    assert record[3]<=value[3]<=value[4]<=record[4]
    assert record[5]<=value[5]<=value[6]<=record[6]
    return value


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--generate',type=Path,help='output instead of checking the archive')
    parser.add_argument('--source',type=Path,default=ARCHIVE)
    args=parser.parse_args()
    from concurrent.futures import ProcessPoolExecutor
    jobs=list(todo())
    with ProcessPoolExecutor(args.workers) as pool:
        if args.generate:
            rec=list(pool.map(point,jobs))
            args.generate.write_text('[\n'+',\n'.join(map(json.dumps,rec))+'\n]\n')
        else:
            saved=json.loads(args.source.read_text())
            assert len(saved)==len(jobs)
            for i,v in enumerate(pool.map(check,jobs,saved),1):
                print(i,*v[:3],flush=True)


if __name__=='__main__':
    main()
