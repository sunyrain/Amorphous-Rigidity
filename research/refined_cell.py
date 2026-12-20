"""Independent shell diagnostics for fixed 20% Ge pairs. No model refitting."""
from bisect import bisect_left,bisect_right
from functools import lru_cache
from math import fsum,sqrt
from statistics import mean,pstdev
if __package__:
    from . import gese_cell_test as g, layer_rows as lr
else:
    import gese_cell_test as g, layer_rows as lr
pg,bath=g.geo,g.bath
U=pg.U
WINDOWS=((2.75,4.25),(4.25,8.),(8.,10.8))
DENSITY=(1,4,4)
NORMAL=(38,76,152)
KEYS=g.TAGS


@lru_cache(None)
def reference(a,b,n=130):
    # GG around Ge, GS around Ge, SS around Se. The two homonuclear
    # denominators are half the respective numbers of atomic centres.
    d=bath.read_data()
    r=[a+(b-a)*i/n for i in range(n+1)]
    return r,[[s*bath.pairs(d['g4_'+tag],4,a,x) if x>a else 0 for x in r]
              for tag,s in zip(KEYS,DENSITY)]


def discrepancy(cell,a,b):
    rs,obs=reference(a,b)
    assert 2*b*U<cell.side
    out=[]
    for tag,k,c in zip(KEYS,NORMAL,obs):
        d=cell.by_pair[tag]
        j=bisect_left(d,(a*U)**2)
        diff=[(bisect_right(d,(r*U)**2)-j)/k-y for r,y in zip(rs,c)]
        out.append((mean(map(abs,diff)), max(map(abs,diff)),diff[-1]))
    return out


@lru_cache(None)
def targets():
    # Only for comparison with the selection criterion. First SS target
    # was floored at 2.98 A in the final optimization; here report both.
    rs,obs=reference(2.75,4.25,299)
    out=[]
    for k,c in zip(NORMAL,obs):
        mass=[]
        for y in c:mass.append(max(y*k,mass[-1] if mass else 0))
        t=[]
        while len(t)+.5<mass[-1]:
            z=len(t)+.5
            j=bisect_right(mass,z)
            t.append(rs[j-1]+(rs[j]-rs[j-1])*(z-mass[j-1])/(mass[j]-mass[j-1]))
        out.append(tuple(t))
    return tuple(out)


def rms(cell,clip=False):
    result=[]
    for tag,t in zip(KEYS,targets()):
        d=cell.by_pair[tag]
        j=bisect_right(d,pg.CUTOFF**2)
        diff=[sqrt(x)/U-(max(r,2.98) if clip else r) for x,r in zip(d[j:],t)]
        assert len(diff)==len(t)
        result.append(sqrt(mean(u*u for u in diff)))
    return result


def atoms_moved():
    a,b=[pg.coordinates(code,pg.PAIR)[1] for code in pg.DUO]
    moved=[i for i in range(pg.c.N) if a[i]!=b[i]]
    assert moved==sorted(map(int,pg.database(pg.COORDS)['changes'][pg.DUO[1]]))
    assert min(moved)>=76 and len(moved)==10
    return moved


def check_chains(code,source=pg.PAIR):
    coords=pg.coordinates(code,source)
    ge,b=pg.c.atom_graph(*pg.getrules(code))
    adj=pg.c.adjacency(ge,b)
    count={}
    for seq in lr.chains(ge,adj):
        k=len(seq)-2
        count[k]=count.get(k,0)+1
        if k<5:continue
        inside,fixed,edges=lr.chain_block(seq)
        cols=lr.columns(inside,fixed)
        rows=[lr.matrix_row(coords,a,b,cols) for a,b in edges]
        assert len(list(lr.independent(rows)))==len(cols)==len(rows)==2*k-1
    return dict(sorted(count.items()))


def report():
    print('changed',atoms_moved())
    print('reference',g.radial())
    for src in (pg.COORDS,pg.PAIR,pg.MATCH):
        for code in pg.DUO:
            r,m=pg.check(code,src)
            print(src.name,code,r[:7],m)
            print('chains',check_chains(code,src))
            cell=g.Geometry(code,src)
            print('angles',{key:(len(v),round(mean(v),4),round(pstdev(v),4)) for key,v in cell.pair_angles.items()})
            print('bond means',*[mean(cell.lengths(tag)) for tag in KEYS[1:]])
            print('counts',cell.count(KEYS[0],3400,3800),cell.count(KEYS[2],2890,3150))
            print('kernel',*[round(cell.mz(tag),6) for tag in KEYS])
            print('rms',*[round(x,6) for x in rms(cell)],'clipped',*[round(x,6) for x in rms(cell,True)])
            for a,b in WINDOWS:
                print(a,b,[[round(v,5) for v in row] for row in discrepancy(cell,a,b)])


if __name__=='__main__':
    report()
