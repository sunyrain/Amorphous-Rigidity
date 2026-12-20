"""Optional quantitative inverse certificates for the single-site model.

NumPy only supplies candidate approximate inverses. Every accepted infinity
norm, product and perturbation bound is calculated using Python integers.
"""
from fractions import Fraction as F
if __package__:
    from . import composition_onset as co
else:
    import composition_onset as co


def inverse_cert(rows,n,prime=1000003):
    import numpy as np
    keep=list(co.lr.independent(rows,prime))
    assert len(keep)==n
    a=[rows[i] for i in keep]
    columns=sorted({k for row in a for k in row})
    at=[{i:row.get(k,0) for i,row in enumerate(a)} for k in columns]
    free=[columns[i] for i in co.lr.independent(at,prime)]
    assert len(free)==n
    ix={j:i for i,j in enumerate(free)}
    a=[[(ix[k],v) for k,v in row.items() if k in ix and v] for row in a]
    m=np.zeros((n,n))
    for i,r in enumerate(a):
        for j,v in r:
            m[i,j]=v/1.e6
    scale=10**9
    inverse=np.linalg.inv(m)
    b=[[int(round(float(t)*scale)) for t in row] for row in inverse]
    size=max(sum(map(abs,row)) for row in b)
    err=0
    for i,row in enumerate(a):
        y=[0]*n
        y[i]=-10**6*scale
        for j,v in row:
            y=[x+v*t for x,t in zip(y,b[j])]
        err=max(err,sum(map(abs,y)))
    residual=F(err,10**6*scale)
    ns=F(size,scale)
    assert residual<1
    return residual,ns


def audit(f):
    bounds=[]
    for kind,n,raw in f.blocks():
        r,s=inverse_cert(raw,n)
        bounds.append((kind,n,r,s,(1-r)/(12*s)))
    return max(x[2] for x in bounds),max(x[3] for x in bounds),min(x[4] for x in bounds)


if __name__=='__main__':
    f=co.Geometry()
    t=audit(f)
    print('max residual, max candidate norm, min allowed coordinate radius')
    print(tuple(map(float,t)))
