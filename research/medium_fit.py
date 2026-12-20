"""Optional joint geometric refinement. Requires NumPy and SciPy.
Derivatives act on 390 vectors including the 10 alternate Se positions.
The proof scripts require only the stored rounded coordinates.
"""
import json
import math
import argparse
from pathlib import Path
from itertools import combinations,product
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
if __package__:
    from . import periodic_geometry as pg, refined_cell as rc, gese_range_test as obs
else:
    import periodic_geometry as pg, refined_cell as rc, gese_range_test as obs

N=380
M=390
L=22.448700
DIM=M*3
D0=2*np.pi/L
G0=76
Q,P=pg.DUO
pos0=pg.coordinates(Q,pg.PAIR)[1]
pos1=pg.coordinates(P,pg.PAIR)[1]
delta=np.array(rc.atoms_moved())
I=np.arange(N);J=I.copy()
J[delta]=np.arange(N,M)
start=np.vstack([pos0,np.array(pos1)[delta]])/pg.U
assert np.max(abs(start[J]-np.array(pos1)/pg.U))==0
selex=[I,J]
i,j=np.triu_indices(N,1)
c=np.where(I<G0,.8,-.2)
BT=np.stack([np.full(len(i),2.),2*c[i]*c[j],c[i]+c[j]])/N
tags=(i>=G0).astype(int)+(j>=G0)
names=('NN','CC','NC')
rules=tuple(np.maximum(2.98,np.asarray(x)) for x in rc.targets())
waves=np.array([v for v in product(range(-9,10),repeat=3) if v>(0,0,0)
                and .40<D0*math.sqrt(sum(q*q for q in v))<2.60])
k=D0*waves
nk=np.linalg.norm(k,axis=1)
def spectral_weight(q,h):
    return (np.cos(np.clip((nk-q)/h,-1.,1.)*np.pi/2)**4*
           (2*D0**3/(4*np.pi*obs.second(q,h,2)*N)))
WT=np.array([spectral_weight(q,.6) for q in obs.FREQ])
low=np.array([[row[0] for row in obs.estimate('band',q,.6)] for q in obs.FREQ])
middle=np.array([obs.processed(lambda v:obs.taper(v-a,h,3),a-h,a+h) for a,h in obs.SHELL])


def distance(p,ix):
    v=p[ix[j]]-p[ix[i]]
    v-=L*np.rint(v/L)
    r=np.sqrt(np.einsum('ij,ij->i',v,v))
    return r,v/r[:,None]


def line_jac(ix,idx,dirs):
    a=ix[i[idx]];b=ix[j[idx]]
    cols=(np.c_[a,b][:,:,None]*3+np.arange(3)).reshape(-1)
    val=np.c_[-dirs,dirs].ravel()
    return sp.csr_matrix((val,cols,np.arange(len(idx)+1)*6),shape=(len(idx),DIM))


def shellval(r,dirs,ix):
    t=np.column_stack([(r-a)/h for a,h in obs.SHELL])
    t=np.clip(t,-1.,1.)*(np.pi/2)
    co=np.cos(t)
    factor=co**6
    output=np.einsum('ij,jk->ki',BT,factor)
    dt=co**5*np.sin(t)*(-3*np.pi/obs.SHELL[0][1])
    grad=np.zeros((9,M,3))
    for h in range(3):
        for z in range(3):
            a=(dt[:,h]*BT[z])[:,None]*dirs
            for w in range(3):
                grad[3*h+z,ix,w]=(np.bincount(j,a[:,w],minlength=N)
                                    -np.bincount(i,a[:,w],minlength=N))
    return output,grad.reshape(9,DIM)


def phases(p):
    phi=np.exp(1j*D0*np.arange(-9,10)[:,None,None]*p)
    return phi[waves[:,0]+9,:,0]*phi[waves[:,1]+9,:,1]*phi[waves[:,2]+9,:,2]


def spectralval(R,ix):
    e=R[:,ix]
    A=np.sum(e,axis=1)
    B=np.sum(e[:,:G0],axis=1)-.2*A
    output=np.einsum('ik,kj->ij',WT,np.column_stack([abs(A)**2,abs(B)**2,np.real(A*np.conj(B))]))
    # For C=sum c_j exp(i k r_j), d C = i c_j k exp(i k r_j).
    # d |C|^2 = -2 c_j k Im(conj(C) exp(i k r_j)).
    grad=np.zeros((2,3,M,3))
    for z,w in enumerate(WT):
        rows=(w[:,None]*k).T
        # Compute complex products as real einsums (including on ARM BLAS).
        def diff(b):
            return (np.einsum('ak,kn->na',rows*b.imag,e.real)-
                    np.einsum('ak,kn->na',rows*b.real,e.imag))
        a,b=diff(A),diff(B)
        grad[z,0,ix]=2*a
        grad[z,1,ix]=2*c[:,None]*b
        grad[z,2,ix]=b+c[:,None]*a
    return output,grad.reshape(6,DIM)


first=np.array([rc.g.radial()[name][4] for name in rc.KEYS])
short=np.array([2.37,2.35])
def chemicalval(r,dirs,ix,nb):
    val=[]
    grad=[]
    # Use smooth kernel cutoff at half box. The location of that cutoff
    # is held fixed inside the final certificate.
    size=L/2
    for tag in range(3):
        g=np.where((tags==tag)&(r<size))[0]
        z=5.875*(r[g,None]+np.array([-3.04,3.04]))
        sc=np.sinc(z/np.pi)
        der=(np.cos(z)-sc)/z
        score=np.sum(sc**4)/rc.NORMAL[tag]
        slope=4*5.875*np.sum(sc**3*der,axis=1)/rc.NORMAL[tag]
        val.append(score)
        grad.append(line_jac(ix,g,dirs[g]).T@slope)
    for tag in [1,2]:
        g=np.where((tags==tag)&(r<2.75))[0]
        val.append(np.mean(r[g]))
        grad.append(line_jac(ix,g,dirs[g]).T@np.full(len(g),1/len(g)))
    return np.array(val),np.array(grad)


def subunit(p,ix,R,state):
    r,d=distance(p,ix)
    f,df=spectralval(R,ix)
    v,dv=shellval(r,d,ix)
    y,dy=chemicalval(r,d,ix,nonbond[state])
    obs=np.r_[f.ravel(),v.ravel(),y]
    der=np.vstack((df,dv,dy))
    return obs,der


target=np.r_[low.ravel(),middle.ravel(),first,short]
target=np.round(target,8)
choose=np.array([0,2,3,5,6,8,9,11,12,14,16,17,18,19])
def mission(p):
    R=phases(p)
    a,b=subunit(p,I,R,0)
    c,d=subunit(p,J,R,1)
    val=np.r_[a-target,(c-target)[choose]]
    der=np.vstack([b,d[choose]])
    assert len(val)==34 and der.shape==(34,DIM)
    return val,der

def environment():
    bonds=set()
    angles=set()
    nn=[]
    for ix,code in zip(selex,pg.DUO):
        ge,b=pg.c.atom_graph(*pg.getrules(code))
        bonded=set()
        for u,v,g in b:
            bonds.add((ix[u],ix[v],*g,2.37 if u<G0 or v<G0 else 2.35))
            bonded.add(tuple(sorted((int(u),int(v)))))
        for u,nb in enumerate(pg.c.adjacency(ge,b)):
            for (v,g),(w,h) in combinations(nb,2):
                if u<G0:
                    a=90.6 if 76<=v<100 and 76<=w<100 else 109.47
                elif 76<=u<100:a=89.4
                elif v<G0 and w<G0:a=98.
                else:a=103.
                angles.add((ix[u],ix[v],ix[w],*g,*h,math.radians(a)))
        nn.append(np.array([q for q,key in enumerate(zip(i,j)) if key not in bonded]))
    return np.array(sorted(bonds)),np.array(sorted(angles)),nn
bonds,angles,nonbond=environment()


def lengths(z):
    r=np.sqrt(np.einsum('ij,ij->i',z,z))
    return r,z/r[:,None]


def triplet(idx,v):
    col=(idx[:,:,None]*3+np.arange(3)).ravel()
    return sp.csr_matrix((v.ravel(),col,np.arange(len(idx)+1)*(idx.shape[1]*3)),
                         shape=(len(idx),DIM))


def chemistry(p):
    ij=bonds[:,:2].astype(int)
    u,v=ij.T
    b,d=lengths(p[v]-p[u]+L*bonds[:,2:5])
    Jb=triplet(ij,np.c_[-d,d])
    tri=angles[:,:3].astype(int)
    u,v,w=tri.T
    r,e=lengths(p[v]-p[u]+L*angles[:,3:6])
    s,f=lengths(p[w]-p[u]+L*angles[:,6:9])
    co=np.einsum('ij,ij->i',e,f)[:,None]
    si=np.sqrt(1-co*co)
    z=(co*e-f)/si/r[:,None]
    y=(co*f-e)/si/s[:,None]
    Ja=triplet(tri,np.c_[-z-y,z,y])
    return (b,Jb),(np.arccos(co.ravel()),Ja)


def dot2(a,b):
    return np.einsum('ik,kj->ij',a,b)


def constraints(p,relax=.22,spread=1.,stiff=1.,progress=.2):
    (b,db),(a,da)=chemistry(p)
    sparse=[]
    dense=[]
    meta=[b.min(),b.max(),np.degrees(a.min()),np.degrees(a.max())]
    def penalty(err,jac,weight=1.):
        sparse.append((err*weight,jac.multiply(np.broadcast_to(weight,(len(err),))[:,None])))
    penalty(b-bonds[:,5],db,1/.018)
    penalty(a-angles[:,9],da,1/.28)
    for y,dy,A,B,w in [(b,db,2.318,2.412,500),(a,da,1.405,2.305,145)]:
        viol=y-np.clip(y,A,B)
        m=viol!=0
        penalty(viol[m],dy[m],w*stiff)
    penalty((p-start).ravel(),sp.eye(DIM,format='csr'),1/relax)
    R=phases(p)
    for state,ix in enumerate(selex):
        r,d=distance(p,ix)
        nb=nonbond[state]
        meta.append(r[nb].min())
        vv=nb[r[nb]<2.975]
        penalty(r[vv]-2.975,line_jac(ix,vv,d[vv]),250*stiff)
        for tag,ref in enumerate(rules):
            if state and tag==0:continue
            sel=nb[tags[nb]==tag]
            idx=sel[np.argsort(r[sel])]
            inside=idx[:len(ref)]
            extra=idx[len(ref):]
            extra=extra[r[extra]<4.25]
            ytarget=np.r_[ref,4.25+np.zeros(len(extra))]
            use=np.r_[inside,extra]
            base=(.027,.042,.076)[tag]
            center=(3.75,3.4,3.29)[tag]
            weight=spread*np.sqrt(1+50/(1+np.exp((ytarget-center)/.062)))/base
            penalty(r[use]-ytarget,line_jac(ix,use,d[use]),weight)
        y,Y=chemicalval(r,d,ix,nb)
        dense.append((y-target[15:],Y,np.array([.01,.01,.01,.002,.002])*progress))
        f,df=spectralval(R,ix)
        v,dv=shellval(r,d,ix)
        dense.append(((f-target[:6].reshape(2,3)).ravel(),df,np.tile([.001,.004,.002],2)*progress))
        dense.append(((v-target[6:15].reshape(3,3)).ravel(),dv,np.tile([.025,.012,.015],3)*progress))
    s,k=zip(*sparse)
    h,J,sig=zip(*dense)
    return np.concatenate(s),sp.vstack(k,format='csr'),np.concatenate(h),np.vstack(J),np.concatenate(sig),np.array(meta)


def update(state,reg):
    s,k,h,j,sig,meta=state
    H=(k.T@k).tocsc()+reg*sp.eye(DIM,format='csc')
    lu=splu(H)
    y=lu.solve(np.column_stack([-k.T@s,j.T]))
    dx,Z=y[:,0],y[:,1:]
    c=np.linalg.solve(dot2(j,Z)+np.diag(sig**2),h+np.einsum('ij,j->i',j,dx))
    return (dx-np.einsum('ij,j->i',Z,c)).reshape(-1,3)


def merit(state):
    s,_,h,_,sig,_=state
    return float(np.sum(s*s)+np.sum((h/sig)**2))


def advance(p,steps,reg=150.,loud=False,**options):
    now=constraints(p,**options)
    for step in range(steps):
        d=update(now,reg)
        mul=min(1.,.26/np.max(np.linalg.norm(d,axis=1)))
        u=p+mul*d
        cand=constraints(u,**options)
        ok=merit(cand)<merit(now)
        if ok:
            p,now=u,cand
            reg=max(25.,.6*reg)
        else:
            reg*=5
        if loud:
            print(step,ok,round(reg,2),round(merit(now),3),np.round(now[5],3),
                  'error',np.round(np.max(np.abs(now[2].reshape(2,-1)),axis=0),6),flush=True)
        if reg>1.e9:break
    return p


def save(p,out):
    points=np.rint(p*pg.U).astype(int)
    changes={str(z):points[J[z]].tolist() for z in delta}
    obj=dict(scope="pair",units="1e-6 angstrom",side=round(L*pg.U),
             base=points[:N].tolist(),changes={P:changes})
    Path(out).write_text(json.dumps(obj,separators=(',',':'))+'\n')


def reduced(u):
    s,k,h,j,sig,meta=u
    # reorder into subunit() rows
    take=[5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,0,1,2,3,4]
    order=np.r_[np.array(take),20+np.array(take)[choose]]
    return s,k,h[order],j[order],meta
def project(state,reg,rate):
    s,k,h,j,meta=reduced(state)
    H=(k.T@k).tocsc()+reg*sp.eye(DIM,format='csc')
    lu=splu(H)
    y=lu.solve(np.column_stack([-rate*k.T@s,j.T]))
    dx,Z=y[:,0],y[:,1:]
    c=np.linalg.solve(dot2(j,Z),h+np.einsum('ij,j->i',j,dx))
    return (dx-np.einsum('ij,j->i',Z,c)).reshape(-1,3)
def refine(p,steps,reg=300.,rate=0.,mul=1.,loud=False,**options):
    for t in range(steps):
        u=constraints(p,**options)
        s,k,h,j,meta=reduced(u)
        d=project(u,reg,rate)
        if loud:print(t,'r %.5g cost %.5g delta %.5g'%(max(abs(h)),np.linalg.norm(s),np.max(abs(d))),meta.round(5),flush=True)
        p=p+d*min(mul,.25/np.max(abs(d)))
    return p

def proximity(p,x0):
    total=[];jac=[]
    for z,ix in enumerate(selex):
        t,b=distance(x0,ix)
        r,d=distance(p,ix)
        if not z:
            vs=np.argsort(t[tags==0])
            ixgg=np.where(tags==0)[0][vs]
            x=r[ixgg]
            target=np.copy(x)
            target[:13]=np.minimum(x[:13],3.394)
            target[13:86]=np.clip(x[13:86],3.406,3.795)
            target[86:]=np.maximum(x[86:],3.805)
            ii=np.where(x!=target)[0]
            total.extend(x[ii]-target[ii])
            jac.append(line_jac(ix,ixgg[ii],d[ixgg[ii]]))
        ss=np.where((tags==2)&(t>2.75))[0]
        hit=(t[ss]<3.14)&~((i[ss]==154)&(j[ss]==299)) if z==0 else (t[ss]<3.15)&~((i[ss]==196)&(j[ss]==221))
        if hit.sum()!=10:
            hit=np.argsort(np.argsort(t[ss]))<10
        x=r[ss]
        target=np.where(hit,np.minimum(x,3.138),np.maximum(x,3.162))
        ii=np.where(x!=target)[0]
        total.extend(x[ii]-target[ii])
        jac.append(line_jac(ix,ss[ii],d[ss[ii]]))
    return np.array(total),sp.vstack(jac,format='csr')
def push(p,x0,steps=25,rate=.45,loud=False):
    for t in range(steps):
        u=constraints(p,stiff=5.,spread=.85,relax=.4)
        s,k,h,j,meta=reduced(u)
        v,b=proximity(p,x0)
        wt=1550
        u=(np.r_[s,wt*v],sp.vstack([k,b*wt],format='csr'),*u[2:])
        d=project(u,350,rate)
        if loud:print(t,'err %.5g cost %.5g delta %.5g q %.6g'%(max(abs(h)),np.linalg.norm(s),np.max(abs(d)),np.linalg.norm(v)),meta.round(5),flush=True)
        p+=d*min(1.,.05/np.max(abs(d)))
    return p


def iterate():
    p=start
    stages=[(1.,140.,1.5,35,.85,.24),(.2,40.,2.5,35,.90,.30),
            (.045,80.,3.5,30,1.,.35),(.009,160.,4.5,20,1.,.4),(.002,320.,6.,18,1.,.4)]
    for q,reg,stiff,n,spread,dist in stages:
        p=advance(p,n,reg=reg,progress=q,spread=spread,stiff=stiff,relax=dist)
        print('target tolerance multiplier',q,'max error',max(abs(mission(p)[0])),flush=True)
    ref=refine(p,5,stiff=6)
    p=push(ref.copy(),ref,38,.50)
    p=refine(p,6,stiff=5,spread=.85,relax=.4)
    p=push(p,ref,20,.16)
    return refine(p,6,stiff=5,spread=.85,relax=.4)


def high_precision(p,dest):
    if __package__:
        from . import medium_certificate as m
    else:
        import medium_certificate as m
    from fractions import Fraction
    m.ctx.prec=172
    x=[[round(Fraction(float(t))*m.S) for t in v] for v in p]
    u,d,v=np.linalg.svd(mission(p)[1],full_matrices=False)
    b=np.einsum('ji,kj->ik',v/d[:,None],u)
    for _ in range(3):
        err,_=m.evaluate(x)
        if all(abs(z)<m.R(1)/10**23 for z in err):break
        dx=np.einsum('ij,j->i',b,np.array([float(z) for z in err])).reshape(-1,3)
        x=[[r-round(y*m.S) for r,y in zip(v,w)] for v,w in zip(x,dx)]
    obj=dict(scale=m.S,side=m.SIDE,moved=list(m.SHIFT),xyz=x)
    Path(dest).write_text(json.dumps(obj,separators=(',',':'))+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('--center',type=Path,help='also polish the chart centre with python-flint')
    args=parser.parse_args()
    p=iterate()
    save(p,args.out)
    print('max error before rounding',max(abs(mission(p)[0])))
    pg.report(args.out)
    if args.center:high_precision(p,args.center)
