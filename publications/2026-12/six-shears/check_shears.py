"""Verify the formulas by direct real 3x3 response tensors, independently of harmonics."""
from pathlib import Path
import csv
import math
import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent
T=np.eye(3)


def basis():
    return np.array([np.diag([1.,-1.,0.])/np.sqrt(2),np.diag([1.,1.,-2.])/np.sqrt(6)]+[
        (np.outer(i,j)+np.outer(j,i))/np.sqrt(2) for i,j in zip(T,np.roll(T,-1,axis=0))])


V=basis()


def old():
    theta=.5*np.arcsin(np.sqrt(2/5))
    return np.array([(a*np.cos(t)+n*np.sin(t),-a*np.sin(t)+n*np.cos(t)) for a,n in
                     zip(T,np.roll(T,-1,axis=0)) for t in (theta,-theta)])


def rule():
    t=1/np.sqrt(5); r=2*t; c=(1+t)**2/4
    alpha=np.arccos(np.sqrt((1+5*c*c)/(60*c*c)))
    beta=np.arccos(5*c*np.cos(alpha))
    pairs=[]
    for sign in (1,-1):
        for j in range(5):
            phi=2*np.pi*j/5+(0. if sign==1 else (np.pi+4*alpha)/5)
            l=np.array([t*np.cos(phi),t*np.sin(phi),-r])
            h=np.array([-np.sin(phi),np.cos(phi),0.])
            a=phi+sign*alpha/2
            pairs.append((l*np.cos(a)-h*np.sin(a),l*np.sin(a)+h*np.cos(a)))
        a=(np.pi+sign*beta)/2
        pairs.append(([np.cos(a),-np.sin(a),0.],[np.sin(a),np.cos(a),0.]))
    return np.array(pairs)


def measured(pairs,angles):
    u,v=pairs[:,0,:],pairs[:,1,:]
    c,s=np.cos(angles).reshape(-1,1),np.sin(angles).reshape(-1,1)
    a=u*c+v*s;n=-u*s+v*c
    D=np.einsum('ni,kij,nj->nk',a,V,n)
    H=(np.einsum('ni,kij,nj->nk',n,V,n)-np.einsum('ni,kij,nj->nk',a,V,a))/2
    return D.T@D/len(D)-np.eye(5)/10,H.mean(0)


def check():
    c=(3+sp.sqrt(5))/10
    x=sp.sqrt((1+5*c*c)/(60*c*c));y=5*c*x
    assert bool(0<x) and bool(x<1) and bool(y<1)
    assert sp.simplify(10*c*x-2*y)==0
    assert sp.simplify(10*c**2*(2*x**2-1)+2*(2*y**2-1))==0
    assert all(sp.simplify(((3+q*sp.sqrt(5))/10)**2-sp.Rational(7,25))!=0 for q in (1,-1))
    design=rule()
    np.testing.assert_allclose(design@design.transpose(0,2,1),np.tile(np.eye(2),(12,1,1)),atol=4.e-15,rtol=0.)
    b=np.cross(design[:,0],design[:,1]);I=np.eye(3)
    fourth=np.einsum('ni,nj,nk,nl->ijkl',b,b,b,b)/12
    ref=(np.einsum('ij,kl->ijkl',I,I)+np.einsum('ik,jl->ijkl',I,I)+np.einsum('il,jk->ijkl',I,I))/15
    np.testing.assert_allclose(fourth,ref,atol=5.e-15,rtol=0.)
    peak=0.; original=old()
    for d in np.linspace(-np.pi,np.pi,1025):
        A,h=measured(design,d)
        peak=max(peak,np.linalg.norm(A),np.linalg.norm(h))
        C,g=measured(original,d)
        q=np.sqrt((5*(1-np.cos(4*d))**2+4*np.sin(4*d)**2)/2400)
        np.testing.assert_allclose([np.linalg.norm(C),np.linalg.norm(g)],[q,abs(np.sin(2*d))/np.sqrt(10)],rtol=0.,atol=5.e-15)
    assert peak<1.e-14
    rng=np.random.default_rng(25122026)
    for trial in range(2048):
        C=rng.normal(size=(5,5)); C=(C+C.T)/2;g=rng.normal(size=5)
        eps=rng.normal(size=12)*.02
        M,h=measured(design,rng.normal()+eps)
        err=abs(np.sum(M*C)+h@g)
        delta=np.ptp(np.linalg.eigvalsh(C))
        bnd=.5*delta*np.mean(abs(np.sin(2*eps)))+np.sqrt(2.)*np.linalg.norm(g)*np.mean(abs(np.sin(eps)))
        assert err<bnd+1.e-13
    print('Exact identities, 1025 common rotations and 2048 perturbations passed. Max residual %.4g'%peak)
    return design


if __name__=='__main__':
    arr=check()
    with (HERE/'shear-directions.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['id','ring','ax','ay','az','nx','ny','nz','weight'])
        for j,p in enumerate(arr):
            w.writerow([j+1,'pole' if j%6==5 else ('plus' if j<6 else 'minus'),*p.ravel(),1/12])
