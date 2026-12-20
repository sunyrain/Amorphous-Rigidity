"""Discrete two-ball response in a 3D cubic, long-wave isotropic lattice.

Unit central springs along the axes and six face diagonals. This is a
benchmark for signs, prefactors and periodic boundary effects, not a fit
to glass. Run with NumPy from the project root. Tests of the algebra in
checks/far_stress.py use only the standard library.
"""
import argparse
import csv
import sys
import numpy as np

FIELDS = ('period','radius','distance_over_radius','sites','energy_per_site',
          'dilation_ratio','axial_ratio','orthogonal_ratio','axial_relative_error')


def upper_half(n):
    assert not n%2
    k = 2*np.pi/n*np.arange(n//2+1)
    multiplicity = np.full(len(k),2)
    multiplicity[[0,-1]] = 1
    return k,multiplicity


def sphere_table(k,R):
    # Sum over signed integer triples by symmetry, storing nonnegative octant.
    i = np.arange(R+1)
    c = np.cos(k[:,None]*i)
    c[:,1:] *= 2
    h = i*i
    indicator = (h[:,None,None]+h[None,:,None]+h[None,None,:] <= R*R)
    partial = np.einsum('ij,jk->ik',c,indicator.astype(float).reshape(R+1,-1))
    count = int(np.einsum('i,ij,j->',c[0],partial[0].reshape(R+1,R+1),c[0]))
    # Store two transformed axes. Last product is done in slabs.
    return count,c,np.einsum('ij,njk->nik',c,partial.reshape(len(k),R+1,R+1))


def cross_symbols(x,y,z):
    # Shape on the bond is the mean of two node values.
    # H0=H(k)/2; off diagonal sin(k_i)*sin(k_j).
    a,b,c = np.cos(x),np.cos(y),np.cos(z)
    s,t,u = np.sin(x),np.sin(y),np.sin(z)
    A,B,C = 3-a*(1+b+c),3-b*(1+c+a),3-c*(1+a+b)
    D,E,F = s*t,s*u,t*u
    V = s*(1+2*b+2*c)
    W = t*(1+2*c+2*a)
    Z = u*(1+2*a+2*b)
    ca,cb,cc = B*C-F*F,A*C-E*E,A*B-D*D
    cd,ce,cf = E*F-D*C,D*F-E*B,D*E-F*A
    det = A*ca+D*cd+E*ce
    near = (x==0)&(y==0)&(z==0)
    if np.any(det[~near]<=0):
        raise ArithmeticError('A nonzero wave number has a nonpositive determinant')
    det[near] = 1
    dx = (ca*V+cd*W+ce*Z)/(2*det)
    dy = (cd*V+cb*W+cf*Z)/(2*det)
    dz = (ce*V+cf*W+cc*Z)/(2*det)
    # Cross with the xx preference. Deduct one third for a traceless strain.
    ii = (3+a+b+c)/2+2*(3+a*b+b*c+c*a)-(V*dx+W*dy+Z*dz)
    xx = (1+a)/2 + 2+a*b+a*c-(s*(1+b+c)*dx+t*a*dy+u*a*dz)
    return ii,xx-ii/3


def benchmark(n,radii,distances=(3,4),slab=3):
    assert min(radii)>0 and min(distances)>2
    assert n>(max(distances)+2)*max(radii)
    k,wt = upper_half(n)
    tables = {r:sphere_table(k,r) for r in radii}
    sums = {r:np.zeros((2,len(k))) for r in radii}
    # Each slab costs O(slab*n^2) storage, with no large 3N^3 square matrix.
    for j in range(0,len(k),slab):
        v = slice(j,j+slab)
        p,q = cross_symbols(k[v,None,None],k[None,:,None],k[None,None,:])
        factor = (wt[v,None,None]*wt[None,:,None]*wt[None,None,:])/n**3
        p *= factor
        q *= factor
        for r,(_,c,tbl) in tables.items():
            ft = np.einsum('ijk,lk->ijl',tbl[v],c)
            if not np.all(np.isfinite(ft)) or np.max(abs(ft))>tables[r][0]+1.e-6:
                raise ArithmeticError("Invalid discrete Fourier amplitude")
            ft *= ft
            sums[r][0,v] = np.sum(p*ft,axis=(1,2))
            sums[r][1,v] = np.sum(q*ft,axis=(1,2))
    for R in sorted(radii):
        count = tables[R][0]
        ii,ix = sums[R]
        energy = sum(ii)
        for d in distances:
            mod = np.cos(d*R*k)
            dil = (np.sum(mod*ii))/energy
            ax = (np.sum(mod*ix))/energy
            # Equal-volume balls and cubic symmetries imply two equal
            # transverse values with axial + 2*transverse = 0 exactly.
            yield (n,R,d,count,energy/count,dil,ax,-ax/2,ax*3*d**3-1)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--large',action='store_true',help='include 384 and 512 periods')
    parser.add_argument('--slab',type=int,default=3)
    args=parser.parse_args()
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(FIELDS)
    cases={48:[2,3,4,6],96:[2,3,4,6,8,12],
           144:[3,4,6,8,12,16],192:[4,6,8,12,16,24],256:[6,8,12,16,24,32]}
    if args.large:
        cases.update({384:[6,8,12,16,24,32,48],512:[8,12,16,24,32,48,64]})
    for n,radii in cases.items():
        w.writerows(benchmark(n,radii,slab=args.slab))
        sys.stdout.flush()


if __name__=='__main__':
    main()
