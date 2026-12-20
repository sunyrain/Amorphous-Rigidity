"""Checks on the two moment-matched 380-atom cells.

Use as a standard-library unittest. The optional --arb invocation requires
NumPy and python-flint to audit every Cartesian derivative independently.
No fitting, randomness or data downloads.
"""
import ast
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese_range_test as obs, bath_diagnostics as bath, paired_rank as rank

pg=obs.pg
c=pg.c
SPECTRAL=(1.,2.)
SHELL=((5.375,1.125),(7.625,1.125),(9.875,1.125))
PAIRS=("GeGe","GeSe","SeSe")
OMIT=(1,4,7,10,13,15)


def declarations():
    """Read two literal tuples without importing an optional solver."""
    source=Path(rank.__file__).with_name("medium_certificate.py")
    tree=ast.parse(source.read_text())
    values={line.targets[0].id:ast.literal_eval(line.value)
            for line in tree.body if isinstance(line,ast.Assign)
            and isinstance(line.targets[0],ast.Name)
            and line.targets[0].id in ("TARGET","SUB")}
    return values["TARGET"],values["SUB"]


def targets(sub_shell=6,sub_peak=8):
    vals=[r[0] for q in SPECTRAL for r in obs.estimate("band",q,.6)]
    for a,h in SHELL:
        vals.extend(obs.processed(lambda x:obs.taper(x-a,h,3),a-h,a+h,sub=sub_shell))
    d=bath.read_data()
    vals.extend(k*bath.radial_window(d["g4_"+tag],4,sub=sub_peak)
                for tag,k in zip(PAIRS,(1,4,4)))
    vals.extend([2.37,2.35])
    return tuple(round(10**8*x) for x in vals)


class MediumCrosscheck(unittest.TestCase):
    def test_frozen_targets(self):
        values,sub=declarations()
        self.assertEqual(values,targets())
        self.assertEqual(sub,tuple(i for i in range(20) if i not in OMIT))
        alt=targets(48,64)
        self.assertEqual([(i,y-x) for i,(x,y) in enumerate(zip(values,alt)) if x!=y],
                         [(6,1),(9,1),(16,-1)])

    def test_same_ge_and_omitted_coordinates(self):
        a,b=map(rank.center,pg.DUO)
        self.assertEqual(a[:76],b[:76])
        self.assertEqual(tuple(i for i in range(c.N) if a[i]!=b[i]),rank.SHIFT)
        self.assertEqual(len(rank.SHIFT),10)
        # For an unordered pair x^2 NN + 2x NC + CC selects only Ge-Ge.
        x=Q(1,5)
        for i in (0,1):
            for j in (0,1):
                u,v=i-x,j-x
                self.assertEqual(2*x*x+2*x*(u+v)+2*u*v,2*i*j)
        self.assertEqual(40-len(OMIT),34)

    def test_affine_and_internal_ranks_at_exact_center(self):
        # Independent full matrix with box-crossing terms instead of the
        # relative-vector strain columns used by the Gram computation.
        for index,code in enumerate(pg.DUO):
            ge,bonds=c.atom_graph(*pg.getrules(code))
            p=rank.center(code)
            for prime in (1_000_000_007,2_147_483_647):
                r,t,flags=c.rank_lower(ge,bonds,mod=prime,coords=(rank.L,p))
                self.assertEqual((r,t,flags),(1110,1110+6*index,(index,)*4))
            self.assertEqual(c.certificate(*pg.getrules(code))[-2:],(1110,1110+6*index))

    def test_safe_bands_and_gram_displacement(self):
        for code in pg.DUO:
            p,adj,bonds=rank.geometry(code)
            ds=[pg.nearest(p[i],p[j],rank.L)[0] for i,j in combinations(range(c.N),2)]
            self.assertGreater(min(abs(4*d-rank.L**2) for d in ds),200*10**36)
            # Open margins for the nonlinear position correction.
            a,b,e=[(m*rank.U//1000)**2 for m in (2317,2413,2974)]
            self.assertTrue(all((a<d<b or d>e) for d in ds))
            for i,nb in enumerate(adj):
                for (j,g),(l,h) in combinations(nb,2):
                    u=pg.distance_vector(rank.L,p,i,j,g)
                    v=pg.distance_vector(rank.L,p,i,l,h)
                    self.assertLess(2*pg.dot(u,v)**2,pg.dot(u,u)*pg.dot(v,v))
            # For component perturbation e<=1e-15, |delta d|_2 <= 4e.
            # A displacement row changes by <=sqrt(2)*4e and its six
            # strain entries by <=sqrt(2)*11*4e in Euclidean norm.
            raw=list(c.bars(adj,bonds))
            maxlen=max(pg.dot(d,d) for i,j,g in raw
                       for d in [pg.distance_vector(rank.L,p,i,j,g)])
            self.assertLess(maxlen,25*rank.U**2)
            self.assertLess(len(raw)*32*(1+11**2),3500**2)
            self.assertLess(3500*rank.K,10**15)

    def test_shifted_gram_application(self):
        # Compare all components of the interval Gram acting on a signed
        # integer vector with the direct Cartesian action followed by the
        # transpose. Strain is represented here as a symmetric 3x3 array.
        for code in pg.DUO:
            p,adj,bonds=rank.geometry(code)
            raw=list(c.bars(adj,bonds))
            pins=set(rank.s.lr.pins(code,pg.MATCH))
            order=c.order(raw)
            free=sorted((j for j in range(3,3*c.N) if j not in pins),
                        key=lambda j:order[j//3]+j%3)
            H=rank.gram(code)
            z=[((i*11+7)*i+9)%29-14 for i in range(len(H))]
            vel=[0]*(3*c.N)
            for j,v in zip(free,z):
                vel[j]=v
            ind=((0,3,5),(3,1,4),(5,4,2))
            s=z[len(free):] or [0]*6
            back=[0]*len(vel)
            elastic=[0]*6
            for i,j,g in raw:
                d=pg.distance_vector(rank.L,p,i,j,g)
                y=sum(d[k]*(vel[3*j+k]-vel[3*i+k])*rank.U for k in range(3))
                y+=sum(d[k]*d[l]*s[ind[k][l]] for k in range(3) for l in range(3))
                for k in range(3):
                    back[3*i+k]-=y*d[k]*rank.U
                    back[3*j+k]+=y*d[k]*rank.U
                    for l in range(3):
                        elastic[ind[k][l]]+=y*d[k]*d[l]
            expected=[back[j] for j in free]+elastic[:len(H)-len(free)]
            mid=[0]*len(H)
            rad=[0]*len(H)
            for i,row in enumerate(H):
                for j,(a,b) in row.items():
                    mid[i]+=a*z[j]
                    rad[i]+=b*abs(z[j])
                    if i!=j:
                        mid[j]+=a*z[i]
                        rad[j]+=b*abs(z[i])
            for u,v,a,b in zip(z,expected,mid,rad):
                norm=rank.U**4
                target=(v-u*(norm//(rank.K**2)))*rank.s.UNIT
                self.assertLessEqual(abs(a*norm-target),b*norm)

    def test_second_derivative_budget(self):
        # Mixed second directional derivatives for two sup-norm unit
        # directions. Use |sinc'| <= 1/2 and |sinc''| <= 1/3.
        k=Q(47,8)
        peak=Q(380*379,2*38)*12*(2*k*k*(3+Q(4,3))+4*k/2)
        shell=379*12*(36*Q(14,10)**2+6*Q(14,10)/2)
        # Full-lattice band coefficient before division by N < .005
        # since dk < .3, D >= .45, pi > 3.1.
        spec=19**3*Q(5,1000)*380*12*Q(26,10)**2
        self.assertLess(max(peak,shell,spec),10**8)
        self.assertLess(10**8*333**2*10,10**18)


def gradient_audit():
    """Rebuild the two full 20 x 1170 Jacobians using different formulas.

    Use both reciprocal signs, the opposite Fourier convention, direct
    Gauss-Legendre normalization, and complex-step derivatives with
    respect to pair distances. The optional certificate uses one
    half-lattice and analytic real derivatives.
    """
    import numpy as np
    from research import medium_certificate as m
    m.ctx.prec=180
    points=m.read()
    p=np.array(points,dtype=float)/float(m.S)
    L=float(m.SIDE/m.S)
    shifted=tuple(i for i,(a,b) in enumerate(zip(*(rank.center(k) for k in pg.DUO))) if a!=b)
    one=np.arange(c.N)
    two=one.copy()
    two[list(shifted)]=np.arange(c.N,c.N+len(shifted))
    assert tuple(one)==m.I and tuple(two)==m.J
    freq=np.indices((21,21,21)).reshape(3,-1).T-10
    K=freq*(2*np.pi/L)
    km=np.linalg.norm(K,axis=1)
    nodes,weights=np.polynomial.legendre.leggauss(40)
    cc=np.where(one<76,.8,-.2)
    atoms=np.stack((np.ones(c.N),cc),axis=1)
    iu,ju=np.triu_indices(c.N,1)
    element=(iu>=76).astype(int)+(ju>=76)
    pair_factors=(np.full(len(iu),2.),2*cc[iu]*cc[ju],cc[iu]+cc[ju])

    def full(index):
        q=p[index]
        amp=np.exp(-1j*np.einsum("vk,jk->vj",K,q))
        modes=np.einsum("vj,ja->va",amp,atoms)
        un=np.zeros((20,c.N,3))
        values=np.zeros(20)
        for number,Q0 in enumerate(SPECTRAL):
            mask=np.abs(km-Q0)<.6
            norm=.6*np.dot(weights,(Q0+.6*nodes)**2*np.cos(np.pi*nodes/2)**4)
            w=(2*np.pi/L)**3*np.cos(np.pi*(km[mask]-Q0)/1.2)**4/(4*np.pi*norm*c.N)
            v=modes[mask]
            for col,(a,b) in enumerate(((0,0),(1,1),(0,1)),3*number):
                values[col]=np.sum(w*(v[:,a].conj()*v[:,b]).real)
                z=(v[:,a,None].conj()*atoms[:,b]+v[:,b,None].conj()*atoms[:,a])
                ds=(z*amp[mask]).imag
                un[col]=np.einsum("v,vj,vk->jk",w,ds,K[mask])
        disp=q[iu]-q[ju]
        disp-=L*np.rint(disp/L)
        dist=np.linalg.norm(disp,axis=1)
        dr=disp/dist[:,None]
        eps=1.e-25

        def accumulate(col,mask,fun,factor):
            z=fun(dist[mask]+eps*1j)*factor
            values[col]=np.sum(z.real)
            y=z.imag[:,None]/eps*dr[mask]
            np.add.at(un[col],iu[mask],y)
            np.add.at(un[col],ju[mask],-y)

        for j,(center,h) in enumerate(SHELL):
            msk=np.abs(dist-center)<h
            for col,fact in enumerate(pair_factors,6+3*j):
                accumulate(col,msk,lambda r:np.cos(np.pi*(r-center)/(2*h))**6,
                           fact[msk]/c.N)
        def kern(r):
            return sum(np.sinc(5.875*(r+a)/np.pi)**4 for a in (-3.04,3.04))
        for tag,w in enumerate((2/76,1/76,2/304)):
            accumulate(15+tag,(element==tag)&(dist<L/2),kern,w)
            if tag:
                mask=(element==tag)&(dist<2.75)
                accumulate(17+tag,mask,lambda r:r,1/np.sum(mask))
        jac=np.zeros((20,len(p),3))
        jac[:,index,:]=un
        return values,jac.reshape(20,-1)

    def original(index):
        val=[m.R(0) for j in range(20)]
        grad=[[m.R(0)]*(3*len(p)) for j in range(20)]
        m.real_sums(points,index,val,grad)
        m.spectral(points,index,val,grad)
        return val,grad

    jacobians=[]
    for index,idx in zip((one,two),(m.I,m.J)):
        v,J=full(index)
        w,H=original(idx)
        diff=np.max(np.abs(v-np.array([float(x) for x in w])))
        dj=np.max(np.abs(J-np.array([[float(x)for x in row] for row in H])))
        residues=[abs(x-m.R(y)/10**8) for x,y in zip(w,m.TARGET)]
        print("20 values max",diff,"20 x 1170 gradient max",dj,
              "20 full ball residuals max",max(float(x.abs_upper()) for x in residues))
        assert diff<1.e-11 and dj<1.e-11
        assert all(x<m.R(1)/10**23 for x in residues)
        jacobians.append(H)
    H,K=jacobians
    for col in (0,3,6,9,12):
        assert all(abs(H[col][i]-K[col][i]+10*(H[col+2][i]-K[col+2][i])
                       +25*(H[col+1][i]-K[col+1][i]))<m.R(1)/10**30
                   for i in range(3*len(p)))
    assert all(abs(u-v)<m.R(1)/10**30 for u,v in zip(H[15],K[15]))
    print("all six omitted-row derivative identities verified")


if __name__=="__main__":
    if "--arb" in sys.argv:
        gradient_audit()
    else:
        unittest.main()
