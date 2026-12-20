"""Topology bounds from the GeSe4 isotope-substitution data.

Proof comparisons and all asserted bounds use integer or rational arithmetic.
Displays only use floating point. See CHEMICAL_PAIR_BUDGET.md for hypotheses.
"""
from csv import DictReader
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, factorial
from pathlib import Path

if __package__:
    from . import chemical_shell as sh, chemical_pair_profile as pp
else:
    import chemical_shell as sh, chemical_pair_profile as pp

PAIR=Path(__file__).parent/'data'/'bath_00638.csv'
T=F(1,4)
PEAKS=tuple(map(F,('2.50','.33','1.28')))
ERR=tuple(map(F,('.20','.02','.02')))
L=sum(PEAKS)-sum(ERR)
PHI653=F(97,1500)
# q, phi, nu2, D
CASES={
    '90L limit':(F(307,800),F(1,20),F(1,200),F(0)),
    '653':(F(347,1000),PHI653,F(0),F(0)),
    'F':(F(27,96),F(6,96),F(10,96),F(-1,24)),
}
GRID=(F('2.88'),F('4.05'),F('4.60'),F('5.40'))


def capacity(q,phi,nu2,t=T):
    """Distinct Ge neighbours via one or two intermediate Se atoms, per Ge."""
    return (2*(q+4*t-1)-phi+2*nu2)/t


def d_lower(q,phi,m,remote=0,pure=0,t=T):
    """Lower bound on the chain-only D (no contribution from isolated Se)."""
    return q+phi/2-6*t+3*t*(m-remote)/2-pure


def remote_floor(q,phi,m=L,D=0,pure=0,t=T):
    return max(0,m-4+2*(q+phi/2-D-pure)/(3*t))


@lru_cache(None)
def curves():
    assert sha256(PAIR.read_bytes()).hexdigest()==(
        'a0402d8f4b44377139647ced1ad8a865ca9e4bc3090e73d679d54398cbadbd0e')
    g={}
    with PAIR.open(encoding='utf8') as source:
        for row in DictReader(source):
            tag=row['series']
            if tag.startswith('g4_GeGe'):
                g.setdefault(tag,[]).append((F(row['r_A_or_q_invA']),F(row['value'])))
    assert set(g)=={'g4_GeGe'+s for s in ('','_MD2','_MD4','_MD5')}
    return g


def processed(tag='g4_GeGe',l=GRID[0],r=GRID[-1]):
    """Linear interpolation in g, including negative lobes. Interval encloses pi."""
    assert l<r
    g=curves()[tag]
    assert g[0][0]<=l<r<=g[-1][0]
    val=F(0)
    for (a,s),(b,t) in zip(g,g[1:]):
        assert a<b
        x,y=max(l,a),min(r,b)
        if x<y:
            k=(t-s)/(b-a)
            val+=(s-k*a)*(y**3-x**3)/3+k*(y**4-x**4)/4
    val*=4*sh.RHO/5
    return tuple(sorted((sh.PI*val,(sh.PI+sh.EPS)*val)))


def volume(r):
    return (1+r/F('1.05'))**3-1


CORE_A=F('2.35')
CORE_B=F('1.10')


def pack10(r,b):
    d=F('1.05')
    u=r-b
    assert u>0
    return (volume(r)/u**10+3/d**3*(u**(-7)/7+
        2*(b+d)*u**(-8)/8+(b+d)**2*u**(-9)/9))/CORE_A**10


def core_cap():
    """Hard-core upper bound, per centre, for the positive sinc^10 channel."""
    sh.mach()
    z=CORE_A*(F('2.10')-CORE_B)
    assert z==CORE_A
    assert sum((-1)**j*z**(2*j)/factorial(2*j+1) for j in range(7))<F('.303')
    t=CORE_A*(F('2.40')-CORE_B)
    assert t<sh.PI and (sh.PI+sh.EPS-t)/t<F('.23')
    # First nonzero extremum of |sinc| above pi occurs past 4.25.
    a=F('4.25')
    assert a*(1-(a-sh.PI)**2/2)>1
    assert F('.23')**2*(1+a*a)>1
    bound=volume(F('2.40'))*F('.303')**10+volume(F('3.50'))*F('.23')**10
    bound+=pack10(F('3.50'),CORE_B)+pack10(F('2.10'),-CORE_B)
    assert bound<F('.000262')
    return bound


def spline9(t,d):
    """Centred cardinal B spline and first derivatives, exact at rational t."""
    assert 0<=t<=5 and d in (0,1,2)
    power=9-d
    return sum((-1)**(j+d)*comb(10,j)*max(F(0),5-t-j)**power
               for j in range(5))/factorial(power)


@lru_cache(None)
def core_readout():
    """Return centre, pointwise-error multiplier, six-point cost, density cost."""
    sh.mach()
    A,b=CORE_A,CORE_B
    base=4*sh.PI**2*sh.RHO/A*(b*b*spline9(0,0)-spline9(0,2)/(2*A)**2)
    assert base*((sh.PI+sh.EPS)**2/sh.PI**2-1)<F('1e-14')
    center=base
    sigma=missing=F(0)
    error=F('1e-14')
    for n in range(1,471):
        k=n*sh.STEP
        t=k/(2*A)
        B,D=spline9(t,0),spline9(t,1)
        j=round(k*b/(2*sh.PI))
        y=k*b-2*j*sh.PI
        assert 0<=j<=5 and abs(y)<sh.PI
        sn=sum((-1)**m*y**(2*m+1)/factorial(2*m+1) for m in range(15))
        cs=sum((-1)**m*y**(2*m)/factorial(2*m) for m in range(16))
        scale=2*k*sh.STEP/A
        w=scale*(b*B*sn-D*cs/(2*A))
        e=scale*(b*abs(B)+abs(D)/(2*A))*(2*j+1)*sh.EPS
        if n<=6:
            assert w>e
            missing+=w+e
        else:
            row=sh.read()[n-7]
            center+=w*(row['NN']-1)
            error+=e*abs(row['NN']-1)
            sigma+=(abs(w)+e)*row['dNN']
    rho=base*F(3,3359)+error*F(3362,3359)
    assert center>F('.027623') and sigma<F('.002899')
    assert missing<F('.005176') and rho<F('.000274')
    assert error<F('1e-11')
    return center,sigma,missing,rho


def core_required(tau,zero_traces=True):
    """Necessary lower bound on TV(F''') for a 2.10-A hard core."""
    core_cap()
    core_readout()
    den=(768 if zero_traces else 384)*20**4
    return max(0,F('.021911')-F('.002899')*tau)*den


@lru_cache(None)
def ge_readout(single=False):
    """Positive weighting of Ge-centred all-species contacts via NN and NC."""
    kernels=((358,100),) if single else pp.CHANNEL
    t=[(F(p,100),sh.aperture(F(c,100))) for c,p in kernels]
    base=sum(p*b for p,(b,_) in t)
    center=base
    num=F('1e-13')
    sn=sc=missing=F(0)
    for i in range(470):
        w=sum(p*u[i][0] for p,(_,u) in t)
        e=sum(p*u[i][1] for p,(_,u) in t)
        if i<6:
            assert w>e
            missing+=w+e
            continue
        row=sh.read()[i-6]
        v=row['NN']+5*(row['NCminus02']+F('.2'))
        assert abs(v-(row['GGplus3']-3+4*row['GS'])/5)<=F('1.000001e-7')
        center+=w*(v-1)
        num+=e*abs(v-1)
        sn+=(abs(w)+e)*row['dNN']
        sc+=5*(abs(w)+e)*row['dNC']
    rho=base*F(3,3359)+num*F(3362,3359)
    row=center,sn,sc,missing,rho
    assert all(x<y for x,y in zip(row,GE_CAP[single]))
    return row


GE_CAP={
    False:tuple(map(F,('2.534466','.007384','.082144','.031414','.001910'))),
    True:tuple(map(F,('2.988209','.012834','.142724','.028890','.001727'))),
}


def upper(tn=8,tc=2,M=10**6,low=1,single=False):
    assert min(tn,tc,M)>=0
    ge_readout(single)
    u,v,w,z,e=GE_CAP[single]
    return u+v*tn+w*tc+z*max(0,low-1)+e+F(M,sh.VOLUME)


def rms2(phi,**kwargs):
    assert 0<=phi<F(1,2)
    return max(0,(1-upper(single=True,**kwargs)/(4-8*phi))*F(3,2)/sh.A**2)


@lru_cache(None)
def contacts(max_radius=12):
    """Contact weights for mixed and ordinary CS arms. Radius in 0.01 A."""
    assert max_radius in (10,11,12)
    xm,xc,rows=pp.focused()
    if max_radius!=12:
        xm+=min(x for x,_ in rows[:max_radius+1])-min(x for x,_ in rows)
        xc+=min(x for _,x in rows[:max_radius+1])-min(x for _,x in rows)
    lim={12:('.5276','.8588'),11:('.5351','.8658'),10:('.5423','.8723')}
    lo=tuple(map(F,lim[max_radius]))
    assert xm>lo[0] and xc>lo[1]
    return lo


def network_floor(q,phi,max_radius=12):
    a,b=contacts(max_radius)
    return (4-8*q)*a+8*(q-phi)*b


def qmax(phi,max_radius=12,correction=0,**kwargs):
    a,b=contacts(max_radius)
    return (upper(**kwargs)+correction+8*phi*b-4*a)/(8*(b-a))


def chemical_bound(c,nu2=0,nu3=0,nu4=0,error=0,pure=0,t=T,max_radius=12,**kwargs):
    """Eliminate q,phi given a lower bound c on ordinary one-Se bridges.

    For t != 1/4 one must also convert the contact signal for that composition.
    """
    a,b=contacts(max_radius)
    return (1-4*t+(1+3*b/a)*c-3*t*(upper(**kwargs)+error)/(2*a)
            +3*nu2+2*nu3+nu4-pure)


def assignment_limits(q,phi,mass=F('1.57'),t=T):
    """If D<=0, maximum fraction of observed GG contacts via two Se."""
    p=1-2*t-q
    v=p-max(0,q-phi)/3
    assert v>=0
    return min(1,2*v/(t*mass))


def coarse_ratio(q,w,p=F(1,2)):
    """Pair ratio for X=(Se,Se), Y=the rest, direct Se-Se bonds only."""
    assert 0<w<=min(q,p-q)
    return (q-w)*(p-q-w)/w**2


def ratio_ceiling(c0,max_radius=None,error=0,**kwargs):
    """At x=.2, necessary if D<=0 and c>=c0. None means infeasible."""
    q0=max(F(1,4),c0)
    if max_radius is not None:
        a,b=contacts(max_radius)
        q0=max(q0,(4*a+8*b*c0-upper(**kwargs)-error)/(8*a))
    if q0+c0/3>F(1,2):
        return q0,None
    return q0,coarse_ratio(q0,c0/3)


def budget_after_error(limit,e):
    assert 0<=e<1
    return limit*((1+e)/(1-e))**2


def nmr_limit(full=False,phi_floor=F(0),max_radius=None,error=F(0)):
    """Worst D<=0 within the stated c,q,M bands. Only the listed cases."""
    c0=F('.33')
    if full and max_radius is None and phi_floor==0:
        # On [.33,.345], J(c)=-1.1799/c^2 +6.42/c -8 increases.
        c0=F('.345')
        assert 2*F('1.1799') > F('6.42')*c0
    q0,_=ratio_ceiling(c0,max_radius,error)
    q0=max(q0,c0+phi_floor)
    if full:
        assert q0+c0>=F('.69')
        assert phi_floor in (0,F('.05'))
    w=c0/3
    if q0+w>F('.5'):
        return None
    v2=F('.5')-q0-w
    ratio=coarse_ratio(q0,w)
    return (q0,c0,v2,8*v2/F('1.57'),ratio,
            budget_after_error(ratio,F('.05')),L-4+4*(q0-c0)+8*w)


def fpmd(delta=F('.005'),mismatch_x=0,mismatch_y=0,e=F('.04')):
    """Bouzid 2016 Figure 13. No ideal coordination completion or phi input."""
    q,a2,a4,a5,a6=map(F,('.2827','.2090','.0828','.2082','.1246'))
    hi=q+delta
    xx=(a4-delta)/4+2*(a5-delta)/5+(a6-delta)/2-mismatch_x
    yy=(a2-delta)/2-mismatch_y
    assert 0<xx<hi and yy>0 and min(delta,e,mismatch_x,mismatch_y)>=0
    jj=xx*yy/(hi-xx)**2
    mult=budget_after_error(F(1),e)
    other=F(16,23)*mult
    return (xx,yy,hi-xx,jj,jj/mult,other,yy-other*mult*(hi-xx)**2/xx)


def composition_envelope(xmin=F('.1995'),pure=F(0),e=F('.04')):
    """Upper response ratio for 5x-1+(1-x)D<=0 over x in [xmin,.2001]."""
    assert F('.1995')<=xmin<=F('.2001') and 0<=pure<=F('.004')
    # The first branch of J(c) is increasing by these common bounds.
    assert 18*F('.686')*F('.184')>(6*F('.690')+12*F('.191'))*F('.346')
    delta=1-4*xmin/(1-xmin)
    q=(F('.69')+delta)/2
    c=(F('.69')-delta)/2
    w=(c-pure)/3
    p=(1+delta)/2
    assert p-q==F('.155')
    j=coarse_ratio(q,w,p)
    return j,budget_after_error(j,e)


def arm_filter(max_radius):
    """D interval under the NMR sensitivity bands and the Ge-centered test."""
    a,b=contacts(max_radius)
    assert b/a>F(4,3)
    q0=(4*a+8*b*F('.33')-upper())/(8*a)
    assert q0>F(3,8)
    cmax=(upper()/8-F('.09')*a)/b
    return q0,cmax,3*q0+F('.33')-F('1.5'),F('.33')-3*q0/4


def output():
    def show(*vs):
        print(' '.join(f'{float(x):.9f}' for x in vs))
    for tag in curves():
        print(tag)
        show(*(processed(tag,a,b)[0] for a,b in zip(GRID,GRID[1:])),
             processed(tag)[0])
    print('Peak budget',L)
    for name,(q,phi,v2,D) in CASES.items():
        print(name)
        show(capacity(q,phi,v2),L-capacity(q,phi,v2),remote_floor(q,phi),
             d_lower(q,phi,L),network_floor(q,phi))
        show(assignment_limits(q,phi),2*v2/(T*F('1.57')))
        show(coarse_ratio(q,F(1,2)-q-v2),q-phi-3*(F(1,2)-q-v2))
    print('Bounds for D<=0 given c>=.33')
    for r in (None,12,11,10):
        z,j=ratio_ceiling(F('.33'),r)
        if j is None:
            print(r,float(z),'infeasible')
        else:
            show(z,j,budget_after_error(j,F('.05')))
    print('Full NMR sensitivity filters')
    for ph,r in ((0,None),(F('.05'),None),(0,12),(0,11)):
        show(*nmr_limit(True,ph,r))
    print('Bouzid FPMD, joint signals, leakage of YY')
    show(*fpmd())
    print('Bounds across x=.1995--.2001')
    for a in ('0','.001','.0015','.002'):
        show(*composition_envelope(pure=F(a)))
    print('Hard-core, readout, TV for tau=3')
    show(core_cap(),*core_readout(),core_required(3))
    print('Ge-centred readouts')
    for single in (False,True):
        show(*ge_readout(single))
    print('Lower profile weights')
    for r in (12,11,10):
        show(*contacts(r),network_floor(*CASES['90L limit'][:2],r),qmax(F('.05'),r))
        a,b=contacts(r)
        show(*arm_filter(r))
        low=chemical_bound(F('.33'),max_radius=r)
        show(low,max(0,-2*low/3),3*upper()/(8*(a+3*b)),(8*a/3)*low)
    print('Sensitivity to response, smoothing and missing grid')
    for tn,tc,M in ((8,1,10**6),(8,2,10**6),(8,2,2*10**6),(8,3,5*10**6)):
        z=dict(tn=tn,tc=tc,M=M)
        print(tn,tc,M)
        show(upper(**z),upper(**z,single=True),qmax(F('.05'),**z),
             *(float(rms2(F(p),**z))**.5 for p in ('0','.05','.08')))


if __name__=='__main__':
    output()
