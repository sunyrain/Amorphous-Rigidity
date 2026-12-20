"""Diagnostics only for the seven-state template (no scientific dependencies).

Truncates at 12 angstrom, radial mesh 0.001, 12-point Legendre on each
half of the ball noise law. See chemical_shell_obstruction for the proof,
which does not use this floating point code, the fitted law or any low-k fill.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import pi,cos,sin,fsum
if __package__:
    from . import chemical_shell_obstruction as ob
else:
    import chemical_shell_obstruction as ob
sg,sh=ob.sg,ob.sh
CENTERS=(2360,2650,2790,2910,3040,3180,3320,3460,3600,3730,3860,4000,4150,
         4290,4430,4580,4730,4860,5000,5130,5260,5400,5550,5700,5850,6000,6150)
SCAN=tuple(range(6300,10501,50))
D=F(3,200)
A=float(ob.A)
R=.093


@lru_cache(None)
def hist(delta):
    radii,diags,terms,_=ob.geometry()
    n=sg.distribution(delta)
    s=sg.ORDER
    freq=Counter(s)
    p=[float(n[k]/F(freq[k[0]]))for k in ob.ST]
    occ=[float(n[k])for k in ob.ST]
    trans={h:Counter(zip(s,s[h:]+s[:h]))for h in range(-3,4)}
    out=[]
    for diag,term,div in zip(diags,terms,(9000,4500,2250)):
        v=defaultdict(float)
        for entries,m in zip(diag,occ):
            for i in entries:v[i]+=m
        for h,b,c,_,_,mat in term:
            for (i,j),entries in mat.items():
                w=trans[h][b,c]*p[i]*p[j]
                for k in entries:v[k]+=w
        histo=defaultdict(float)
        for i,w in v.items():
            if w:
                j,m=radii[i]
                u=(j%2)*.5+m*1000/sg.H
                histo[j//2]+=2*w*(1-u)/div
                histo[j//2+1]+=2*w*u/div
        out.append(dict(histo))
    allpairs=defaultdict(float)
    for chan,m in zip(out,(.8,.4,.2)):
        for i,w in chan.items():allpairs[i]+=w*m
    return out+[dict(allpairs)]


@lru_cache(None)
def smear(a,limit):
    leg=((.1252334085114689,.2491470458134028),
         (.3678314989981802,.2334925365383548),
         (.5873179542866175,.2031674267230659),
         (.7699026741943047,.1600783285433462),
         (.9041172563704749,.1069393259953184),
         (.9815606342467192,.04717533638651183))
    law=[]
    for v,w in leg:
        for t in (1-v,1+v):
            val=w*(.6-.75*t**2+.375*t**3-.01875*t**5)
            law.extend(((R*t,val),(-R*t,val)))
    assert abs(sum(z for _,z in law)-1)<1e-12
    g=[];u=[]
    for i in range(limit+1):
        b=c=0.
        for d,z in law:
            x=a*(i*.001+d)
            y=z*((sin(x)/x)**4 if x else 1.)
            b+=y
            c+=d*y
        g.append(b)
        u.append(c)
    return g,u


def model(delta,c,a=A,chan=3):
    g,u=smear(a,23000 if a==A else 17500)
    return fsum(w*(g[abs(i-c)]+g[i+c]+(u[i+c]+(u[i-c]if i>=c else -u[c-i]))*1000/i)
                for i,w in hist(delta)[chan].items())


def measured(c,a=A,chan=3):
    """Only for targets in the numerical fit. The low-k values are a scenario."""
    assert chan in (2,3)
    b=c/1000
    val=4*pi*pi*.03359/a*(2*b*b/3+1/(2*a*a))
    for n in range(1,round(80*a)+1):
        k=n*.05
        z=k/(2*a)
        q,r=(2/3-z*z+.5*z**3,-2*z+1.5*z*z) if z<1 else ((2-z)**3/6,-.5*(2-z)**2)
        w=-k/(10*a)*(-b*q*sin(k*b)+r*cos(k*b)/(2*a))
        if n<7:x=(-.88 if chan==3 else 0.)
        else:
            row=sh.read()[n-7]
            x=(float(row['NN'])-1 if chan==3 else float(row['GGplus3'])-4)
        val+=w*x
    return val if chan==3 else val/5


def diagnostics():
    result={}
    for s in (-D,D):
        def gg(c,a):return model(s,c,a,2)
        j=gg(3400,3)-2*gg(4250,3)/3
        k=gg(3500,4)-.4*gg(4125,3.5)
        v={b:model(s,b)-measured(b)for b in CENTERS+SCAN}
        result[s]=((gg(4250,3),gg(5250,2.5),j,k),
                   max(abs(v[b])for b in CENTERS[:15]),
                   max(abs(v[b])for b in CENTERS),
                   (min((v[b],b)for b in SCAN),max((v[b],b)for b in SCAN)))
    return result


if __name__=='__main__':
    print(diagnostics())
    print('NN (12 angstrom cutoff, scenario only)')
    print('center    target     soft      hard')
    for b in CENTERS+(6500,6850,7450,8150,9850):
        print('%6.3f %10.6f %10.6f %10.6f'%(
            b/1e3,measured(b),model(-D,b),model(D,b)))
