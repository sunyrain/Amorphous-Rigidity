"""Static shear inversion in STATIC_INFERENCE.md.

Use ints, decimal strings or fractions for data and support endpoints.
No nonlinear numerical fitting is used by interval(). The examples and
width_* helpers use binary64 only to display analytic formulas.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import hypot, isqrt, prod, sqrt


def _validate(us):
    if not us or min(us)<=0 or len(set(us))!=len(us):
        raise ValueError('Need distinct, strictly positive frequencies.')


def samples(spectrum,us):
    """Generate an exact data sheet from (rate, mass) entries, incl. K at zero."""
    mu=[(F(x),F(w)) for x,w in spectrum]
    us=list(map(F,us))
    _validate(us)
    if any(x<0 or w<0 for x,w in mu):
        raise ValueError('Negative rate or mass.')
    return (sum(w for x,w in mu),
            [(u,sum(w*u*u/(u*u+x*x) for x,w in mu),
                sum(w*x*u/(u*u+x*x) for x,w in mu)) for u in us])


def _q(us):
    q=[F(1)]
    for u in us:
        q=[a*u*u+b for a,b in zip(q+[0,0],[0,0]+q)]
    return q


def moments(M,sheet):
    """Return Q, C in ascending degree (S3), by exact polynomial interpolation."""
    us=[F(line[0]) for line in sheet]
    _validate(us)
    q=_q(us)
    n=len(us)
    rows=[q+[F(M)]]
    for j,(u,A,B) in enumerate(sheet):
        p=_q(us[:j]+us[j+1:])
        u=F(u)
        rows.append([v*u*u for v in p]+[0,0,F(A)])
        rows.append([0]+[v*u for v in p]+[0,F(B)])
    for i in range(2*n+1):
        k=next(k for k in range(i,len(rows)) if rows[k][i])
        rows[i],rows[k]=rows[k],rows[i]
        lead=rows[i][i]
        rows[i]=[x/lead for x in rows[i]]
        for k,row in enumerate(rows):
            if k!=i and row[i]:
                rows[k]=[x-row[i]*y for x,y in zip(row,rows[i])]
    return q,[r[-1] for r in rows]


@dataclass(frozen=True)
class Root:
    """Exact irrational endpoint center + sign sqrt(radicand)."""
    center:F
    sign:int
    radicand:F

    def __float__(self):
        # Rationalize if the two terms nearly cancel.
        if self.sign*self.center<0:
            return (float(self.center**2-self.radicand)/
                    (float(self.center)-self.sign*sqrt(float(self.radicand))))
        return float(self.center)+self.sign*sqrt(float(self.radicand))

    def compare(self,x):
        """Sign of self - rational x."""
        z=self.sign*(F(x)-self.center)
        return self.sign*(1 if z<=0 or z*z<self.radicand else -1)


def _root(center,sign,r2):
    a=isqrt(r2.numerator)
    b=isqrt(r2.denominator)
    if a*a==r2.numerator and b*b==r2.denominator:
        return center+sign*F(a,b)
    return Root(center,sign,r2)


def _compare(x,r):
    if isinstance(x,Root):
        return x.compare(r)
    return (x>r)-(x<r)


def contains(span,x):
    return span is not None and _compare(span[0],x)<=0<=_compare(span[1],x)


def _nonnegative(bounds,c0,c1,c2):
    """Intersect a rational input interval with c0+c1*K+c2*K^2 >= 0."""
    lo,hi=bounds
    if not c2:
        if not c1:
            return bounds if c0>=0 else None
        if c1>0:
            lo=max(lo,-c0/c1)
        else:
            hi=min(hi,-c0/c1)
        return (lo,hi) if lo<=hi else None
    assert c2<0
    center=-c1/(2*c2)
    r2=center**2-c0/c2
    if r2<0:
        return None
    p,q=_root(center,-1,r2),_root(center,1,r2)
    if _compare(p,hi)>0 or _compare(q,lo)<0:
        return None
    return (lo if _compare(p,lo)<=0 else p,hi if _compare(q,hi)>=0 else q)


def _psd(bounds,H,d0,d1=F(0)):
    """Affine matrix H + K*[[d0,d1,0,...],[d1,0,...],...].

    Eliminate only constant diagonal entries of the tail. A zero pivot
    requires an exact zero row, possibly imposing a single value of K.
    """
    if bounds is None:
        return None
    n=len(H)
    A=[list(map(F,r[1:])) for r in H[1:]]
    v=[(F(t),d1 if i==0 else F(0)) for i,t in enumerate(H[0][1:])]
    c0,c1,c2=F(H[0][0]),d0,F(0)
    for j in range(n-1):
        a=A[j][j]
        x,y=v[j]
        if a<0:
            return None
        if not a:
            if any(A[j][j+1:]):
                return None
            if y:
                k=-x/y
                if not contains(bounds,k):
                    return None
                bounds=(k,k)
            elif x:
                return None
            continue
        c0-=x*x/a
        c1-=2*x*y/a
        c2-=y*y/a
        for k in range(j+1,n-1):
            t=A[k][j]/a
            v[k]=(v[k][0]-t*x,v[k][1]-t*y)
            for l in range(j+1,n-1):
                A[k][l]-=t*A[j][l]
    return _nonnegative(bounds,c0,c1,c2)


def _hankel(v,n):
    return [[v[i+j] for j in range(n)] for i in range(n)]


def interval(M,sheet,b,*,a=None,L=None):
    """Exact static interval for scalar data (M, [(u,A,B),...]), or None.

    Supply exactly one of a>0 for (S3), L>=0 for (S5). The returned
    endpoints are fractions or exact Root objects. If both constraints
    are required use the full joint moment problem, not interval overlap.
    """
    b,M=F(b),F(M)
    if b<=0 or M<0 or (a is None)==(L is None):
        raise ValueError('Require b>0, M>=0 and exactly one of a,L.')
    n=len(sheet)
    q,C=moments(M,sheet)
    bounds=_psd((F(0),M),_hankel(C,n+1),-1/q[0])
    if a is not None:
        a=F(a)
        if not 0<a<b:
            raise ValueError('Require 0<a<b.')
        v=[(a+b)*C[i+1]-C[i+2]-a*b*C[i] for i in range(2*n-1)]
        return _psd(bounds,_hankel(v,n),a*b/q[0])
    if F(L)<0:
        raise ValueError('Negative inverse moment bound.')
    # Maximize R0, which only increases one diagonal. q[1]=0, so its
    # permitted maximum does not depend on K.
    R0=(F(L)-sum(q[j]*C[j-1] for j in range(1,2*n+1)))/q[0]
    v=[b*r-t for r,t in zip([R0]+C,C)]
    return _psd(bounds,_hankel(v,n+1),1/q[0],-b/q[0])

def width_gap(M,us,a,b):
    """Closed formula S6. Stabilize the small-frequency factors."""
    _validate(us)
    if not 0<a<b or M<0:
        raise ValueError('Require 0<a<b and M>=0.')
    h=a/b
    def factor(u):
        v=hypot(a,u)/hypot(b,u)
        R=sqrt(2*h*(1+v)/((1+h)*(v+h)))
        return (((1-h)*(u/hypot(u,b)))/((v+h)*(1+R)))**2
    eta=prod(factor(u) for u in us)
    return M*4*eta/(1+eta)**2


def width_inverse(M,us,b,L,zero=True):
    """S2 for a soft candidate; S11 if both platforms can be positive."""
    _validate(us)
    if M<=0 or b<=0 or L<0:
        raise ValueError('Require M,b>0 and L>=0.')
    T=sum(sqrt(2+2*hypot(1,b/u)) for u in us)
    y=b*L/M-1
    if not zero and y<=T:
        return b*L/(1+T)**2
    if y<0:
        raise ValueError('A zero-platform candidate is impossible.')
    return M*y/(y+T*T)


def main():
    print('Frequencies / worst gap / worst excess over a zero plateau')
    for us in [[1],[.1],[.01],[.001],[1,2,4],[.01,.02,.04]]:
        print(us,'%.5f %.5f'%(width_gap(1,us,.01,1),width_inverse(1,us,1,100)))
    M,sheet=samples([(0,'1/4'),('1/3','1/2'),(1,'1/4')],['1/2'])
    print('Example M, (u,A,B)',M,sheet)
    for rule in [dict(a='1/4'),dict(L=2)]:
        k=interval(M,sheet,1,**rule)
        print(rule, k,tuple(map(float,k)) if k else None)


if __name__=='__main__':
    main()
