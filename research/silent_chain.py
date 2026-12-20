"""Outward integer intervals for a family of six-Se chain mechanisms.

There is no floating-point root search in the certificate. A real parameter
u=-cos(bond angle) ranges over the entire closed interval [0,1/2].
The unit of the stored integers is 2**-48. Only final printing uses floats.
"""
from math import isqrt
from dataclasses import dataclass

S = 1 << 48

def ceil_div(a,b):
    return -((-a)//b)

class Split(Exception):
    """Further subdivide an interval, without accepting it."""

@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __post_init__(self):
        if not isinstance(self.lo,int) or not isinstance(self.hi,int) or self.lo>self.hi:
            raise ValueError('invalid endpoints')

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self,v):
        v = iv(v)
        return I(self.lo+v.lo,self.hi+v.hi)
    __radd__ = __add__

    def __sub__(self,v):
        return self + (-iv(v))

    def __rsub__(self,v):
        return -self + v

    def __mul__(self,v):
        v = iv(v)
        products = (self.lo*v.lo,self.lo*v.hi,self.hi*v.lo,self.hi*v.hi)
        return I(min(products)//S,ceil_div(max(products),S))
    __rmul__ = __mul__

    def __truediv__(self,v):
        v = iv(v)
        if v.lo<=0<=v.hi:
            raise Split()
        ends = [(x*S,y) for x in (self.lo,self.hi) for y in (v.lo,v.hi)]
        return I(min(x//y for x,y in ends),max(ceil_div(x,y) for x,y in ends))

    def __rtruediv__(self,v):
        return iv(v)/self

    def sqrt(self):
        if self.lo<0:
            raise Split()
        return I(isqrt(self.lo*S),isqrt(self.hi*S-1)+1 if self.hi else 0)

    def away(self):
        return max(0,self.lo,-self.hi)

    def contains(self,x):
        return self.lo<=x*S<=self.hi


def iv(v):
    if isinstance(v,I): return v
    if not isinstance(v,int): raise TypeError
    return I(v*S,v*S)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))

def mul(t,x):
    return tuple(t*b for b in x)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])

def flip(x):
    return (-x[0],x[1],x[2])


def chain(u):
    a = (4*(1-2*u*u)/(5+4*u-u*u)).sqrt()
    b = (1-u*u-a*a).sqrt()
    d = (1-a*a/4).sqrt()
    t = a*(1+2*u)/(2*(b+d))
    s = d*(1+2*u)/(b+d)
    v2,v3 = (s,t,-a),(iv(1),-t,a)
    o = (iv(0),)*3
    V = [o,o,v2,v3,flip(v3),flip(v2),o,o]
    h,g,z = (-a/2,d,iv(0)),(a,b,u),(iv(0),iv(0),iv(1))
    f = diff(mul(u,h),mul(((1-u*u)/dot(v2,v2)).sqrt(),cross(h,v2)))
    D = [f,h,g,z,flip(g),flip(h),flip(f)]
    X = [o]
    for e in D:
        X.append(add(X[-1],e))
    return X,V,D


def linearization(X,V):
    rows=[]
    for gap in (1,2):
        for i in range(8-gap):
            j=i+gap
            if (i,j) in [(0,1),(6,7)]: continue
            e=diff(X[j],X[i])
            v=diff(V[j],V[i])
            row=[iv(0)]*12
            if 2<=i<=5: row[3*i-6:3*i-3]=mul(-1,e)
            if 2<=j<=5: row[3*j-6:3*j-3]=e
            rows.append(row+[-dot(v,v)])
    rows.append(list(sum(V[2:6],()))+[iv(0)])
    return rows


def solve(M):
    A=[list(row) for row in M]
    n=len(A)
    for j in range(n):
        i=max(range(j,n),key=lambda i:A[i][j].away())
        A[j],A[i]=A[i],A[j]
        p=A[j][j]
        if not p.away(): raise Split()
        for i in range(j+1,n):
            if A[i][j]==iv(0):continue
            q=A[i][j]/p
            for k in range(j+1,n+1):
                A[i][k]=A[i][k]-q*A[j][k]
    x=[iv(0)]*n
    for j in reversed(range(n)):
        x[j]=(A[j][n]-dot(A[j][j+1:n],x[j+1:]))/A[j][j]
    return x


def acceleration_sum(u,V,D):
    # Even under chain reversal and half-turn.  a2=P+t0*V[2],
    # a3=(X,Y,2), a4=(X,-Y,-2), a5=(x,-y,-z).
    v=V[2]
    h,g=D[1:3]
    a,b,_=g
    d=h[1]
    s=v[0]
    l=dot(v,v)
    m=dot(V[3],V[3])
    delta=diff(v,V[3])
    p=diff(mul(-l,h),mul(u*(l/(1-u*u)).sqrt(),cross(h,v)))
    # Equations for nearest 2,3; second 1,3 and 2,4.
    # 2 b Y = 4s - 2 - 4u - z
    Y0=(4*s-2-4*u-p[2])/(2*b)
    X0=-2*(m+(b+d)*Y0+2*u)/a
    # Substitute q=0 into the 2,3 equation; slope is
    # -a*((b+d)/b+s/2)
    off=dot(g,diff((X0,Y0,iv(2)),p))+dot(delta,delta)
    q=off/(a*((b+d)/b+s/2))
    return 2*(p[0]+X0+q*(s-(b+d)/b))

def certify_piece(u):
    X,V,D=chain(u)
    # Only compare distances three or more bonds apart. Pairs two
    # bonds apart have squared distance exactly 2+2*u.
    sep=min(dot(diff(X[i],X[j]),diff(X[i],X[j])).lo
            for i in range(8) for j in range(i+3,8))
    if sep*5<=8*S:raise Split()
    vx=acceleration_sum(u,V,D)
    if vx.hi>=-6*S:raise Split()
    return sep,vx.hi

def certificate(depth=18):
    bounds=[]
    todo=[(0,S//2,0)]
    while todo:
        a,b,d=todo.pop()
        try:
            sep,ax=certify_piece(I(a,b))
        except Split:
            if d>=depth: raise ValueError(('not certified',a,b,d))
            m=(a+b)//2
            todo.extend([(m,b,d+1),(a,m,d+1)])
        else:
            bounds.append((a,b,d,sep,ax))
    if not (bounds[0][0]==0 and bounds[-1][1]==S//2 and
            all(x[1]==y[0] for x,y in zip(bounds,bounds[1:]))):
        raise ValueError('coverage')
    return bounds

if __name__=='__main__':
    rows=certificate()
    print('verified subintervals',len(rows),'maximal depth',max(x[2] for x in rows))
    print('scaled bounds with denominator',S)
    print('minimum distance squared >=',min(x[3] for x in rows))
    print('maximum x acceleration sum <=',max(x[4] for x in rows))
