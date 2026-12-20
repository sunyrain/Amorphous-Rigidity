"""Uniform perturbation certificates for seven infinite layered networks.

The default verifier uses only Python integers and the standard library.
With --generate DIR, NumPy and SciPy propose new trial Laurent matrices
and lag weights. These candidates receive the same integer verification.
See LAYER_RADIUS.md for the operator argument.
"""
import argparse
import gzip
import json
from math import isqrt
from pathlib import Path

if __package__:
    from . import layer_symbol as ls
else:
    import layer_symbol as ls

lr = ls.lr
pg,c = ls.pg,ls.c
U = pg.U
HERE = Path(__file__).resolve().parent/"data"/"layer_radius"
# Only hard cells discard extra equations for a lower bound. Indices refer
# to lr.rows(code) before any row reorientation, starting at zero.
OMIT = {"000000":(), "111000":(), "000100":(14,132,486),
        "222000":(13,371,480), "000011":(14,83,96,132,370,461,480)}
# Radius in microangstroms. Multiplier bound in hundredths per angstrom.
TARGET = {"000000":(100000,900), "111000":(16800,5920),
          "000100":(100000,550), "222000":(100000,420), "000011":(100000,220)}
PAIR_TARGET = {"000000":(9800,10150), "000100":(10500,9500)}
PAIR_WITNESS = (2126,-4141,9805)
WITNESS = (12118,-5924,10685)
BITS = 672
S = 1 << BITS
R = 10**25                 # transfer data denominator
P = 10**20                 # left multiplier denominator
Z = 10**11                 # trial Laurent polynomial denominator
DEN = R*P*Z
ZERO = (0,0)


def setup(code,source=pg.COORDS):
    """Square static matrix M, crossing injection, shifted and jump rows."""
    soft,n,mat = ls.pencil(code,source)
    edges = lr.rows(code,source)
    pins = set(lr.pins(code,source))
    dofs = [j for j in range(3,3*c.N) if j not in pins]
    if not soft:
        dofs += list(range(3))
    order = c.order(edges)
    indices = sorted(dofs,key=lambda u:3*c.N+u if u<3 else order[u//3]+u%3)
    cols = {k:j for j,k in enumerate(indices)}
    coords = pg.coordinates(code,source)
    M,cross,D,H0,H1 = [],[],[],[],[]
    assert len(mat)==len(edges) and soft==(not OMIT[code])
    for t,((i,j,g),(row,diff)) in enumerate(zip(edges,mat)):
        if t in OMIT[code]:
            continue
        if g[0]<0:
            i,j,g = j,i,c.neg(g)
        vec = pg.distance_vector(*coords,i,j,g)
        left,right = [],[]
        for k in range(3):
            x,y = {},{}
            if i and 3*i+k in cols:
                x[cols[3*i+k]] = -1
            if j and 3*j+k in cols:
                y[cols[3*j+k]] = 1
            if not soft and g[0]:
                x[cols[k]] = 1
            left.append(x)
            right.append(y)
        assert g[0] in (0,1)
        assert {j:s*vec[k] for rs in (left,right) for k,r in enumerate(rs)
                for j,s in r.items() if s*vec[k]}==row
        if g[0]:
            # Include crossings with an empty diff, e.g. target Ge 0.
            assert {j:s*vec[k] for k,r in enumerate(right)
                    for j,s in r.items() if s*vec[k]}==diff
            cross.append(len(M))
            D.append(diff)
            H0.append(left)
            H1.append(right)
        else:
            assert not diff
        M.append(row)
    assert len(M)==len(cols)==n
    return M,cross,D,H0,H1


def ratio(a,b):
    """Outward interval for a/b, encoding [x-r,x+r]/S."""
    x,r = a
    y,s = b
    m = abs(y)-s
    assert m>0
    q = x*S//y
    return q,(abs(x*S-q*y)+r*S+abs(q)*s+m-1)//m


def submul(a,b,z):
    """Outward interval for a-b*z in the same encoding."""
    t,u = a
    x,r = b
    y,s = z
    p = x*y
    q = p>>BITS
    rem = p & (S-1)
    return t-q,u+((rem+abs(x)*s+r*(abs(y)+s)+S-1)>>BITS)


def solve(M,cross):
    """Enclose B=(M/U)^{-1} times the injection of the crossing rows."""
    n = len(M)
    rows = [{j:(x*S,0) for j,x in d.items()} for d in M]
    active = [set() for _ in range(n)]
    for i,row in enumerate(rows):
        for k in row:
            active[k].add(i)
    for j,i in enumerate(cross):
        rows[i][n+j] = (U*S,0)
    stack = []
    for k in range(n):
        group = active[k]
        high = max(abs(rows[i][k][0]) for i in group)
        p = min((i for i in group if abs(rows[i][k][0])*10>=high),
                key=lambda i:(len(rows[i]),i))
        row = rows[p]
        diag = row.pop(k)
        assert abs(diag[0])>diag[1]
        coeff = {j:ratio(x,diag) for j,x in row.items()}
        stack.append(coeff)
        group.remove(p)
        for j in row:
            if j<n:
                active[j].remove(p)
        for i in group:
            r = rows[i]
            a = r.pop(k)
            for j,y in coeff.items():
                prev = r.get(j,ZERO)
                val = submul(prev,a,y)
                if val!=ZERO:
                    r[j] = val
                    if prev==ZERO and j<n:
                        active[j].add(i)
                elif prev!=ZERO:
                    del r[j]
                    if j<n:
                        active[j].remove(i)
    B = [None]*n
    for i in reversed(range(n)):
        row = stack[i]
        rhs = {j-n:x for j,x in row.items() if j>=n}
        for j,x in row.items():
            if j<n:
                for k,y in B[j].items():
                    rhs[k] = submul(rhs.get(k,ZERO),x,y)
        B[i] = rhs
    return B


def matrices(code,source=pg.COORDS):
    """Integer centres for T, J, K, with entrywise error <=2/R."""
    M,cross,D,H0,H1 = setup(code,source)
    B = solve(M,cross)

    def compress(C,den):
        out = []
        for row in C:
            v = []
            for j in range(len(cross)):
                a = r = 0
                for k,x in row.items():
                    val,err = B[k].get(j,ZERO)
                    a += x*val
                    r += abs(x)*err
                assert r*R<=den*S
                v.append(a*R//(den*S))
            out.append(v)
        return out

    T = compress(D,U)
    J = [compress([d[k] for d in H0],1) for k in range(3)]
    K = [compress([d[k] for d in H1],1) for k in range(3)]
    return T,J,K


def witness_sign(J,K,h=WITNESS):
    """Sign at z=1 after one constant increment h in microangstroms."""
    n = len(J[0])
    radius = 4*sum(map(abs,h))*S
    A = [[((U*R*(i==j)+sum(x*(J[k][i][j]+K[k][i][j])
                             for k,x in enumerate(h)))*S,radius)
          for j in range(n)] for i in range(n)]
    sign = 1
    for k in range(n):
        p = max(range(k,n),key=lambda i:abs(A[i][k][0])-A[i][k][1])
        if p!=k:
            A[p],A[k] = A[k],A[p]
            sign = -sign
        a,s = A[k][k]
        assert abs(a)>s
        if a<0:
            sign = -sign
        d = [ratio(x,A[k][k]) for x in A[k][k+1:]]
        for i in range(k+1,n):
            for j,x in enumerate(d,k+1):
                A[i][j] = submul(A[i][j],A[i][k],x)
    return sign


def multiply(A,B):
    cols = list(zip(*B))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in A]


def pair(A,B):
    return [[a+b for a,b in zip(row,col)] for row,col in zip(A,B)]


def frobenius(A):
    return 1+isqrt(sum(a*a for row in A for a in row))


def positive_definite(H):
    """Check all leading principal minors by symmetric Bareiss elimination."""
    A = [row[:] for row in H]
    n = len(A)
    prev = 1
    for k in range(n):
        pivot = A[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,n):
            for j in range(i,n):
                v,r = divmod(pivot*A[i][j]-A[k][i]*A[k][j],prev)
                assert not r
                A[i][j] = v
        prev = pivot
    return True


def validate(trial,transfer,radius,gamma):
    """Prove one contraction bound using only integers."""
    T,J,K = transfer
    n = len(T)
    left = trial["left"]
    poly = trial["poly"]
    weights = trial["weights"]
    origin = trial["origin"]
    assert type(origin) is int and 0<=origin<len(poly)
    assert len(weights)==len(poly)+1 and all(type(w) is int and w>0 for w in weights)
    for A in [left]+poly:
        assert len(A)==n and all(len(row)==n for row in A)
        assert all(type(v) is int for row in A for v in row)
    zero = [[0]*n for _ in range(n)]
    A1 = multiply(left,T)
    A0 = [[R*a-b for a,b in zip(r,s)] for r,s in zip(left,A1)]
    C0 = [multiply(left,x) for x in J]
    C1 = [multiply(left,x) for x in K]
    # Per-entry enclosure of transfer errors. Both bounds have denominator DEN.
    halo = 4*n*frobenius(left)*sum(map(frobenius,poly))
    nominal = halo
    scale = 10**12
    diagonal = gamma*gamma*(scale//10000)-n*len(weights)
    lower = [[diagonal*(i==j) for j in range(n)] for i in range(n)]
    total = scale*sum(weights)
    for k,(prev,cur,w) in enumerate(zip([zero]+poly,poly+[zero],weights)):
        N = pair(multiply(A0,cur),multiply(A1,prev))
        if k==origin:
            for i in range(n):
                N[i][i] -= DEN
        nominal += frobenius(N)
        W = []
        for A,B in zip(C0,C1):
            W.extend(pair(multiply(A,cur),multiply(B,prev)))
        cols = list(zip(*W))
        den = w*DEN**2
        for i,row in enumerate(cols):
            for j in range(i,n):
                g = sum(x*y for x,y in zip(row,cols[j]))
                lower[i][j] -= (total*g)//den
    assert positive_definite(lower)
    # q = nominal/DEN + radius/U * (gamma/100 + 2 halo/DEN).
    numerator = 100*U*nominal+radius*(gamma*DEN+200*halo)
    denominator = 100*U*DEN
    assert numerator<denominator, (numerator,denominator)
    return dict(crossing=n,first=-origin,last=len(poly)-1-origin,
                radius_microangstrom=radius,gamma_centi=gamma,
                residual_ppb=(10**9*nominal+DEN-1)//DEN,
                q_ppb=(10**9*numerator+denominator-1)//denominator)


EXTRA = 15000  # each long-chain Se may move by 0.015 angstrom independently


def bridge_test(M,cols,edges,ge,radius,extra=EXTRA):
    """A certified right inverse on all internal columns of a long chain."""
    n,d = len(M),len(cols)
    G = []
    for row in M:
        G.append({j:dot for j,v in enumerate(M)
                  if (dot:=sum(x*v.get(k,0) for k,x in row.items()))})
    inverse = solve(G,list(range(n)))
    # B=U*M^T (M M^T)^{-1}. Entries of C/R are within 2/R of B.
    C = [[0]*n for _ in range(d)]
    for k in range(d):
        for j in range(n):
            center = err = 0
            for i,row in enumerate(M):
                x = row.get(k,0)
                z,r = inverse[i].get(j,ZERO)
                center += x*z
                err += abs(x)*r
            assert err*R<=S
            C[k][j] = center*R//S
    C.append([0]*n)
    bound = []
    for u,v in edges:
        gap = abs(u[1][0]-v[1][0])
        drift = radius*gap+extra*((u[0] not in ge)+(v[0] not in ge))
        sq = [0]*n
        for k in range(3):
            a = C[cols.get((u,k),d)]
            b = C[cols.get((v,k),d)]
            sq = [s+(x-y)**2 for s,x,y in zip(sq,a,b)]
        bound.append([drift*(isqrt(s)+8) for s in sq])
    weights = [10**16]*n
    for _ in range(128):
        products = [sum(x*y for x,y in zip(row,weights)) for row in bound]
        weights = [10**16+p//(U*R) for p in products]
    products = [sum(x*y for x,y in zip(row,weights)) for row in bound]
    assert all(p<U*R*w for p,w in zip(products,weights))
    return max((p*10**6+U*R*w-1)//(U*R*w) for p,w in zip(products,weights))


def local_check(code,source=pg.COORDS):
    """Ge stars, all Se chains of length at least five and nominal load rank."""
    from itertools import combinations

    def determinant(x,y,z):
        return sum(x[i]*(y[(i+1)%3]*z[(i-1)%3]-z[(i+1)%3]*y[(i-1)%3])
                   for i in range(3))

    pair = source==pg.PAIR
    radius = (PAIR_TARGET if pair else TARGET)[code][0]
    assert radius+2*EXTRA<=130000
    ge,bonds = c.atom_graph(*pg.getrules(code))
    adj = c.adjacency(ge,bonds)
    coords = pg.coordinates(code,source)
    periodic,_ = pg.check(code,source)
    assert coords[0]==22448700
    assert max(p[0] for p in coords[1])-min(p[0] for p in coords[1])<=28863830
    assert periodic[6]==(6 if OMIT[code] else 0)
    for i,arms in enumerate(adj):
        d = [pg.distance_vector(*coords,i,j,g) for j,g in arms]
        if i in ge:
            assert max(abs(determinant(*z)) for z in combinations(d,3))>(9 if pair else 10)*U**3
        for x,y in combinations(d,2):
            assert pg.dot(x,x)*pg.dot(y,y)-pg.dot(x,y)**2>(15 if pair else 16)*U**4
    bounds = []
    for seq in lr.chains(ge,adj):
        length = len(seq)-2
        if length<5:
            continue
        inside = seq[2:length]
        cols = lr.columns(inside)
        edges = [(seq[i],seq[i+1]) for i in range(1,length)]
        edges += [(seq[i-1],seq[i+1]) for i in range(1,length+1)]
        M = [lr.matrix_row(coords,a,b,cols) for a,b in edges]
        bounds.append(bridge_test(M,cols,edges,ge,radius))
    return len(bounds),max(bounds)


def verify(code,archive=HERE,generate=False,source=pg.COORDS):
    if not __debug__:
        raise RuntimeError("Certificate checks need Python assertions enabled")
    pair = source==pg.PAIR
    transfer = matrices(code,source)
    prefix = "refined_" if pair else ""
    path = Path(archive)/(prefix+code+".json.gz")
    if generate:
        trial = propose(code,transfer,source)
    else:
        trial = json.loads(gzip.decompress(path.read_bytes()))
    result = validate(trial,transfer,*(PAIR_TARGET if pair else TARGET)[code])
    chains,local = local_check(code,source)
    result.update(chains=chains,local_ppm=local)
    if code=="111000":
        assert sum(x*x for x in WITNESS)<17208**2
        assert witness_sign(*transfer[1:])==-1
    if pair:
        assert sum(x*x for x in PAIR_WITNESS)<10854**2
        assert witness_sign(*transfer[1:],PAIR_WITNESS)==-1
    if generate:
        path.parent.mkdir(parents=True,exist_ok=True)
        payload = json.dumps(trial,separators=(",",":")).encode()
        path.write_bytes(gzip.compress(payload,compresslevel=6,mtime=0))
    return result


def propose(code,transfer,source=pg.COORDS):
    """Optional numerical search. Returned integers must pass validate()."""
    import numpy as np

    T,J,K = [np.array(v,float)/float(R) for v in transfer]
    n = len(T)
    params = {"000000":(10,3,1.2,1e-10), "111000":(13,3,1.2,1e-12),
              "000100":(10,3,1.4,1e-7), "222000":(4,11,1.2,1e-8),
              "000011":(4,6,1.2,1e-8)}
    if source==pg.PAIR:
        params = {"000000":(12,26,1.,1e-12), "000100":(8,25,1.,1e-12)}
    p,q,exponent,mu = params[code]
    z = np.exp(-2j*np.pi*np.arange(64)/64)
    Q = np.linalg.inv(np.eye(n)[None]+(z[:,None,None]-1)*T[None])
    Y = np.fft.ifft(Q,axis=0).real
    Y = np.concatenate([Y[-p:],Y[:q+1],Y[:1]*0])
    W = J[None]@Y[:,None]+K[None]@np.roll(Y,1,axis=0)[:,None]

    def rebalance(W,weights,reg,steps):
        V = np.eye(n)
        A = np.ascontiguousarray(W)
        for _ in range(steps):
            grams = (A.transpose(0,1,3,2)@V@A).sum(axis=1)
            if weights is None:
                root = np.sqrt(np.maximum(np.trace(grams,axis1=1,axis2=2),0))+1e-6
                d = root**exponent
            else:
                d = weights
            M = (grams/d[:,None,None]).sum(axis=0)
            V = (M+M.T)/(2*np.linalg.norm(M))+reg*np.eye(n)
        return np.linalg.cholesky(V).T

    def optimize(grams,a):
        from scipy.optimize import minimize

        def cost(z):
            y = np.exp(z)
            x = y/y.sum()
            matrices = grams/x[:,None,None]
            vals,vec = np.linalg.eigh(matrices.sum(axis=0))
            v = vec[:,-1]
            g = x*vals[-1]-np.einsum('i,nij,j->n',v,matrices,v)
            return np.log(vals[-1]),g/vals[-1]

        out = minimize(cost,np.log(a/a.sum()),method="BFGS",jac=True,
                       options=dict(gtol=1e-9,maxiter=60))
        b = np.exp(out.x)
        return b/b.sum()

    E = rebalance(W,None,mu,26)
    weights = None
    for step in range(3):
        trial = Y@np.linalg.inv(E)
        W = (E@J)[None]@trial[:,None]+(E@K)[None]@np.roll(trial,1,axis=0)[:,None]
        W = np.ascontiguousarray(W)
        grams = (W.transpose(0,1,3,2)@W).sum(axis=1)
        if weights is None:
            weights = np.sqrt(np.linalg.eigvalsh(grams)[:,-1]+1e-16)
        if code!="111000" and source!=pg.PAIR:
            break
        weights = optimize(grams,weights)
        if step<2:
            E = rebalance(W,weights,.02,8)@E
            E /= np.linalg.norm(E)

    def scale(A,factor):
        return [[round(float(x)*factor) for x in row] for row in A]

    return dict(left=scale(E,P),poly=[scale(v,Z) for v in trial[:-1]],
                origin=p,weights=[max(1,round(float(x)*10**12))
                                  for x in weights/weights.sum()])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate",type=Path,help="write freshly verified trials here")
    parser.add_argument("--codes",nargs="+",choices=tuple(TARGET))
    parser.add_argument("--refined",action="store_true",help="use the refined pair")
    opt = parser.parse_args()
    source = pg.PAIR if opt.refined else pg.COORDS
    for code in opt.codes or (pg.DUO if opt.refined else tuple(TARGET)):
        record = verify(code,opt.generate or HERE,opt.generate is not None,source)
        print(code,json.dumps(record,sort_keys=True),flush=True)


if __name__=="__main__":
    main()
