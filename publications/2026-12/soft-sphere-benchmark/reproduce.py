"""Recompute the summary with the standard library, or add --raw observables.npz."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
SIZES = (8, 12, 16, 20, 24, 32)
GRID = [1 << i for i in range(9)]
T = 0.12

def check(ok, message):
    if not ok:
        raise ValueError(message)

def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))

def tables():
    A, D = {}, {}
    for r in read("starts.csv"):
        L, i = int(r["L"]), int(r["index"])
        check((L,i) not in A, "duplicate start")
        check(r["group"] == ("ordered" if i%2 else "jitter"), "preparation group")
        for k in ("peak_num","peak_mark","scaled_num","scaled_mark","B_x","B_y"):
            r[k] = float(r[k])
            check(math.isfinite(r[k]), "non-finite start field")
        for k in ("num","mark"):
            check(0 <= r["peak_"+k] <= 1, "peak range")
            check(r["scaled_"+k] + 1e-12 >= L**3*r["peak_"+k]**2/math.log(L**3), "Jensen")
        A[L,i] = r
    check(set(A) == {(L,i) for L in SIZES for i in range(32 if L==32 else 48)}, "start keys")
    for r in read("lags.csv"):
        L,i,d,j = int(r["L"]),int(r["index"]),r["direction"],int(r["j"])
        k = (L,i,d,j)
        check(k not in D and d in ("x","y") and j in GRID, "lag key")
        check(A[L,i]["group"]==r["group"] and float(r["t"])==j*L**2/8, "lag metadata")
        G,C = float(r["G"]),float(r["C"])
        check(math.isfinite(G) and math.isfinite(C) and G<=A[L,i]["B_"+d]+1e-12, "lag values")
        D[k] = G,C
    check(len(D)==len(A)*18, "lag coverage")
    return A,D

def raw_check(path, A, D):
    import numpy as np
    with np.load(path, allow_pickle=False) as src:
        keys,z,m = src["keys"],src["uniform"],src["peaks"]
    np.testing.assert_array_equal(keys, sorted(A))
    check(z.shape==(272,2,513,12) and m.shape==(272,5,2,4), "archive dimensions")
    check(np.isfinite(z).all() and np.isfinite(m).all(), "non-finite observations")
    np.testing.assert_array_equal(z[:,0,0],z[:,1,0])
    np.testing.assert_array_equal(m[...,1:],np.rint(m[...,1:]))
    w = np.linalg.norm(m[...,1:],axis=-1)*2*np.pi/keys[:,0,None,None]
    check((w>=1).all() and (w<=12).all(), "Fourier band")
    check((m[...,0]>=0).all() and (m[...,0]<=1).all(), "amplitude range")
    actual,ref = [],[]
    for h,(L,i) in enumerate(sorted(A)):
        n = L**3
        for k,(d,mark) in enumerate([("x","num"),("y","mark")]):
            v = m[h,:,k,0]
            s = z[h,:,:,3*k:3*k+3]
            B = z[h,:,:,6+3*k:9+3*k].mean()
            actual.extend([v.mean(),np.dot(v,v)*n/(5*math.log(n)),B])
            ref.extend([A[L,i]["peak_"+mark],A[L,i]["scaled_"+mark],A[L,i]["B_"+d]])
            for j in GRID:
                # Index axis 1 only. No stress difference crosses branches.
                left,right = s[:,:-j],s[:,j:]
                C = (left*right).mean()/(n*T)
                G = B - ((right-left)**2).mean()/(2*n*T)
                actual.extend([G,C])
                ref.extend(D[L,i,d,j])
    np.testing.assert_allclose(actual,ref,rtol=0,atol=2e-12)
    print(f"Checked {len(actual)} fields against frame observables. Max |error| = "
          f"{np.max(np.abs(np.array(actual)-ref)):.3g}")

def stat(values):
    x = list(values)
    return f"{mean(x):.6f} ({stdev(x)/math.sqrt(len(x)):.6f})"

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw",type=Path,help="optional NPZ from the dataset record, requires NumPy")
    ap.add_argument("--all",action="store_true",help="include every size, group and lag")
    args=ap.parse_args()
    A,D=tables()
    print(f"{len(A)} starts, {len(D)} lag rows. All parentheses give one start-level SE.")
    if args.raw:
        raw_check(args.raw,A,D)
    print("L  n_starts  peak_num (SE)  scaled_num (SE)  peak_mark (SE)  scaled_mark (SE)")
    for L in SIZES:
        rows=[v for (l,i),v in A.items() if l==L]
        print(L,len(rows),*(stat(v[k] for v in rows) for k in
                            ("peak_num","scaled_num","peak_mark","scaled_mark")))
    print("L  group  t  G_x (SE)  G_y (SE)")
    for L in SIZES:
        for group in (["pooled","jitter","ordered"] if args.all else ["pooled"]):
            idx=[i for (l,i),v in A.items() if l==L and group in ("pooled",v["group"])]
            for j in GRID:
                t=j*L*L//8
                if args.all or t==512 or (L==32 and j>=128):
                    print(L,group,t,*(stat(D[L,i,d,j][0] for i in idx) for d in "xy"))
            if L==32:
                print("Paired decrease, t=16384 to 32768,",group,
                      *(stat(D[L,i,d,128][0]-D[L,i,d,256][0] for i in idx) for d in "xy"))

if __name__=="__main__":
    main()
