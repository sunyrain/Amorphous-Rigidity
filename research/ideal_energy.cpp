// Cholesky existence witness for ideal_energy.py. Dyadic scale 2^118.
// Floating point proposes quotient and root. The accepted factor is
// checked in integer arithmetic at every pivot and off-diagonal entry.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#ifdef NDEBUG
#error Assertions are required
#endif
using I=__int128;
constexpr int N=8839,Q=118;
constexpr I S=I(1)<<Q;
static_assert(sizeof(I)==16 && (-1>>1)==-1,"requires arithmetic signed shift");
I mag(I x) {return x<0?-x:x;}

// Exact floor(a*b/S), without forming a 256-bit product.
inline I mul(I a,I b) {
    constexpr I mask=(I(1)<<59)-1;
    I h=a>>59,k=b>>59;
    int64_t u=int64_t(a&mask), v=int64_t(b&mask);
    return h*k+((h*v+k*u+((I(u)*v)>>59))>>59);
}

inline I propose(double x) {
    assert(std::isfinite(x) && std::abs(x)<8.0*double(S));
    return I(x);
}

extern "C" int64_t verify(const int *ptr,const int *col,const void *coeff,const int *perm,
                          int exponent,int M, int *p,int *ix,double *val,int cap) {
    assert(M>=9600 && M<=9606 && cap>0);
    int position=0;
    if(p)p[0]=0;
    assert(exponent>=40 && exponent<=86);
    I shift=S>>exponent;
    std::vector<I> x(ptr[M]);
    std::memcpy(x.data(),coeff,x.size()*sizeof(I));
    std::vector<I> lower(size_t(N)*(N+1)/2);
    std::vector<I*> H(N);
    std::vector<int> used(N),count(N),idx;
    for(int i=0;i<N;i++){
        assert(perm[i]>=0 && perm[i]<N && ++used[perm[i]]==1);
        H[i]=lower.data()+i*(i+1)/2;
    }
    for(int t=0;t<M;t++){
        assert(ptr[t+1]-ptr[t]<=9);
        for(int j=ptr[t];j<ptr[t+1];j++){
            int a=perm[col[j]];
            assert(++count[a]<=20 && mag(x[j])<=2*S);
            for(int k=ptr[t];k<=j;k++){
                int b=perm[col[k]];
                assert(j==k || a!=b);
                H[std::max(a,b)][std::min(a,b)]+=mul(x[j],x[k]);
            }
        }
    }
    for(int i=0;i<N;i++){
        H[i][i]-=shift;
        assert(H[i][i]<=16*S);
        if(H[i][i]<=0)return -i-1;
    }
    int64_t nnz=0;
    std::vector<I> z(N);
    for(int k=0;k<N;k++){
        I pivot=H[k][k];
        I d=propose(std::sqrt(double(pivot)*double(S)));
        for(int r=0;r<3;r++){
            assert(d>0 && d<=5*S);
            d+=propose(double(pivot-mul(d,d))*(.5*double(S)/double(d)));
        }
        assert(d>0 && d<=5*S && mag(pivot-mul(d,d))<=12);
        double step=double(S)/double(d);
        idx.clear();
        for(int i=k+1;i<N;i++){
            I t=H[i][k];
            if(!t)continue;
            I q=propose(double(t)*step);
            for(int r=0;r<3;r++){
                assert(mag(q)<=5*S);
                q+=propose(double(t-mul(q,d))*step);
            }
            assert(mag(q)<=5*S && mag(t-mul(q,d))<=12);
            if(q){idx.push_back(i);z[i]=q;}
        }
        nnz+=idx.size();
        if(p){
            assert(position+1+idx.size()<=size_t(cap));
            ix[position]=k;
            val[position++]=double(d)/double(S);
            for(int i:idx){
                ix[position]=i;
                val[position++]=double(z[i])/double(S);
            }
            p[k+1]=position;
        }
        for(int a=0;a<int(idx.size());a++){
            int i=idx[a];
            I *h=H[i];
            h[i]-=mul(z[i],z[i]);
            if(h[i]<=0)return -i-1;
            for(int b=0;b<a;b++){
                int j=idx[b];
                h[j]-=mul(z[i],z[j]);
            }
        }
    }
    return nnz;
}

// Optional floating trial solve. All claimed bounds are checked separately.
extern "C" void propose_solve(const int *p,const int *ix,const double *val,double *x,int m) {
    assert(m>=1 && m<=12);
    for(int i=0;i<N;i++){
        double *b=x+i*m;
        int start=p[i],last=p[i+1];
        assert(ix[start]==i && val[start]>0);
        for(int l=0;l<m;l++)b[l]/=val[start];
        for(int j=start+1;j<last;j++){
            assert(ix[j]>i && ix[j]<N);
            double *a=x+ix[j]*m;
            for(int l=0;l<m;l++)a[l]-=b[l]*val[j];
        }
    }
    for(int i=N-1;i>=0;i--){
        double *b=x+i*m;
        int start=p[i],last=p[i+1];
        for(int j=start+1;j<last;j++){
            double *a=x+ix[j]*m;
            for(int l=0;l<m;l++)b[l]-=a[l]*val[j];
        }
        for(int l=0;l<m;l++)b[l]/=val[start];
    }
}
