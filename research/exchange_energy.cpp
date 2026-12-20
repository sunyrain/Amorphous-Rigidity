// Fixed point checks for exchange_energy.py. Requires little-endian 64-bit
// words and a compiler supporting signed __int128. No BLAS in this step.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef NDEBUG
#error Assertions are required.
#endif

using I = __int128;
using L = int64_t;
constexpr int N = 8840, M = 9648, D = 102, Q = 100;
constexpr I ONE = I(1)<<Q;
static_assert((-1 >> 1)==-1 && sizeof(I)==16, "unsupported integer convention");

I mag(I x) {return x<0?-x:x;}

std::vector<I> unpack(const void *p, size_t n) {
    std::vector<I> x(n);
    std::memcpy(x.data(),p,n*sizeof(I));
    return x;
}

L root(I x) {
    // The starting guess is not trusted.
    L a = L(std::sqrt(double(x)));
    while(I(a)*a>x)--a;
    while(I(a+1)*(a+1)<=x)++a;
    assert(a>0 && I(a)*a<=x && I(a+1)*(a+1)>x);
    return a;
}

extern "C" L energy_condition(const int *ptr, const int *col, const void *coeff,
                              const int *perm) {
    // Certify the cosine reference matrix at weight one.
    constexpr I S = I(1)<<58, shift = (S*S)>>34;
    auto x = unpack(coeff,ptr[M]);
    std::vector<int> used(N), index, count(N);
    std::vector<I> lower((size_t(N)*(N+1))/2);
    std::vector<I*> H(N);
    for(int i=0;i<N;++i) {
        assert(perm[i]>=0 && perm[i]<N && ++used[perm[i]]==1);
        H[i]=lower.data()+i*(i+1)/2;
    }
    for(int t=0;t<M;++t) {
        assert(ptr[t+1]-ptr[t]<=9);
        for(int j=ptr[t];j<ptr[t+1];++j) {
            int a=perm[col[j]];
            assert(++count[a]<=20 && mag(x[j])<=2*ONE);
            for(int k=ptr[t];k<=j;++k) {
                int b=perm[col[k]];
                assert(j==k || a!=b);
                H[std::max(a,b)][std::min(a,b)]+=(x[j]>>42)*(x[k]>>42);
            }
        }
    }
    for(int i=0;i<N;i++) {
        H[i][i]-=shift;
        assert(H[i][i]>0 && H[i][i] <= 16*S*S);
    }
    L entries=0;
    std::vector<L> z(N);
    for(int k=0;k<N;k++) {
        L d = root(H[k][k]);
        assert(I(d)<=4*S);
        index.clear();
        for(int i=k+1;i<N;i++) {
            if(!H[i][k])continue;
            I q=H[i][k]/d;
            assert(mag(q)<=4*S && mag(H[i][k]-d*q)<d);
            if(q) {index.push_back(i);z[i]=L(q);}
        }
        entries+=index.size();
        for(int a=0;a<int(index.size());++a) {
            int i=index[a];
            I *h=H[i];
            // Verify the diagonal before the off-diagonal products.
            h[i]-=I(z[i])*z[i];
            assert(h[i]>0);
            for(int b=0;b<a;++b) {
                int j=index[b];
                h[j]-=I(z[i])*z[j];
            }
        }
    }
    return entries;
}

// floor(a*b/2^100), using 50-bit low limbs. No 256-bit temporary is needed.
inline I multiply(I a,I b) {
    constexpr I mask=(I(1)<<50)-1;
    I h=a>>50,k=b>>50;
    L x=L(a&mask), y=L(b&mask);
    return h*k+((h*y+k*x+((I(x)*y)>>50))>>50);
}

extern "C" void energy_step(const int *ptr, const int *col, const void *coeff,
                             const void *loads, const double *update, void *solution,
                             double *residual, void *report) {
    auto x=unpack(coeff,ptr[M]);
    auto w=unpack(loads,6*M);
    auto u=unpack(solution,N*D);
    std::vector<I> r(M*D), f(N*D);
    I ymax=0, rmax=0, fmax=0;
    for(int k=0;k<N*D;k++) {
        assert(std::abs(update[k])<double(1<<19));
        u[k]+=I(std::ldexp(update[k],Q));  // an arbitrary dyadic trial vector
        ymax=std::max(ymax,mag(u[k]));
    }
    assert(ymax<=ONE*(1<<18));
    std::memcpy(solution,u.data(),u.size()*sizeof(I));
    std::vector<int> used(N);
    for(int t=0;t<M;t++) {
        I *a=r.data()+t*D;
        for(int p=0;p<6;p++) {
            a[p]=w[6*t+p];
            assert(mag(a[p])<=32*ONE);
        }
        if(t>=M-96)a[6+t-(M-96)]=ONE;
        assert(ptr[t+1]-ptr[t]<=9);
        for(int j=ptr[t];j<ptr[t+1];j++) {
            assert(mag(x[j])<=32*ONE && ++used[col[j]]<=20);
            I *b=u.data()+col[j]*D;
            for(int p=0;p<D;p++)a[p]-=multiply(x[j],b[p]);
        }
        for(int p=0;p<D;p++)rmax=std::max(rmax,mag(a[p]));
        assert(rmax<=32*ONE);
        for(int j=ptr[t];j<ptr[t+1];j++) {
            I *b=f.data()+col[j]*D;
            for(int p=0;p<D;p++)b[p]+=multiply(x[j],a[p]);
        }
    }
    for(int k=0;k<N*D;k++) {
        fmax=std::max(fmax,mag(f[k]));
        residual[k]=std::ldexp(double(f[k]),-Q);
    }
    if(!report)return;
    std::vector<I> out(3+D*D);
    out[0]=ymax;out[1]=rmax;out[2]=fmax;
    for(int t=0;t<M;t++) {
        I *a=r.data()+t*D;
        for(int i=0;i<D;i++)
            for(int j=i;j<D;j++)out[3+i*D+j]+=multiply(a[i],a[j]);
    }
    std::memcpy(report,out.data(),out.size()*sizeof(I));
}
