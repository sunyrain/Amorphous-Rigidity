// Verify an integer Laurent right inverse with a uniform componentwise error.
// The input proposal is untrusted. All accepted inequalities use integers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Need assertions
#endif
using namespace std;
using I=__int128_t;
using L=int64_t;
constexpr L U=1000000, S=100000000000LL;
constexpr I D=I(U)*S;
struct Term {int index,shift,sign;};
struct Edge {
    L d[3],radius;
    vector<Term> jump[3];
};
I ab(I x){return x<0 ? -x:x;}
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,p,q;
    assert(cin>>n>>p>>q);
    assert(0<n && n<=1200 && -40<=p && p<=0 && 0<=q && q<=40);
    vector<Edge> rows(n);
    for(auto& e:rows){
        for(L& d:e.d)assert((cin>>d) && ab(d)<=10000000);
        assert((cin>>e.radius) && 0<=e.radius && e.radius<=1000);
        for(auto& v:e.jump){
            int m; assert((cin>>m) && 0<=m && m<=5);
            v.resize(m);
            for(auto& t:v) {
                assert(cin>>t.index>>t.shift>>t.sign);
                assert(0<=t.index && t.index<n && 0<=t.shift && t.shift<=1);
                assert(ab(t.sign)==1);
            }
        }
    }
    assert(cin.get()=='\n');
    vector<L> X[2]={vector<L>(n*n),vector<L>(n*n)};
    vector<I> K(n*n);
    constexpr L cap=100000000000000000LL;
    for(int k=p;k<=q+1;k++) {
        if(k<=q){
            assert(cin.read(reinterpret_cast<char*>(X[0].data()),n*n*sizeof(L)));
            for(auto x:X[0])assert(ab(x)<=cap);
        } else fill(X[0].begin(),X[0].end(),0);
        for(int e=0;e<n;e++){
            const auto& row=rows[e];
            for(int j=0;j<n;j++){
                I value=(e==j && !k) ? -D:0;
                I norm=0;
                for(int a=0;a<3;a++) {
                    L w=0;
                    for(auto t:row.jump[a])
                        w+=t.sign*X[t.shift][t.index*n+j];
                    value+=I(row.d[a])*w;
                    norm+=ab(w);
                }
                K[e*n+j]+=ab(value)+row.radius*norm;
            }
        }
        X[1].swap(X[0]);
    }
    assert(cin.peek()==EOF);
    // The above bounds imply |w|<=5e17 and K_ij<2e27. Impose a
    // stricter bound before forming the weighted row sums.
    vector<double> A(n*n),w(n,1),v(n);
    for(int i=0;i<n*n;i++){
        assert(0<=K[i] && K[i]<=I(100000)*D);
        A[i]=double(K[i]);
    }
    for(int k=0;k<64;k++) {
        for(int i=0;i<n;i++) {
            double z=0;
            for(int j=0;j<n;j++)z+=A[i*n+j]*w[j];
            v[i]=z;
        }
        double peak=max(1.,*max_element(v.begin(),v.end()));
        for(int j=0;j<n;j++)w[j]=v[j]/peak;
    }
    vector<L> weights(n);
    for(int i=0;i<n;i++){
        assert(0<=w[i] && w[i]<=1);
        weights[i]=100+L(1e9*w[i]);
    }
    I bound=0;
    for(int i=0;i<n;i++) {
        I value=0, base=D*weights[i];
        for(int j=0;j<n;j++)value+=K[i*n+j]*weights[j];
        assert(value<base);
        bound=max(bound,(value*1000000000+base-1)/base);
    }
    cout<<L(bound)<<"\n";
}
