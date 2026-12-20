// Generic sparse elimination over a prime field for gese_partition.py.
// Input: nrows, ncolumns, then row lengths and (column, residue) pairs.
// Trial null vector is used only to propose a partition and nonzero sites.
// The certified bounds never assume that this vector is generic.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Keep checks enabled
#endif
using namespace std;
using U = uint32_t;
constexpr U P=1000000007;
U sub(U a,U b){return a>=b?a-b:a+P-b;}
U mul(U a,U b){return uint64_t(a)*b%P;}
U inv(U a){
    assert(a); U b=1;
    for(U e=P-2;e;e>>=1,a=mul(a,a)) if(e&1)b=mul(a,b);
    return b;
}
using Row=vector<pair<int,U>>;
Row reduced(const Row &a, const Row &b){
    assert(!a.empty()&&!b.empty()&&a[0].first==b[0].first&&b[0].second==1);
    U f=a[0].second;
    size_t i=1,j=1;
    Row c;
    c.reserve(max(a.size(),b.size()));
    while(i<a.size()||j<b.size()){
        if(j==b.size()||(i<a.size()&&a[i].first<b[j].first)) c.push_back(a[i++]);
        else if(i==a.size()||a[i].first>b[j].first){
            c.emplace_back(b[j].first,P-mul(f,b[j].second)); ++j;
        }else{
            U v=sub(a[i].second,mul(f,b[j].second));
            if(v)c.emplace_back(a[i].first,v);
            ++i;++j;
        }
    }
    return c;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int m,n; cin>>m>>n;
    assert(cin&&n>0&&n<500000&&m>=0);
    vector<vector<Row>> a(n);
    for(int i=0;i<m;++i){
        int l; cin>>l;assert(cin&&l>=0&&l<=n);
        Row r(l);
        for(auto& [j,x]:r){
            cin>>j>>x;
            assert(cin&&j>=0&&j<n&&x>0&&x<P);
        }
        if(!l)continue;
        sort(r.begin(),r.end());
        for(int j=1;j<l;j++)assert(r[j-1].first<r[j].first);
        a[r.front().first].push_back(std::move(r));
    }
    int rank=0;
    vector<Row> b(n);
    for(int j=0;j<n;++j){
        auto& rows=a[j];if(rows.empty())continue;
        auto it=min_element(rows.begin(),rows.end(),[](const Row& u,const Row& v){return u.size()<v.size();});
        auto& p=b[j];
        p=std::move(*it);
        U f=inv(p[0].second);
        for(auto& [k,x]:p)x=mul(f,x);
        ++rank;
        for(auto jt=rows.begin();jt!=rows.end();++jt)if(jt!=it){
            auto t=reduced(*jt,p);
            if(!t.empty())a[t.front().first].push_back(std::move(t));
        }
        vector<Row>().swap(rows);
    }
    cout<<rank<<'\n';
    U seed=23761;
    vector<U> z(n,0);
    for(int j=n-1;j>=0;--j){
        if(b[j].empty())z[j]=seed=mul(seed,48271);
        else for(auto [k,x]:b[j])z[j]=sub(z[j],mul(x,z[k]));
    }
    for(U x:z)cout<<x<<" ";
    cout<<'\n';
}
