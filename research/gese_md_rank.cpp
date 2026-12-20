// Sparse prime-field elimination for the periodic bar rows of gese_md_elastic.py.
// The Python stage independently checks upper bounds over the reals.
// Back-substitution is only a heuristic for choosing a partition for those bounds.
#include <iostream>
#include <vector>
#include <cassert>
#include <array>
#include <utility>
#include <algorithm>
#include <cstdint>
#ifdef NDEBUG
#error Keep checks enabled
#endif
using namespace std;
using U=uint32_t;
using L=uint64_t;
const U P=1000000007;
U mul(U a,U b){return L(a)*b%P;}
U sub(U a,U b){return a>=b?a-b:a+P-b;}
U inv(U a){
  U v=1;
  for(U e=P-2;e;e>>=1,a=mul(a,a))if(e&1)v=mul(v,a);
  return v;
}
struct El{ int j;U x;};
using Row=vector<El>;

Row reduceby(const Row& a,const Row& b){
  U f=a.front().x;int i=1,j=1;
  Row c;
  c.reserve(max(a.size(),b.size())+8);

  while(i<int(a.size())&&j<int(b.size())){
    if(a[i].j<b[j].j)c.push_back(a[i++]);
    else if(a[i].j>b[j].j){
      c.push_back({b[j].j,P-mul(f,b[j].x)});j++;
    }else{
      U x=sub(a[i].x,mul(f,b[j].x));
      if(x)c.push_back({a[i].j,x});
      i++;j++;
    }
  }
  while(j<int(b.size())){c.push_back({b[j].j,P-mul(f,b[j].x)});j++;}
  while(i<int(a.size()))c.push_back(a[i++]);
  return c;
}
int main(){
  ios_base::sync_with_stdio(false);cin.tie(nullptr);
  int n,m;cin>>n>>m;assert(cin && n>0 && n<100000 && m>=0);
  int N=3*n+6;
  vector<vector<Row>> bins(N);
  // xx, yy, zz, xy, yz, zx, using engineering shears.
  for(int t=0;t<m;t++){
    int i,j;array<U,3>x;
    cin>>i>>j;
    for(U& v:x){int z;cin>>z;assert(cin && z<int(P) && z>-int(P));v=z<0?z+int(P):z;}
    Row r;
    assert(i>=0 && j>=0 && i<n && j<n);
    if(i>j){swap(i,j);for(auto&z:x) z=z?P-z:0;}
    for(int k=0;k<3;k++)if(x[k]) r.push_back({3*i+k,P-x[k]});
    for(int k=0;k<3;k++)if(x[k]) r.push_back({3*j+k,x[k]});
    for(int k=0;k<3;k++)if(x[k]) r.push_back({3*n+k,mul(x[k],x[k])});
    for(int k=0;k<3;k++){
      U z=mul(x[k],x[(k+1)%3]);
      if(z)r.push_back({3*n+3+k,z});
    }
    assert(!r.empty()&&i!=j&&cin);
    bins[r.front().j].push_back(std::move(r));
  }
  vector<Row> b(N);
  int r=0,ra=0;
  for(int i=0;i<N;i++){
    auto& rows=bins[i];
    if(rows.empty()) continue;
    // Pivot on a shortest row with leading column i.
    int best=0;
    for(int j=1;j<int(rows.size());j++)if(rows[j].size()<rows[best].size())best=j;
    b[i]=std::move(rows[best]);U d=inv(b[i][0].x);
    for(auto& e:b[i])e.x=mul(e.x,d);
    for(int j=0;j<int(rows.size());j++)if(j!=best){
       Row c=reduceby(rows[j],b[i]);
       if(!c.empty())bins[c.front().j].push_back(std::move(c));
    }
    vector<Row>().swap(rows);
    ra++;r+=i<3*n;
  }
  cout<<r<<" "<<ra<<"\n";
  for(int i=0;i<3*n;i++)if(!b[i].empty())cout<<i<<" ";
  cout<<"\n";
  // Rows remaining on stress/strain columns after eliminating periodic velocities.
  for(int i=3*n;i<N;i++){
    array<U,6> y{};
    for(auto e:b[i])y[e.j-3*n]=e.x;
    for(auto a:y)cout<<a<<" ";
  }
  cout<<"\n";
  for(int last:{3*n,N}){
    U seed=431;
    vector<U> z(N,0);
    for(int i=last-1;i>=0;i--){
      if(b[i].empty()){seed=mul(48271,seed);z[i]=seed;}
      else for(auto e:b[i])z[i]=sub(z[i],mul(e.x,z[e.j]));
    }
    for(auto x:z)cout<<x<<" ";
    cout<<"\n";
  }
}
