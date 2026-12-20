// Exact finite overlap certificate for GENERIC_ONSET.md.
// The field specialization only proves lower bounds on row ranks.
// The physical coordinates are never reduced to an independent-bar model.
// Smallest-degree ordering and trailing-row elimination follow periodic_rank.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>

#include <iostream>
#include <random>
#include <utility>
#include <vector>
#include <set>

#include <stdexcept>
#include <numeric>

using namespace std;
constexpr int P=65521;

int sub(int a,int b){return a>=b?a-b:P-(b-a);}
int mul(int a,int b){return int((unsigned(a)*b)%P);}
int inv(int a){
    if(!a)throw runtime_error("singular pivot");
    int u=1;
    for(int k=P-2;k;k>>=1){if(k&1)u=mul(u,a);a=mul(a,a);}
    return u;
}
using Pair=pair<int,int>;
using Edge=array<int,3>;
using Row=vector<Pair>;
vector<int> order_nodes(int n,const vector<Edge> &edges){
    vector<set<int>> adj(n);
    for(auto [a,b,c]:edges) {
        adj[a].insert(b); adj[b].insert(a);
    }
    set<Pair> todo;
    for(int i=0;i<n;++i)todo.emplace(adj[i].size(),i);
    vector<int> ix(n);
    for(int k=0;k<n;k++){
        int v=todo.begin()->second;todo.erase(todo.begin());ix[v]=k;
        vector<int> a(adj[v].begin(),adj[v].end());
        for(int i:a){
            todo.erase({int(adj[i].size()),i}); adj[i].erase(v);
            for(int j:a)if(j!=i)adj[i].insert(j);
            todo.emplace(adj[i].size(),i);
        }
    }
    return ix;
}
void eliminate(Row &x,const Row &y,int s,Row &tmp){
    tmp.clear();
    if(tmp.capacity()<x.size()+y.size())tmp.reserve(2*(x.size()+y.size()));
    auto it=x.cbegin()+1, jt=y.cbegin()+1;
    while(it!=x.end() && jt!=y.end()){
        if(it->first < jt->first)tmp.push_back(*it++);
        else if(jt->first < it->first){
            tmp.emplace_back(jt->first, sub(0,mul(s,jt->second)));++jt;
        }else{
            int v=sub(it->second,mul(s,jt->second));
            if(v)tmp.emplace_back(it->first,v);
            ++it;++jt;
        }
    }
    while(it!=x.end())tmp.push_back(*it++);
    while(jt!=y.end()){
        tmp.emplace_back(jt->first,sub(0,mul(s,jt->second)));++jt;
    }
    x.swap(tmp);
}
using Vec=vector<int>;
using Mat=vector<Vec>;
// K has one row per capacity copy. Its columns form a basis of the
// left kernel of all edge-difference rows. K[free_ids] is the identity.
// Each A[i] holds just the rows touched by a vertex deletion.
struct Kernel{
 vector<Vec> inc;
 vector<Mat> A;
 int n,m=0,d;
 Kernel(int n,const vector<Edge>& E):inc(n),A(n),n(n){
   auto ix=order_nodes(n,E);
   mt19937 rng(112369);
   vector<Row> rows,ops;
   vector<Vec> buckets(6*n);
   for(auto [i,j,c]:E)for(int k=0;k<c;k++){
      inc[i].push_back(m);inc[j].push_back(m);
      Row w;
      for(int a=0;a<6;a++){
        int v=rng()%P;
        if(v){w.push_back({6*ix[i]+a,v});w.push_back({6*ix[j]+a,P-v});}
      }
      assert(!w.empty());
      sort(w.begin(),w.end());
      buckets[w.front().first].push_back(m);
      rows.push_back(std::move(w));m++;
   }
   vector<int> ordering,free_ids;
   ops.resize(m);
   Row tmp;
   for(int a=0;a<6*n;a++){
     auto &B=buckets[a];
     if(B.empty())continue;
     int u=*min_element(B.begin(),B.end(),[&](int i,int j){return rows[i].size()<rows[j].size();});
     auto &x=rows[u];
     int ri=inv(x.front().second);
     ordering.push_back(u);
     for(int v:B)if(v!=u){
       auto &y=rows[v];int c=mul(ri,y.front().second);
       eliminate(y,x,c,tmp);
       ops[u].push_back({v,P-c});
       if(y.empty())free_ids.push_back(v);
       else buckets[y.front().first].push_back(v);
     }
     Row().swap(x);
   }
   d=free_ids.size();
   assert(int(ordering.size())<=6*n-6 && int(ordering.size())+d==m);
   assert(m<1000000); // m*(P-1)^2 < 2^64
   cout<<n<<" "<<m<<" "<<ordering.size()<<" "<<d<<endl;
   if(d>1600)throw runtime_error("Increase dimension bound");
   Mat K(m,Vec(d));
   for(int t=0;t<d;t++)K[free_ids[t]][t]=1;
   reverse(ordering.begin(),ordering.end());
   vector<uint64_t> sum(d);
   for(int u:ordering){
      fill(sum.begin(),sum.end(),0);
      for(auto [v,a]:ops[u]){
        for(int t=0;t<d;t++)sum[t]+=uint64_t(a)*K[v][t];
      }
      for(int t=0;t<d;t++)K[u][t]=sum[t]%P;
   }
   // Direct substitution in the original, unpermuted matrix.
   vector<vector<array<int,6>>> coefficients(n); rng.seed(112369);
   for(auto [i,j,c]:E)for(int k=0;k<c;k++){
      array<int,6> a,b;
      for(int j=0;j<6;j++){a[j]=rng()%P; b[j]=sub(0,a[j]);}
      coefficients[i].push_back(a);coefficients[j].push_back(b);
   }
   for(int i=0;i<n;i++){
      for(int v:inc[i])A[i].push_back(K[v]);
      for(int j=0;j<6;j++){
         fill(sum.begin(),sum.end(),0);
         for(int k=0;k<int(inc[i].size());k++){
            uint64_t a=coefficients[i][k][j];
            for(int t=0;t<d;t++)sum[t]+=a*A[i][k][t];
         }
         for(auto v:sum)assert(v%P==0);
      }
   }
   // The full patch has extra boundary mechanisms. On the vertices
   // touched by some stress, simple counting gives the matching upper
   // bound on the generic rank, regardless of this specialization.
   vector<int> active(n);
   int vertices=0,edges=0;
   for(int i=0;i<n;i++){
      for(auto &a:A[i])for(int x:a)if(x){active[i]=1;break;}
      vertices+=active[i];
   }
   for(auto [i,j,c]:E)if(active[i]&&active[j])edges+=c;
   cerr<<"stress support vertices "<<vertices<<" rows "<<edges<<" deficiency "
       <<edges-6*(vertices-1)<<endl;
   assert(edges-6*(vertices-1)==d);
 }
};
// A deletion imposes M*x=0 on the current stress coordinates.
// After column permutation, solve x_pivot = -B*x_free.
// project() restricts other deletion tests to this exact nullspace.
struct Echelon{
 int r=0,d;
 Vec perm;
 Mat B;
 Echelon(Mat M,int d):d(d),B(std::move(M)){
    perm.resize(d);iota(perm.begin(),perm.end(),0);
    while(r<d&&r<int(B.size())){
      int k=-1,j=-1;
      for(int i=r;i<int(B.size())&&k<0;i++)for(int v=r;v<d;v++)if(B[i][v]){
          k=i;j=v;break;
      }
      if(k<0)break;
      if(j!=r){
        for(auto &x:B)swap(x[j],x[r]);
        swap(perm[j],perm[r]);
      }
      swap(B[r],B[k]);int q=inv(B[r][r]);
      for(int t=r;t<d;t++)B[r][t]=mul(B[r][t],q);
      for(int i=r+1;i<int(B.size());i++)if(B[i][r]){
        int c=B[i][r];for(int t=r;t<d;t++)B[i][t]=sub(B[i][t],mul(c,B[r][t]));
      }
      r++;
    }
    B.resize(r);
 }
 Mat original(){
   Mat M(r,Vec(d));
   for(int i=0;i<r;i++)for(int t=0;t<d;t++)M[i][perm[t]]=B[i][t];
   return M;
 }
 void finish(){
   for(int i=r;i-->0;)for(int j=0;j<i;j++)if(B[j][i]){
      int c=B[j][i];for(int t=r;t<d;t++)B[j][t]=sub(B[j][t],mul(c,B[i][t]));
   }
 }
 Mat project(const Mat &M)const{
    Mat N(M.size(),Vec(d-r));vector<uint64_t> sum(d-r);
    for(int i=0;i<int(M.size());i++){
      fill(sum.begin(),sum.end(),0);
      for(int j=0;j<r;j++){
        uint64_t a=P-M[i][perm[j]];
        for(int s=0;s<d-r;s++)sum[s]+=a*B[j][s+r];
      }
      for(int s=0;s<d-r;s++)N[i][s]=(sum[s]+M[i][perm[s+r]])%P;
    }
    return N;
 }
};

// Each shared anchor must be absent on the left or on the right for
// two disjoint supports. Pruning is allowed only when the remaining
// dimension of one kernel is already at most the requested tolerance.
uint64_t nodes=0,leaves=0;
int depth=0,tol=0;
vector<int> choice;
bool coupled(const vector<Mat>& A,const vector<Mat>& B,int d,int e,int j){
  nodes++;depth=max(depth,j);
  if(j==(int)A.size()){
     cerr<<"survivor "<<d<<" "<<e<<" / ";
     for(auto x:choice)cerr<<x;
     cerr<<endl;return false;
  }
  for(int side=0;side<2;side++){
    const auto &C=side?B:A;
    int r=side?e:d;
    Echelon u(C[j],r);
    if(r-u.r<=tol){leaves++;continue;}
    choice.push_back(side);
    vector<Mat> next(C.size());u.finish();
    for(int i=j+1;i<(int)C.size();i++)next[i]=u.project(C[i]);
    bool ok=side?coupled(A,next,d,e-u.r,j+1):coupled(next,B,d-u.r,e,j+1);
    choice.pop_back();
    if(!ok)return false;
  }
  return true;
}
int main(){
  ios::sync_with_stdio(false);cin.tie(nullptr);
  int n,m,tasks;cin>>n>>m>>tasks;vector<Edge> E(m);
  for(auto&[u,v,c]:E)cin>>u>>v>>c;
  Kernel kernel(n,E);
  vector<Mat> M(n);
  auto get=[&](int j)->const Mat&{
    if(M[j].empty())M[j]=Echelon(kernel.A[j],kernel.d).original();
    return M[j];
  };
  int t;
  for(int task=0;task<tasks;task++){
    cin>>t>>tol;
    vector<Mat> A,B;
    for(int i=0;i<t;i++){
      int j,k;cin>>j>>k; assert(cin&&j>=0&&j<n&&k>=0&&k<n);
      A.push_back(get(j)); B.push_back(get(k));
    }
    leaves=nodes=0;depth=0;choice.clear();
    bool ok=coupled(A,B,kernel.d,kernel.d,0);
    cout<<ok<<" "<<leaves<<" "<<nodes<<" "<<depth<<endl;
    if(!ok||leaves!=nodes+1)return 1;
  }
}
