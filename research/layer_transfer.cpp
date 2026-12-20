// Transfer polynomial certificate for the layered rigidity example.
// Compile as C++17. All arithmetic in one pass is mod a supplied prime.
// The input contains S and the nonzero rows of U*V in S+(z-1)*U*V.
// U is a coordinate inclusion. Its columns are the individual crossing rows.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <utility>
using namespace std;
using Word=unsigned;
using Pair=pair<int,int>;
using Vec=vector<Word>;
using Mat=vector<Vec>;
Word P;
Word sub(Word a,Word b){return a>=b?a-b:a+P-b;}
Word add(Word a,Word b){return a+b>=P?a+b-P:a+b;}
Word mul(Word a,Word b){return Word((1ULL*a*b)%P);}
Word inv(Word a){
    assert(a);
    Word v=1;
    for(Word k=P-2;k;k>>=1){
        if(k&1)v=mul(v,a);
        a=mul(a,a);
    }
    return v;
}
Vec characteristic(Mat a){
    // Similarity reduction to upper Hessenberg.
    int n=int(a.size());
    for(int k=0;k+2<n;++k){
        int i=k+1;
        while(i<n&&!a[i][k])i++;
        if(i==n)continue;
        swap(a[i],a[k+1]);
        for(Vec&r:a)swap(r[i],r[k+1]);
        Word z=inv(a[k+1][k]);
        for(int h=k+2;h<n;++h)if(a[h][k]){
            Word t=mul(a[h][k],z);
            for(int j=k;j<n;++j)a[h][j]=sub(a[h][j],mul(t,a[k+1][j]));
            for(int j=0;j<n;++j)a[j][k+1]=add(a[j][k+1],mul(t,a[j][h]));
        }
    }
    // Leading principal characteristic polynomials, in ascending powers.
    Mat bp(n+1,Vec(n+1,0));
    bp[0][0]=1;
    for(int k=0;k<n;k++){
        for(int j=0;j<=k;j++)bp[k+1][j+1]=bp[k][j];
        Word prod=1;
        for(int i=k;i>=0;--i){
            if(i<k)prod=mul(prod,a[i+1][i]);
            if(!prod)break;
            Word t=mul(prod,a[i][k]);
            for(int j=0;j<=i;++j)
                bp[k+1][j]=sub(bp[k+1][j],mul(t,bp[i][j]));
        }
    }
    return bp.back();
}
struct Plan{
    int n,b,size;
    vector<vector<Pair>> rows;
    vector<vector<int>> down,right;
    Plan(int n_,const vector<vector<Pair>>&r,const vector<vector<Pair>>&v)
        :n(n_),b(int(v.size())),size(n+b),rows(r),down(n),right(n){
        rows.insert(rows.end(),v.begin(),v.end());
        vector<vector<unsigned char>> f(size,vector<unsigned char>(size));
        for(int i=0;i<size;i++)for(auto [j,h]:rows[i]){
            assert(!f[i][j]&&h);f[i][j]=1;
        }
        for(int k=0;k<n;k++){
            assert(f[k][k]);
            for(int j=k+1;j<size;j++)if(f[k][j])right[k].push_back(j);
            for(int i=k+1;i<size;i++)if(f[i][k]){
                down[k].push_back(i);
                for(int j:right[k])f[i][j]=1;
            }
        }
    }
    Vec pass(Mat& m)const{
        for(int i=0;i<size;i++){
            fill(m[i].begin(),m[i].end(),0);
            for(auto [j,h]:rows[i]){
                assert(abs(h)<int(P));
                m[i][j]=h<0?P-Word(-h):Word(h);
            }
        }
        for(int k=0;k<n;k++){
            if(!m[k][k])return {};
            Word t=inv(m[k][k]);
            for(int i:down[k])if(m[i][k]){
                Word u=mul(m[i][k],t);
                for(int j:right[k])
                    m[i][j]=sub(m[i][j],mul(u,m[k][j]));
            }
        }
        // The lower right Schur complement is -V*S^{-1}*U.
        Mat a(b,Vec(b));
        for(int i=0;i<b;i++)for(int j=0;j<b;j++)a[i][j]=sub(0,m[n+i][n+j]);
        return characteristic(a);
    }
};
vector<Pair> readrow(int n){
    int k;cin>>k;
    assert(cin&&k>=0&&k<=n);
    vector<Pair> row(k);
    for(auto&[j,h]:row){
        cin>>j>>h;
        assert(cin&&j>=0&&j<n&&h>-100000000&&h<100000000);
    }
    return row;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int n,m;cin>>n>>m;
    assert(cin&&n>0&&m>0);
    Vec primes(m);
    for(unsigned&x:primes)cin>>x;
    vector<vector<Pair>> rows(n),V;
    for(int k=0;k<n;k++){
        rows[k]=readrow(n);
        auto v=readrow(n);
        if(!v.empty()){
            rows[k].emplace_back(n+int(V.size()),1);
            V.push_back(std::move(v));
        }
    }
    Plan plan(n,rows,V);
    Mat q(plan.size,Vec(plan.size));
    for(Word prime:primes){
        P=prime;assert(P<(1U<<30));
        auto p=plan.pass(q);
        cout<<prime;
        for(Word c:p)cout<<' '<<c;
        cout<<'\n';
    }
}
