// Modular evaluation of augmented Bloch determinants. Called by torus_rank.py.
// The row/column potentials and Laurent support are checked separately in Python.
// All evaluations are in the prime field. No floating point is used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
#ifdef NDEBUG
#error "This certificate requires assertions"
#endif
using namespace std;
using Word=uint32_t;
using Row=vector<Word>;
using Triple=array<Word,3>;
using Coord=array<int,3>;
constexpr Word P=1000003;

Word add(Word a, Word b){return a+b>=P?a+b-P:a+b;}
Word sub(Word a, Word b){return a>=b?a-b:a+P-b;}
Word mul(Word a, Word b){return (uint64_t(a)*b)%P;}
Word residue(int a){return Word((a%int(P)+int(P))%int(P));}
Word power(Word x,int exponent){
    Word y=1;
    for(;exponent;exponent>>=1,x=mul(x,x))
        if(exponent&1)y=mul(y,x);
    return y;
}
Word inverse(Word x){assert(x);return power(x,P-2);}
Word determinant(const array<Triple,3>& a){
    Word d=0;
    for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        d=add(d,mul(a[0][i],sub(mul(a[1][j],a[2][k]),mul(a[1][k],a[2][j]))));
    }
    return d;
}

struct Bar{Coord tail,head,gain,vector;};
struct Plan{
    // A represents the transpose of the tall matrix. Its dimensions are n by m.
    int n,m;
    bool soft;
    vector<Bar> bars;
    vector<Row> A;
    vector<int> pivots,freecols;
    vector<vector<int>> right,below;
    vector<Triple> kernel;
    Word product;

    void read(){
        cin>>n>>m;
        assert(cin && n>0 && m>0);
        bars.resize(m);
        soft=m<n;
        if(soft)swap(n,m);
        assert(m==n+3);
        for(auto& bar:bars){
            for(auto v:{&bar.tail,&bar.head,&bar.gain,&bar.vector})
                for(int& a:*v)cin>>a;
            for(auto v:{bar.tail,bar.head})
                for(int a:v)assert(a>=-1 && a<(soft?m:n));
            for(auto a:bar.gain)assert(-1<=a && a<=1);
            for(auto i:bar.tail)for(auto j:bar.head)assert(i<0 || i!=j);
        }
        assert(cin);
        if(soft){
            // One fixed row permutation, the same for z and z^{-1}.
            stable_sort(bars.begin(),bars.end(),[](const Bar& a,const Bar& b){
                return min(a.tail[2],a.head[2])<min(b.tail[2],b.head[2]);
            });
        }
        A.assign(n,Row(m));
        kernel.resize(m);
    }

    void load(Triple z){
        for(auto& row:A)fill(row.begin(),row.end(),0);
        Triple inv={inverse(z[0]),inverse(z[1]),inverse(z[2])};
        for(int i=0;i<int(bars.size());i++){
            const auto& bar=bars[i];
            Word phase=1;
            for(int j=0;j<3;j++)if(bar.gain[j])
                phase=mul(phase,bar.gain[j]>0?z[j]:inv[j]);
            for(int j=0;j<3;j++){
                Word d=residue(bar.vector[j]);
                int a=bar.tail[j],b=bar.head[j];
                if(a>=0)(soft?A[i][a]:A[a][i])=sub(0,d);
                if(b>=0)(soft?A[i][b]:A[b][i])=mul(phase,d);
            }
        }
    }

    void build(){
        load({7,43,281});
        // Each original entry is a single monomial. Its support at any
        // nonzero field point is therefore the same. Keep all possible fill.
        vector<vector<char>> support(n,vector<char>(m,0));
        for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(A[i][j])support[i][j]=1;
        vector<char> used(m,0);
        pivots.resize(n);
        right.resize(n);
        below.resize(n);
        for(int k=0;k<n;k++){
            int best=n+1,h=-1;
            for(int j=0;j<m;j++)if(!used[j] && A[k][j]){
                int count=0;
                for(int i=k+1;i<n;i++)count+=support[i][j];
                if(count<best){best=count;h=j;}
            }
            assert(h>=0);
            pivots[k]=h;
            used[h]=1;
            Word inv=inverse(A[k][h]);
            for(int j=0;j<m;j++)if(!used[j] && support[k][j]){
                right[k].push_back(j);
                A[k][j]=mul(A[k][j],inv);
            }
            for(int i=k+1;i<n;i++)if(support[i][h]){
                below[k].push_back(i);
                for(int j:right[k]){
                    support[i][j]=1;
                    A[i][j]=sub(A[i][j],mul(A[i][h],A[k][j]));
                }
            }
        }
        for(int j=0;j<m;j++)if(!used[j])freecols.push_back(j);
        assert(freecols.size()==3);
    }

    bool solve(Triple z){
        load(z);
        product=1;
        for(int k=0;k<n;k++){
            int h=pivots[k];
            if(!A[k][h])return false;
            product=mul(product,A[k][h]);
            Word inv=inverse(A[k][h]);
            for(int j:right[k])A[k][j]=mul(A[k][j],inv);
            for(int i:below[k]){
                Word t=A[i][h];
                if(t)for(int j:right[k])A[i][j]=sub(A[i][j],mul(t,A[k][j]));
            }
        }
        for(int j=0;j<3;j++){
            kernel[freecols[j]]={};
            kernel[freecols[j]][j]=1;
        }
        for(int k=n-1;k>=0;k--){
            auto& x=kernel[pivots[k]];
            x={};
            for(int j:right[k])if(A[k][j])
                for(int a=0;a<3;a++)x[a]=sub(x[a],mul(A[k][j],kernel[j][a]));
        }
        return true;
    }
};

int rank_mod(vector<Row>& A){
    int n=int(A.size()),m=int(A[0].size()),r=0;
    for(int j=0;j<m && r<n;j++){
        int i=r;
        while(i<n && !A[i][j])i++;
        if(i==n)continue;
        swap(A[i],A[r]);
        Word v=inverse(A[r][j]);
        for(int k=j+1;k<m;k++)A[r][k]=mul(v,A[r][k]);
        for(int h=r+1;h<n;h++)if(A[h][j]){
            Word t=A[h][j];
            for(int k=j+1;k<m;k++)A[h][k]=sub(A[h][k],mul(t,A[r][k]));
        }
        r++;
    }
    return r;
}

struct Term{Coord shift;int row;};

int main(){
    for(unsigned i=2;i*i<=P;i++)assert(P%i);
    Plan plan;
    plan.read();
    plan.build();
    assert(plan.solve({7,43,281}));
    int samples,count,draws,groups;
    Coord reflect;
    cin>>samples>>count>>draws;
    for(int& v:reflect)cin>>v;
    cin>>groups;
    assert(samples>0 && count>0 && draws>0 && groups>0);
    vector<Term> allowed;
    for(int i=0;i<groups;i++){
        Coord h;
        for(int& v:h){cin>>v;assert(-2<=v && v<=2);}
        int size;
        cin>>size;
        assert(size>0);
        for(int j=0;j<size;j++){
            int row;
            cin>>row;
            assert(0<=row && row<plan.m);
            // Filtering only selects a fixed subset of allowed monomials.
            if(plan.kernel[row]!=Triple{})allowed.push_back({h,row});
        }
    }
    assert(cin && !allowed.empty());
    // Choose the three extra columns once. Each is a sum of draws monomials.
    mt19937 generator(7623);
    vector<Triple> choice(count*draws);
    for(auto& t:choice)for(auto& v:t)v=generator()%allowed.size();
    vector<Row> values(samples,Row(plan.soft?2*count:count));
    vector<Triple> data(allowed.size());
    auto evaluate=[&](int sample,Triple z,int offset,Word scale){
        Word powers[3][5];
        for(int j=0;j<3;j++){
            powers[j][2]=1;
            powers[j][1]=inverse(z[j]);
            powers[j][0]=mul(powers[j][1],powers[j][1]);
            powers[j][3]=z[j];
            powers[j][4]=mul(z[j],z[j]);
        }
        for(int k=0;k<int(allowed.size());k++){
            auto& term=allowed[k];
            Word a=1;
            for(int j=0;j<3;j++)a=mul(a,powers[j][term.shift[j]+2]);
            for(int j=0;j<3;j++)data[k][j]=mul(plan.kernel[term.row][j],a);
        }
        for(int j=0;j<count;j++){
            array<Triple,3> small{};
            for(int k=0;k<draws;k++)for(int col=0;col<3;col++){
                auto& v=data[choice[j*draws+k][col]];
                for(int b=0;b<3;b++)small[col][b]=add(small[col][b],v[b]);
            }
            // Determinant up to a single, sample-independent permutation sign.
            values[sample][offset+j]=mul(mul(plan.product,scale),determinant(small));
        }
    };
    int attempts=0;
    for(int i=0;i<samples;){
        assert(++attempts<2*samples);
        Triple z;
        for(auto& v:z)v=generator()%(P-1)+1;
        if(!plan.solve(z))continue;
        evaluate(i,z,0,1);
        if(plan.soft){
            Word a=1;
            for(int k=0;k<3;k++)a=mul(a,power(z[k],int(P)-1+reflect[k]));
            for(Word& v:z)v=inverse(v);
            if(!plan.solve(z))continue;
            evaluate(i,z,count,a);
        }
        i++;
    }
    cout<<rank_mod(values)<<" "<<attempts<<" "<<allowed.size()<<"\n";
}
