// Verify all sets of six GSSG paths by bound-preserving Bernstein subdivision.
// Each integer encodes a power coefficient times a fixed positive scale,
// rounded with absolute error at most two. No floating-point arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "Run this certificate with assertions enabled"
#endif

using namespace std;
using I=__int128;
using Mask=uint32_t;
using Shape=array<int,3>;
constexpr Mask full=(Mask(1)<<28)-1;
constexpr int max_terms=729;
const Shape ordinary={9,8,6}, cone={9,9,9};

struct Form {
    Mask m;
    vector<I> a;
    explicit Form(Mask b,int n):m(b),a(n){}
    bool certified(I err) const{
        if(a.front()>err){
            for(I v:a)if(v<=err)return false;
            return true;
        }
        if(a.front()<-err){
            for(I v:a)if(v>=-err)return false;
            return true;
        }
        return false;
    }
};

I read(){
    string s;
    cin>>s;
    assert(cin && !s.empty() && s.size()<36);
    bool neg=s[0]=='-';
    I x=0;
    for(int k=int(neg);k<int(s.size());k++){
        assert('0'<=s[k] && s[k]<='9');
        x=x*10+(s[k]-'0');
    }
    assert(x<(I(1)<<97));
    return neg?-x:x;
}

int size3(Shape d){return d[0]*d[1]*d[2];}
int index3(Shape d,Shape u){
    for(int i=0;i<3;i++)assert(0<=u[i] && u[i]<d[i]);
    return (u[0]*d[1]+u[1])*d[2]+u[2];
}
int stride(Shape d,int j){
    int n=1;
    for(int i=j+1;i<3;i++)n*=d[i];
    return n;
}

constexpr int fac[]={1,1,2,6,24,120,720,5040,40320};

// Convert powers to degree-n Bernstein coefficients. The weights are
// choose(i,j)/choose(n,j) in [0,1]. With a common n! denominator and
// <=9 terms the next error bound is 9*err+1. Input magnitudes <2^97,
// intermediate sums throughout the three transforms < 2^(97+10+16).
void convert(Form& f,Shape d,int axis){
    int st=stride(d,axis),n=d[axis]-1;
    for(int k=0;k<size3(d);k+=st*(n+1))for(int t=k;t<k+st;t++){
        for(int i=n;i>=0;i--){
            I sum=0;
            for(int j=0;j<=i;j++){
                int weight=fac[i]*fac[n-j]/fac[i-j];
                sum+=weight*f.a[t+j*st];
            }
            f.a[t+i*st]=sum/fac[n];
        }
    }
}

void split(const Form& f,Shape d,int axis,Form& l,Form& r){
    int st=stride(d,axis),n=d[axis]-1;
    for(int k=0;k<size3(d);k+=st*(n+1))for(int t=k;t<k+st;t++){
        I a[9];
        for(int j=0;j<=n;j++)a[j]=f.a[t+j*st];
        for(int j=0;j<=n;j++){
            l.a[t+j*st]=a[0];
            r.a[t+(n-j)*st]=a[n-j];
            // Each midpoint increases the error by at most one.
            for(int i=0;i<n-j;i++)a[i]=(a[i]+a[i+1])/2;
        }
    }
}

int nodes=0,peak=0,charts=0;
void prove(vector<Form>& data,Shape d,Mask active,I err,int depth){
    peak=max(peak,depth);
    for(const auto& f:data)if((active&f.m) && f.certified(err))active&=~f.m;
    if(!active)return;
    if(depth>=84){
        cerr<<"unresolved "<<charts<<" "<<active<<"\n";
        assert(false);
    }
    ++nodes;
    assert(nodes<=200000);
    int axis=depth%3;
    vector<Form> l,r;
    l.reserve(data.size());r.reserve(data.size());
    for(const auto& f:data)if(active&f.m){
        l.emplace_back(f.m,size3(d));r.emplace_back(f.m,size3(d));
        split(f,d,axis,l.back(),r.back());
    }
    vector<Form>().swap(data);
    prove(l,d,active,err+d[axis]-1,depth+1);
    prove(r,d,active,err+d[axis]-1,depth+1);
}

int main(){
    array<Mask,56> cover;
    for(auto& x:cover){
        cin>>x;
        assert(x && x<=full && __builtin_popcount(x)==3);
    }
    for(int i=0;i<28;i++){
        int n=0;
        for(auto x:cover)if(x&(1u<<i))n++;
        assert(n==6);
    }
    for(int tag=0;tag<8;tag++){
        array<array<I,432>,56> B;
        for(auto& row:B)for(I& x:row)x=read();
        for(int k=0;k<(tag?1:3);k++)for(int sign=0;sign<4;sign++){
            Shape d=tag?ordinary:cone;
            vector<Form> polys;
            polys.reserve(112);
            for(int g=0;g<56;g++){
                int start=polys.size();
                polys.emplace_back(cover[g],size3(d));
                polys.emplace_back(cover[g],size3(d));
                for(int a=0;a<9;a++)for(int b=0;b<8;b++)for(int c=0;c<6;c++){
                    Shape h={a,b,c};
                    int n=a+b+c;
                    if(tag==0 && n<3)continue; // three independent translations
                    Shape y=tag?h:Shape{(n-4+(n%2))/2,h[(k+1)%3],h[(k+2)%3]};
                    int flip=n/2+((sign&1)?y[1]:0)+((sign&2)?y[2]:0);
                    I v=B[g][index3(ordinary,h)];
                    polys[start+(n%2)].a[index3(d,y)]=(flip%2)?-v:v;
                }
            }
            I err=2;
            for(int j=0;j<3;j++){
                for(auto& f:polys)convert(f,d,j);
                err=9*err+1;
            }
            prove(polys,d,full,err,0);
            charts++;
        }
        cerr<<"charts "<<charts<<" splits "<<nodes<<" depth "<<peak<<"\n";
    }
    assert(charts==40);
    cout<<charts<<" "<<nodes<<" "<<peak<<"\n";
}
