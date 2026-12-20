// Exact product and range certificates for the matched Ge--Se cells.
// Floating point proposes multipliers and selects subdivision axes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "Assertions are required"
#endif
using namespace std;
using L=int64_t;
using I=__int128_t;
constexpr L D=10000000000000000LL, PLAIN=100000000000LL, AUX=1000000000000000LL;
constexpr L MILLION=1000000;
I ab(I v){return v<0?-v:v;}
I ceildiv(I x,I y){assert(x>=0 && y>0);return x/y+(x%y!=0);}
L root(I n) {
    L lo=0,hi=4000000000000000000LL;
    assert(0<=n && n<=I(hi)*hi);
    while(lo<hi) {
        L mid=(lo+hi)/2;
        if(I(mid)*mid<n)lo=mid+1;
        else hi=mid;
    }
    return lo;
}
struct Term{int j,h;L x;};
using Poly=array<vector<L>,12>;
using Block=array<vector<L>,8>;

int exponent(int h){return 9*(h/4)+3*((h/2)%2)+h%2;}
int weight(int a){return 1+a/9+(a/3)%3+a%3;}
struct Witness{
    int m,n,p,q,N;
    vector<vector<Term>> rows;
    Poly J;
    Block H;
    vector<L> K;
    void read(){
        int count;
        assert(cin>>m>>n>>p>>q>>count);
        assert(m==n+3 && m+q==n+p);
        assert((m==1113 && p==10 && q==7)||(m==849 && p==9 && q==6));
        N=m+q;
        rows.resize(N);
        vector<I> sums(N);
        for(int k=0;k<count;k++){
            int i,j,h;L x;
            assert(cin>>i>>j>>h>>x);
            assert(0<=i && i<N && 0<=j && j<N && 0<=h && h<8);
            sums[i]+=ab(x);
            assert(sums[i]<=I(2)*1000000000000000000LL);
            rows[i].push_back({j,h,x});
        }
        assert(cin.get()=='\n');
        for(auto& X:J){
            X.resize(N*N);
            assert(cin.read(reinterpret_cast<char*>(X.data()),N*N*sizeof(L)));
            for(auto x:X)assert(ab(x)<=I(5)*1000000000000000000LL);
        }
        assert(cin.peek()==EOF);
    }
    void product(){
        // Weight 1+total degree. All products have x-degree <=3, y,z <=2.
        // Each product coefficient is bounded by the input row sum limit
        // times the largest inverse entry. Check every residual before
        // it enters the weighted sum.
        K.resize(N*N);
        vector<I> residual(36*N);
        I k2=0;
        for(int i=0;i<N;i++){
            fill(residual.begin(),residual.end(),0);
            residual[i]=-I(D)*(i<m?PLAIN:AUX);
            for(auto t:rows[i])for(int h=0;h<12;h++){
                auto src=&J[h][N*t.j];
                auto dst=&residual[N*(exponent(h)+exponent(t.h))];
                for(int j=0;j<N;j++)dst[j]+=I(t.x)*src[j];
            }
            for(int j=0;j<N;j++){
                I x=0;
                for(int a=0;a<36;a++){
                    I t=ab(residual[N*a+j]);
                    assert(t<=I(D)*AUX);
                    x+=weight(a)*t;
                }
                I value=ceildiv(x,I(D/AUX)*(j<m?PLAIN:AUX));
                assert(value<=AUX);
                K[i*N+j]=L(value);
                k2+=value*value;
            }
        }
        cerr<<"weighted error / 1e15 "<<root(k2)<<"\n";
        assert(root(k2)<AUX/1000);
    }
    void bounds(){
        vector<L> w(N,0),v(N,0);
        for(int k=0;k<10;k++){
            for(int i=0;i<N;i++){
                I y=0;
                for(int j=0;j<N;j++)y+=I(K[i*N+j])*(w[j]+(j>=m?AUX:0));
                I b=ceildiv(y,AUX);
                assert(b<AUX);
                if(k==9)assert(b<=w[i]);
                v[i]=L(b)+2;
            }
            if(k!=9)w.swap(v);
        }
        I f=0,fy=0,fb=0,fbw=0,err=0,tail=0,total=0;
        for(auto& h:H)h.resize(p*q);
        for(int i=0;i<N;i++){
            I e=0;
            for(int j=0;j<N;j++){
                I s=0,t=0;
                for(int h=0;h<12;h++){
                    I x=ab(J[h][N*i+j]);
                    s+=x; t+=x*weight(exponent(h));
                }
                L den=(j<m?PLAIN:AUX)/MILLION;
                I a=ceildiv(s,den),b=ceildiv(t,den);
                assert(b<=I(1000000000000000LL));
                f+=a*a;
                if(j>=m){fb+=a*a;fbw+=b*b;}
                e+=b*w[j];
                if(i<n)continue;
                fy+=a*a;
                if(j<m)continue;
                int k=(i-n)*q+(j-m);
                I z=0;
                for(int h=0;h<8;h++){
                    L value=J[h][N*i+j];
                    assert(ab(value)<=2*AUX);
                    H[h][k]=value; z+=value;
                }
                I y=0;
                if(q==6 && j>=m+3){
                    assert(ab(z)<AUX);
                    H[0][k]-=L(z);
                    y=ab(z);
                }
                for(int h=8;h<12;h++)y+=weight(exponent(h))*ab(J[h][N*i+j]);
                assert(y<=AUX);
                tail+=y*y;
            }
            e=ceildiv(e,MILLION);
            assert(e<=AUX);
            total+=e*e;
            if(i>=n)err+=e*e;
        }
        assert(root(err)+root(tail)<=AUX/1000000);
        assert(root(total)<AUX);
        if(q==7){
            assert(root(f)<=I(59000000)*MILLION);
            assert(root(fy)<=I(4900)*MILLION);
            assert(root(fb)<=I(49000)*MILLION);
        }else{
            assert(root(f)<=I(3900000)*MILLION);
            assert(root(fy)<=I(59000)*MILLION);
            assert(root(fb)<=I(799)*MILLION);
            assert(root(fbw)<=I(2499)*MILLION);
        }
        cerr<<"full,y,b,bw / 1e6 "<<root(f)<<" "<<root(fy)<<" "<<root(fb)<<" "<<root(fbw)
            <<" error,tail,total / 1e15 "<<root(err)<<" "<<root(tail)<<" "<<root(total)<<"\n";
    }
};
// Bernstein control points of complex matrix polynomials in three real variables.
constexpr L DEN=3*AUX;
using Z=complex<double>;
struct Gaussian{L x,y;};
using Mat=array<Gaussian,70>;
using Coeff=vector<Mat>;
Gaussian half(Gaussian a,Gaussian b){return {(a.x+b.x)/2,(a.y+b.y)/2};}
Z approx(Gaussian a){return Z(double(a.x)/DEN,double(a.y)/DEN);}
struct Cubes{
    int p,q,len;
    const Block& H;
    Cubes(const Witness& w):p(w.p),q(w.q),len(p*q),H(w.H){}
    int nodes=0,leaves=0,deep=0;
    Coeff initial(int sign,int axis){
        bool origin=(q==6 && !sign);
        Coeff controls(origin?16:8);
        for(int k=0;k<len;k++){
            I coeff[8]={};
            for(int a=0;a<8;a++)for(int h=0;h<8;h++){
                int bits=__builtin_popcount(unsigned(sign&h))
                         +__builtin_popcount(unsigned(a&(~h)));
                coeff[a]+=(bits&1)?-I(H[h][k]):I(H[h][k]);
            }
            for(int j=0;j<int(controls.size());j++){
                I x=0,y=0;
                for(int a=0;a<8;a++){
                    int degree=__builtin_popcount(unsigned(a));
                    I u=coeff[a];
                    if(!origin){
                        if(__builtin_popcount(unsigned(a&(~j)))&1)u=-u;
                        u*=3;
                    }else{
                        // Set t_axis=s, the other t's to s u and s v.
                        // Last three columns vanish at the origin.
                        int power=degree-(k%q>=3);
                        if(power<0){assert(!u);continue;}
                        int h=0;
                        for(int b=0;b<3;b++)if(b!=axis){
                            if((a&(1<<b)) && !(j&(1<<h)))u=-u;
                            h++;
                        }
                        // Cubic Bernstein coefficients of s^power, times 3.
                        int index=j/4;
                        if(index<2 && (power&1))u=-u;
                        u*=(index==1||index==2)?(3-2*power):3;
                    }
                    if(degree>=2)u=-u;
                    if(degree&1)y+=u;else x+=u;
                }
                assert(ab(x)<I(1)*1000000000000000000LL);
                assert(ab(y)<I(1)*1000000000000000000LL);
                controls[j][k]={L(x),L(y)};
            }
        }
        return controls;
    }
    // Independent interpolation check. Direct substitution at the eight
    // corners, or at four nonzero radial values and four transverse corners,
    // determines a polynomial of the asserted multidegree uniquely.
    void check_initial(const Coeff& Q,int sign,int axis){
        bool origin=(q==6 && !sign);
        for(int s:{-2,-1,1,2}) {
            if(!origin && s!=2)continue;
            for(int mask=0;mask<(origin?4:8);mask++){
                int t[3],bit=0;
                for(int i=0;i<3;i++){
                    if(origin && i==axis)t[i]=s;
                    else t[i]=((mask>>bit++)&1)?s:-s;
                }
                L W[4]={1,3,3,1};
                if(origin)for(int j=0;j<4;j++)
                    for(int a=0;a<3;a++)W[j]*=a<j?(2+s):(2-s);
                for(int k=0;k<len;k++) {
                    I x=0,y=0;
                    for(int h=0;h<8;h++){
                        I u=H[h][k],v=0;
                        for(int a=0;a<3;a++){
                            int b=(h>>a)&1;
                            int r=b && ((sign>>a)&1) ? -1:1;
                            int w=(2*b-1)*t[a];
                            I z=r*(2*u-w*v);
                            v=r*(2*v+w*u);u=z;
                        }
                        x+=u;y+=v;
                    }
                    I ax=0,ay=0;
                    for(int j=0;j<(origin?4:1);j++){
                        ax+=I(W[j])*Q[mask+4*j][k].x;
                        ay+=I(W[j])*Q[mask+4*j][k].y;
                    }
                    int a=8,b=origin?3*64:3;
                    if(origin && k%q>=3){a*=s;b*=2;}
                    assert(a*ax==b*x && a*ay==b*y);
                }
            }
        }
    }
    pair<Coeff,Coeff> split(const Coeff& Q,int axis){
        Coeff A(Q.size()),B(Q.size());
        int step=1<<axis;
        for(int i=0;i<int(Q.size());i++) {
            if(axis==2 && Q.size()==16){
                if(i>=4)continue;
                for(int k=0;k<len;k++){
                    auto a=Q[i][k],b=Q[4+i][k],c=Q[8+i][k],d=Q[12+i][k];
                    auto f=half(a,b),g=half(b,c),h=half(c,d);
                    auto v=half(f,g),w=half(g,h),z=half(v,w);
                    A[i][k]=a; A[i+4][k]=f; A[i+8][k]=v; A[i+12][k]=z;
                    B[i][k]=z; B[i+4][k]=w; B[i+8][k]=h; B[i+12][k]=d;
                }
            }else if(!(i&step)){
                for(int k=0;k<len;k++){
                    A[i][k]=Q[i][k];B[i+step][k]=Q[i+step][k];
                    A[i+step][k]=B[i][k]=half(Q[i][k],Q[i+step][k]);
                }
            }
        }
        return {std::move(A),std::move(B)};
    }
    // Floating point proposes an arbitrary fixed left multiplier Y.
    bool left(const Coeff& Q,Mat& Y,L& cap){
        Z A[10][7]={},G[7][17]={};
        for(int k=0;k<int(Q.size());k++){
            double w=Q.size()==8 ? 1./8. : (k>=4 && k<12 ? 3./32. : 1./32.);
            for(int i=0;i<p;i++)for(int j=0;j<q;j++)A[i][j]+=w*approx(Q[k][i*q+j]);
        }
        for(int i=0;i<q;i++)for(int k=0;k<p;k++){
            for(int j=0;j<q;j++)G[i][j]+=conj(A[k][i])*A[k][j];
            G[i][q+k]=conj(A[k][i]);
        }
        for(int k=0;k<q;k++){
            Z x=G[k][k]; if(!(abs(x)>1e-14))return false;
            for(int j=k+1;j<p+q;j++)G[k][j]/=x;
            for(int i=0;i<q;i++)if(i!=k){
                Z a=G[i][k];
                for(int j=k+1;j<p+q;j++)G[i][j]-=a*G[k][j];
            }
        }
        I yy=0;
        for(int i=0;i<q;i++)for(int j=0;j<p;j++){
            Z z=G[i][q+j];
            if(!(abs(z)<1000))return false;
            L x=llround(z.real()*MILLION),y=llround(z.imag()*MILLION);
            Y[i*p+j]={x,y};
            yy+=I(x)*x+I(y)*y;
        }
        cap=990000-L(ceildiv(I(32)*root(yy),10000));
        return cap>0;
    }
    int accept(const Coeff& Q,int depth){
        Mat Y;
        L cap;
        if(!left(Q,Y,cap))return depth%3;
        // Each entry is divided by DEN, rounding outwards. Compare the
        // Frobenius bound plus 0.0032 times ||Y||_F with 0.99.
        bool ok=true;
        Z E[16][49];
        for(int k=0;k<int(Q.size());k++){
            I norm2=0;
            for(int i=0;i<q;i++)for(int j=0;j<q;j++){
                I x=i==j?-I(MILLION)*DEN:0, y=0;
                for(int a=0;a<p;a++){
                    auto l=Y[i*p+a],r=Q[k][a*q+j];
                    x+=I(l.x)*r.x-I(l.y)*r.y;
                    y+=I(l.x)*r.y+I(l.y)*r.x;
                }
                E[k][i*q+j]=Z(double(x),double(y));
                I u=ceildiv(ab(x),DEN),v=ceildiv(ab(y),DEN);
                norm2+=u*u+v*v;
            }
            if(norm2>I(cap)*cap)ok=false;
        }
        if(ok)return -1;
        int axis=0;
        double top=-1;
        for(int a=0;a<3;a++){
            int jump=(a==2 && Q.size()==16)?12:(1<<a);
            double score=0;
            for(int k=0;k<int(Q.size());k++)if(!(k&jump)){
                double val=0;
                for(int j=0;j<q*q;j++)val+=norm(E[k][j]-E[k+jump][j]);
                score=max(score,val);
            }
            if(score>top)top=score,axis=a;
        }
        return axis;
    }
    void run(const Coeff& Q,int depth=0){
        ++nodes;
        assert(nodes<3000000 && depth<=60);
        deep=max(depth,deep);
        int axis=accept(Q,depth);
        if(axis<0){++leaves;return;}
        auto parts=split(Q,axis);
        run(parts.first,depth+1);
        run(parts.second,depth+1);
    }
    void solve(){
        for(int sign=0;sign<8;sign++)for(int axis=0;axis<((q==6&&!sign)?3:1);axis++){
            auto Q=initial(sign,axis);
            check_initial(Q,sign,axis);
            run(Q);
        }
        cout<<leaves<<" "<<deep<<"\n";
    }
};

int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    Witness proof;
    proof.read();proof.product();proof.bounds();
    Cubes boxes(proof);
    boxes.solve();
}
