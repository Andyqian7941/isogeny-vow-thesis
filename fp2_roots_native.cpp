#include <vector>
#include <random>
#include <cstdint>
#include <algorithm>
#include <stdexcept>
using U=uint64_t;using W=__uint128_t;
struct F{U a,b; bool operator==(const F&o)const{return a==o.a&&b==o.b;}};using P=std::vector<F>;
struct Solver{
 U p; std::mt19937_64 rng; F Z{0,0},O{1,0}; Solver(U p):p(p),rng(p^12345){}
 U am(U a,U b){U x=a+b;return x>=p?x-p:x;} U sm(U a,U b){return a>=b?a-b:a+p-b;} U mm(U a,U b){return (W(a)*b)%p;}
 U pm(U a,U e){U r=1;while(e){if(e&1)r=mm(r,a);e>>=1;if(e)a=mm(a,a);}return r;}
 F add(F a,F b){return {am(a.a,b.a),am(a.b,b.b)};} F sub(F a,F b){return {sm(a.a,b.a),sm(a.b,b.b)};}
 F mul(F a,F b){return {sm(mm(a.a,b.a),mm(a.b,b.b)),am(mm(a.a,b.b),mm(a.b,b.a))};}
 F inv(F a){if(a==O)return O;U d=am(mm(a.a,a.a),mm(a.b,a.b));if(!d)throw 1;d=pm(d,p-2);return {mm(a.a,d),sm(0,mm(a.b,d))};}
 void trim(P&a){while(!a.empty()&&a.back()==Z)a.pop_back();}
 std::pair<P,P> div(P a,const P&b){P q(a.size()>=b.size()?a.size()-b.size()+1:0,Z);F ib=inv(b.back());while(a.size()>=b.size()){size_t k=a.size()-b.size();F z=mul(a.back(),ib);q[k]=z;for(size_t i=0;i<b.size();i++)a[k+i]=sub(a[k+i],mul(z,b[i]));trim(a);}trim(q);return {q,a};}
 P gcd(P a,P b){while(!b.empty()){P r=div(a,b).second;a=std::move(b);b=std::move(r);}return a;}
 P prod(const P&a,const P&b,const P&f){if(a.empty()||b.empty())return {};P c(a.size()+b.size()-1,Z);for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));trim(c);return div(c,f).second;}
 P power(P a,W k,const P&f){P r{O};while(k){if(k&1)r=prod(r,a,f);k>>=1;if(k)a=prod(a,a,f);}return r;}
 bool sq(U a,U&x){x=pm(a,(p+1)/4);return mm(x,x)==a;}
 F sqrt2(F a){U x,n;if(!a.b){if(sq(a.a,x))return {x,0};if(sq(sm(0,a.a),x))return {0,x};}else if(sq(am(mm(a.a,a.a),mm(a.b,a.b)),n)){for(U t:{n,sm(0,n)})if(sq(mm(am(a.a,t),(p+1)/2),x)&&x)return {x,mm(a.b,pm(am(x,x),p-2))};}throw 2;}
 P roots(P f){F norm=inv(f.back());for(auto &a:f)a=mul(a,norm);size_t n=f.size()-1;if(n==1)return {sub(Z,f[0])};if(n==2){F d=sqrt2(sub(mul(f[1],f[1]),mul(F{4,0},f[0]))),z=F{(p+1)/2,0};return {mul(sub(d,f[1]),z),mul(sub(sub(Z,d),f[1]),z)};}P der;for(size_t i=1;i<f.size();i++)der.push_back(mul(F{U(i),0},f[i]));trim(der);P d=gcd(f,der);if(d.size()>1&&d.size()<f.size())return split(f,d);for(int t=0;t<128;t++){P h=power(P{F{rng()%p,rng()%p},O},(W(p)*p-1)/2,f);if(h.empty())continue;h[0]=sub(h[0],O);trim(h);d=gcd(f,h);if(d.size()>1&&d.size()<f.size())return split(f,d);}throw 3;}
 P split(const P&f,const P&d){auto qr=div(f,d);if(!qr.second.empty())throw 4;auto a=roots(d),b=roots(qr.first);a.insert(a.end(),b.begin(),b.end());return a;}
};
extern "C" int fp2_roots(U p,int n,const U*in,U*out){try{Solver s(p);P f;for(int i=0;i<=n;i++)f.push_back({in[2*i],in[2*i+1]});auto r=s.roots(f);if(r.size()!=size_t(n))return -1;P product{s.O};for(int i=0;i<n;i++){P next(product.size()+1,s.Z);for(size_t k=0;k<product.size();k++){next[k]=s.sub(next[k],s.mul(product[k],r[i]));next[k+1]=s.add(next[k+1],product[k]);}product=std::move(next);out[2*i]=r[i].a;out[2*i+1]=r[i].b;}for(int i=0;i<=n;i++)if(!(s.mul(product[i],f.back())==f[i]))return -2;return n;}catch(...){return -3;}}
