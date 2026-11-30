// g++ -O3 -std=c++17 indexed_vow_dp.cpp -o dp
// ./dp 64 1048576 nearest > sqisign_vow.csv
#include <bits/stdc++.h>
using namespace std;
struct Best {double work=INFINITY,b=0,width=0,N=0,P=0,w=0,cost=0; void put(double v,int p,double k,double n,double pp,double ww,double c){if(v<work){work=v;b=p;width=k;N=n;P=pp;w=ww;cost=c;}}};
struct Budget {double L,S; Best best[2][6];};
int main(int argc,char**argv){int h=argc>1?atoi(argv[1]):32, lim=argc>2?atoi(argv[2]):1048576;string mode=argc>3?argv[3]:"nearest"; if(h<1||lim<2)return 1;
 vector<bool> is(lim+1,true);is[0]=is[1]=false;for(int i=2;i<=lim/i;i++)if(is[i])for(int j=i*i;j<=lim;j+=i)is[j]=false;
 const vector<double> sizes={324+log2(3.),500+log2(27.),664+log2(17.)};
 int nx=ceil(h*((sizes.back()-1)/6+log2(lim)/2))+1,ny=2*nx;vector<double> f(nx+1),q(nx+1),r(nx+1),s(nx+1),k(nx+1),u(ny+1);f[0]=k[0]=u[0]=1;
 vector<Budget> B;for(size_t i=0;i<sizes.size();++i) B.push_back({sizes[i],80.+40.*i+log2(2*ceil(sizes[i]))});
 double db=0,layer=0;
 for(int p=2;p<=lim;p++)if(is[p]){double ell=p,l=log2(ell),a=max(1.,l),Q=ell*a*a*max(1.,log2(a)),R=Q/a,sq=ell*ell,rt=sqrt(ell);int d=mode=="floor"?floor(h*l):mode=="ceil"?ceil(h*l):llround(h*l); d=max(1,d);db+=sq;layer+=ell*Q/l;
 for(int j=nx;j>=d;j--){double t=f[j-d];q[j]+=q[j-d]+Q*t;r[j]+=r[j-d]+R*t;s[j]+=s[j-d]+sq*t;f[j]+=t;}
 for(int j=d;j<=nx;j++){double t=ell*f[j-d];q[j]+=ell*q[j-d]+Q*t;r[j]+=ell*r[j-d]+R*t;s[j]+=ell*s[j-d]+sq*t;f[j]+=t;k[j]+=k[j-d];}
 for(int j=d;j<=ny;j++)u[j]+=rt*u[j-d];
 double F=0,Qsum=0,Rsum=0,Ssum=0,K=0,U=0;int pos=-1,upos=-1;
 for(double L:sizes){double x=(L-1)/6.+l/2.;int ix=min(nx,int(floor(h*x+1e-9))),iy=min(ny,int(floor(h*2*x+1e-9))),ic=min(ny,int(floor(h*(2*x-l)+1e-9)));while(pos<ix){++pos;F+=f[pos];Qsum+=q[pos];Rsum+=r[pos];Ssum+=s[pos];K+=k[pos];}
 while(upos<ic){++upos;U+=u[upos];}double Uc=U;while(upos<iy){++upos;U+=u[upos];}double Uo=U;
 double Fx=F,Kx=K,Qx=Qsum,Rx=Rsum,Sx=Ssum;
 if(p<=3){ // Direct finite enumeration removes rounding at the two smallest cutoffs.
   Fx=Kx=Qx=Rx=Sx=Uc=Uo=0;
   double l3=log2(3.),Q3=3*l3*l3*max(1.,log2(l3));
   for(int c=0;c<=(p==3?int(2*x/l3):0);c++)for(int a=0;a+c*l3<=2*x+1e-10;a++){
     double z=a+c*l3, n=exp2(z), psi=n*(a?1.5:1.)*(c?4./3.:1.);
     Uo+=sqrt(n); if(z<=2*x-l+1e-10)Uc+=sqrt(n);
     if(z<=x+1e-10){Fx+=psi;Kx++;Qx+=psi*(2*a+c*Q3);Rx+=psi*(2*a+c*Q3/l3);Sx+=psi*(4*a+9*c);}
   }
   if(p==2)Uc=Uo=(pow(sqrt(2.),2*floor(x+1e-9)+1)-1)/(sqrt(2.)-1);
 }
 double N=log2(Fx),idx=Kx*(ceil(x)+max(1.,ceil(N))+2),reserve=L*db+idx,root=Qx/Fx,sel=Rx/Fx,sp=Sx/Fx,coarse=3*(sq+L*Q)*x,avg=3*(sp+L*root),base=3*(1+L)*root,idxavg=3*(sp+L*sel),idxbase=3*(root+L*sel),lp[2]={min(0.,log2(Uo)+(log2(12.)-L)/2),min(0.,log2(Uc)+(log2(12.)-L)/2)};
 for(auto &z:B)if(z.L==L){
 const double list_memory=L*db+Fx*(2*L+N+x);
 if(list_memory<=exp2(z.S)){
   const double list_degree=Fx+ell;
   const double a_list=max(1.,log2(list_degree));
   const double work=3*((Fx+ell*sq*x)*a_list*a_list*max(1.,log2(a_list))
                    +Fx*Q/ell*(L+l));
   for(int m=0;m<2;++m)
     z.best[m][5].put(15.88+log2(work)-lp[m],p,0,N,lp[m],0,log2(work));
 }
 double rem=exp2(z.S)-reserve,record=2*N+L;if(rem<record)continue;double w=min(Fx/64,rem/record),lw=log2(w);if(w<1)continue;double common=15.88+log2(2.5)+1.5*N-.5*lw;
 for(int m=0;m<2;m++){z.best[m][0].put(common-lp[m]+log2(coarse),p,0,N,lp[m],lw,log2(coarse));for(int t=1;t<3;t++)z.best[m][t].put(common-lp[m]+log2(avg),p,0,N,lp[m],lw,log2(avg));for(int t=3;t<5;t++)z.best[m][t].put(common-lp[m]+log2(idxavg),p,0,N,lp[m],lw,log2(idxavg));}
 if(p==2)continue;double maxwidth=2*l;
 for(int i=0;i<=int(maxwidth/2+.5);i++){double j=min(2.*i+1,maxwidth);double W=exp2(j),R=exp2(z.S)-reserve-8.*L*(W+sq);if(R<=0)continue;double bw=min(Fx/64,R/record);if(bw<64*W)continue;double cost=base+3*x*layer*(1/W+1/sqrt(Fx*bw)),blw=log2(bw),v=15.88+log2(2.5)+1.5*N-.5*blw+log2(cost);double icost=idxbase+3*x*layer*(1/W+1/sqrt(Fx*bw)),iv=15.88+log2(2.5)+1.5*N-.5*blw+log2(icost);for(int m=0;m<2;m++){z.best[m][2].put(v-lp[m],p,j,N,lp[m],blw,log2(cost));z.best[m][4].put(iv-lp[m],p,j,N,lp[m],blw,log2(icost));}}
 }
 }
 }
 cout<<"L2,log2S,mode,method,b,log2width,log2work,log2N,log2P,log2w,log2cost\n"<<setprecision(12);for(auto &z:B)for(int m=0;m<2;m++)for(int t=0;t<6;t++){auto v=z.best[m][t];cout<<z.L<<','<<z.S<<','<<(m?"conservative":"optimistic")<<','<<vector<string>{"coarse","averaged","batched","indexed","batched_indexed","full_list"}[t]<<','<<v.b<<','<<v.width<<','<<v.work<<','<<v.N<<','<<v.P<<','<<v.w<<','<<v.cost<<'\n';}
 // HyperSolver's extrapolated work does not use the DP memory budget.
 for(double L:sizes){
   const double work=15.88+log2(3.67)+L/2;
   cout<<L<<",,extrapolated,hypersolver,,,"<<work<<",,,,"<<'\n';
 }

}
