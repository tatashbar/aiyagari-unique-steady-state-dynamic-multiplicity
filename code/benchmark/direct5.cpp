#include<bits/stdc++.h>
#include<cassert>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
// Integer interval proof for curvature five. Compile with signed overflow checks.
using D=long long;
using W=__int128_t;
const D L=10000000000LL,INF=4000000000000000000LL;
D down(W a,W b=L){assert(b>0);W w=a/b-(a%b<0);assert(w<INF&&w>-INF);return D(w);}
D up(W a,W b=L){return -down(-a,b);}
struct I{D l,u;I(D a=0):l(a*L),u(a*L){} I(D a,D b):l(a),u(b){assert(a<=b);} };
I pt(D a){return {a,a};}
I operator+(I a,I b){return {a.l+b.l,a.u+b.u};}
I operator-(I a,I b){return {a.l-b.u,a.u-b.l};}
I operator*(I a,I b){auto x=minmax({W(a.l)*b.l,W(a.l)*b.u,W(a.u)*b.l,W(a.u)*b.u});return {down(x.first),up(x.second)};}
I operator/(I a,I b){assert(b.l>0);return {down(W(a.l)*L,a.l<0?b.l:b.u),up(W(a.u)*L,a.u<0?b.u:b.l)};}
I get(){D l,h;cin>>l>>h;assert(cin);return {down(l,10000),up(h,10000)};}
D low(I a,int s){return s==1?a.l:-a.u;}
D high(I a,int s){return s==1?a.u:-a.l;}
W sq(D a){return W(a)*a;}
D val1(D a,D b,W c,D x,D y){
 // c has denominator L^2. The interval variable and a,b have denominator L.
 if(a>0&&2*W(a)*x<=-W(b)*L&&(y==INF||2*W(a)*y>=-W(b)*L))
   return down(c)-up(sq(b),4*a);
 W ans=(W(b)+down(W(a)*x))*x+c;
 if(y!=INF)ans=min<W>(ans,(W(b)+down(W(a)*y))*y+c);
 if(ans>=0)return 0;
 return down(ans);
}
D minQ(D A,D B,D C,D D1,D E,D F,D x,D X,D y,D Y){
 D ans=0;
 if(x>X||y>Y)return 0;
 assert(x>=0&&y>=0&&A>0);
 W det=4*W(A)*C-sq(B);
 assert((X!=INF&&Y!=INF)||det>0);
 for(auto a:{x,X})if(a!=INF)ans=min(ans,val1(C,E+down(W(B)*a),W(F)*L+W(a)*(D1+down(W(A)*a)),y,Y));
 for(auto b:{y,Y})if(b!=INF)ans=min(ans,val1(A,D1+down(W(B)*b),W(F)*L+W(b)*(E+down(W(C)*b)),x,X));
 if(det>0){
   W n1=W(B)*E-2*W(C)*D1,n2=W(B)*D1-2*W(A)*E;
   if(n1*L>=det*x&&(X==INF||n1*L<=det*X)&&n2*L>=det*y&&(Y==INF||n2*L<=det*Y))
     ans=min(ans,F+down(n1*D1+n2*E,2*det));
 }
 return ans;
}
struct Price{I v,f,e,r,gain,T[5];};
struct State{I b,c,l,U,H,V,theta,P[14][5];};
I k,h;
struct Test{
 Price p;State s;
 I M,scale,VV,kU,sqR,mM,T[5];
 int i;D best=0;
 bool neg;
 I v;
 Test(Price p,State s,int i):p(p),s(s),i(i){
   M=p.f*s.l-p.e*s.b;
   scale=s.H/(s.c*s.c*s.c*s.c*s.c*s.c*p.gain);
   VV=h*p.e*s.c*s.V;
   kU=k*s.U;sqR=p.r*p.r;mM=M*M;
   for(int j=0;j<5;j++)T[j]=k*h*s.theta*p.T[j];
   neg=p.v.u<=0; v=neg?I(0)-p.v:p.v;
 }
 D eval(D l,D u,bool inv){
  // t=1/d when d>=1. Variables z=y min(1,1/d)/|v|, q=X min(1,1/d)/|v|.
  I t(l,u),o(1),t2=t*t,t3=t2*t,t4=t3*t,t5=t4*t,den=o+t+t2+t3+t4;
  I z=inv?o-t:t-o,d=inv?t:o;
  I Z=s.c*z;
  I cmax=(inv?s.c:t*s.c);
  I upper=(cmax-d*pt(i?9290000000:7690000000))/pt(325000000);
  I upper2=(cmax-d*pt(i?9290000000:7690000000))/pt(325000000);
  I x=I(0)-s.b*d;
  I Xlow=(cmax-s.l*(o+p.v*p.f)*d)/p.r;
  D xx=x.l+max(0LL,Xlow.l),yy=x.u+max(upper.u,upper2.u);
  if(xx>yy)return 0;
  I X(xx,yy);
  D zl=max(0LL,down(W(L)*low(Z,inv?1:-1),v.u)),zh=v.l==0?INF:up(W(L)*high(Z,inv?1:-1),v.l);
  I coef=inv?o/den:t5/den;
  I A1=inv?t4:o,A3=t2,A4=inv?t:t3,A5=inv?o:t4;
  auto avg=[&](I* a){
    I m=a[1];return m+(A1*(a[0]-m)+A3*(a[2]-m)+A4*(a[3]-m)+A5*(a[4]-m))/den;
  };
  I K=kU*pt(min(avg(s.P[cmax.u*100<=d.l*81?11:cmax.u*100<=d.l*82?12:cmax.u*100<=d.l*84?7:cmax.u*100<=d.l*86?13:cmax.u*100<=d.l*91?8:cmax.u*100<=d.l*100?9:cmax.u*100<=d.l*110?10:cmax.u*100<=d.l*135?2:cmax.u*100<=d.l*200?5:cmax.u*100<=d.l*440?6:0]).l,avg(s.P[cmax.l*100>=d.u*115?4:cmax.l*100>=d.u*102?3:1]).l));
  assert(K.l>0);
  I A=s.U+K,B=p.r*(h-s.U-I(2)*K),C=K*sqR-avg(T);
  I D1=(s.U+I(2)*K)*M*d,E=I(2)*K*p.r*M*d+VV*coef;
  I F=K*mM*d*d;
  if(!i&&s.b.l==0){
   I pen=VV*coef/p.r;
   E=I(2)*K*p.r*M*d;
   D1=D1-pen;
   F=F-pen*M*d;
  }
  D res=0;int sz=inv?1:-1,sv=neg?-1:1;
  for(int sx:{-1,1}){
   D xl=low(X,sx),xu=high(X,sx);
   if(xu<0)continue;
   xl=max(0LL,down(W(xl)*L,v.u));xu=v.l==0?INF:up(W(xu)*L,v.l);
   if(v.l==0&&4*W(A.l)*C.l<=max(sq(B.l),sq(B.u))){
     D ma=high(X,sx),Y=low(Z,sz);
     if(Y<L/100)return INF;
     I invz=I(0,up(W(L)*v.u,Y));
     D ratio=up(W(L)*ma,Y);
     D aa=(A+I(-1)*D1*invz*I(sz*sv)+F*invz*invz).l;
     D bb=(B*I(sz*sx)+E*invz*I(sx*sv)).l;
     if(val1(C.l,bb,W(aa)*L,0,ratio)<0){return INF;}
     continue;
   }
   D val=minQ(A.l,low(B,sz*sx),C.l,low(D1,-sz*sv),low(E,sx*sv),F.l,zl,zh,xl,xu);
   res=max(res,-val);
  }
  if(!res)return 0;
  if(inv&&l==0)return INF;
  return (pt(res)*scale*(inv?den/t:den/t5)).u;
 }
 void visit(D l,D u,bool inv,int n){
  D bound=eval(l,u,inv);
  if(bound<=best)return;
  if(n>0 && bound>best+best/200+L/1000){
   D x=(l+u)/2;
   visit(x,u,inv,n-1);visit(l,x,inv,n-1);
   return;
  }
  if(bound==INF)cerr<<"unbounded "<<s.b.l<<" "<<i<<" "<<v.l<<" "<<l<<" "<<u<<endl;assert(bound<INF);best=bound;
 }
 D run(int n){
  for(bool inv:{false,true})visit(inv?0:L/8,L,inv,n);
  
  return best;
 }
};
int main(){
 int n,m;cin>>n>>m;k=get();h=get();
 vector<Price> ps(m);
 for(auto&p:ps){p.v=get();p.f=get();p.e=get();p.r=get();p.gain=get();for(auto&t:p.T)t=get();}
 for(int j=0;j<2*n;j++){
  State s;s.b=get();s.c=get();s.l=get();s.U=get();s.H=get();s.V=get();s.theta=get();
  for(auto&row:s.P)for(auto&a:row)a=get();
  for(auto&p:ps){Test t(p,s,j/n);D x=t.run(13);cout<<x<<' ';}
  cout<<"\n";
 }
}
