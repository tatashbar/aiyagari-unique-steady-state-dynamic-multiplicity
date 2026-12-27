#include<iostream>
#include<cstdint>
#include<vector>
#include<string>
#include<algorithm>
using namespace std;
using I=__int128;
string str(I x){
 if(x<0)return "-"+str(-x);
 if(x<10)return string(1,'0'+int(x));
 return str(x/10)+char('0'+int(x%10));
}
int main(){
 int n,sign;
 ios_base::sync_with_stdio(false);
 cin>>n>>sign;
 vector<I> a(n+2),b(n+2);
 vector<int> u(n),v(n);
 for(auto&x:u){cin>>x;if(x==-1)x=n+1;}
 for(auto&x:v){cin>>x;if(x==-1)x=n+1;}
 a[n+1]=b[n+1]=I(500000000000000000LL)*10000;
 for(int it=1;it<10000;++it){
  for(int j=n-1;j>=0;--j)a[j]=(a[u[j]]*9+b[v[j]])/10+sign*50;
  for(int j=0;j<n;++j)b[j]=(a[u[j]]+b[v[j]]*9)/10+sign*50;
  if(it%4==0){
   bool ok=true;
   for(int j=0;j<n;++j)if(sign*(10*a[j]-9*a[u[j]]-b[v[j]])<=0||sign*(10*b[j]-a[u[j]]-9*b[v[j]])<=0){ok=false;break;}
   if(ok){
    cerr<<"iterations "<<it<<"\n";
    for(int j=0;j<n;++j)cout<<str(a[j])<<" "<<str(b[j])<<"\n";
    return 0;
   }
  }
 }
 return 1;
}
