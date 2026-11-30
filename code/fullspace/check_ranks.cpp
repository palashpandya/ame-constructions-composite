#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
void need(bool x,const char*s){if(!x)throw runtime_error(s);}
long long power(int a,int n){long long z=1;while(n--)z*=a;return z;}
int negative(int k,int n){int out=0,p=1;while(n--){out+=((3-k%3)%3)*p;k/=3;p*=3;}return out;}
int main(){try{
 string id;int n,bs,ns,nb,kernel,base,lu,best,complete,nc;long long covered;
 while(cin>>id>>n>>bs>>ns>>nb>>covered>>kernel>>base>>lu>>best>>complete>>nc){
  need(nb==1+(power(3,n)-1)/2,"sector count");need(covered==2*power(6,n),"real domain dimension");
  long long gain=0;set<int> corrected;
  for(int i=0;i<nc;i++){int k,m,a,b;cin>>k>>m>>a>>b;need(corrected.insert(k).second&&a>=b&&b>=0,"correction");need(m==(k==negative(k,n)?1:2),"correction multiplicity");gain+=m*(a-b);}
  need(base-gain==best&&best==kernel&&lu<=kernel,"summary bounds");
  if(complete){long long up=0,nf=0,dim=0;set<int> seen;
   for(int i=0;i<nb;i++){int k,sc,m,f,u;cin>>k>>sc>>m>>f>>u;need(seen.insert(k).second&&k<=negative(k,n),"sector representative");need(m==(k==negative(k,n)?1:2)&&sc==(m==1),"real sector multiplicity");int sum=0,sf=0;
    for(int j=0;j<ns;j++){int r;cin>>r;need(r>=0&&r<=bs,"rank range");sum+=bs-r;}
    for(int j=0;j<ns;j++){int x;cin>>x;need(x>=0&&x<=bs,"numerical nullity range");sf+=x;}
    need(sum==u&&sf==f&&u>=f,"block nullity");up+=m*u;nf+=m*f;dim+=m*bs*ns;
   }
   need(up==base&&nf==kernel&&dim==covered,"transcript aggregates");
  }
  need(bool(cin),"short input");cout<<id<<" "<<(complete?"TRANSCRIPT":"SUMMARY_ONLY")<<" kernel="<<kernel<<" modular_upper="<<best<<" LU="<<lu<<"\n";
 }
 }catch(exception&e){cerr<<"FAIL "<<e.what()<<"\n";return 1;}return 0;}
