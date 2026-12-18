#include<bits/stdc++.h>
using namespace std;
using K=bitset<136>;
using V=array<int,34>;
int main(int argc,char**argv){
 int n=atoi(argv[1]),b=atoi(argv[2]),h=n==15?3:2,p=n==15?5:3,r=14;
 vector<K>B(b*n+h);vector<V>T(16);
 for(auto&v:B)for(int j=0;j<2*b*n;j++){int z;assert(cin>>z&&(z==0||z==1));v[j]=z;}
 for(auto&v:T)for(int j=0;j<2*n;j++)assert(cin>>v[j]&&v[j]>=0&&v[j]<p);
 for(int i=0;i<b*n;i++)for(int j=0;j<b*n;j++)
 assert((((B[i]>>(b*n))&B[j]).count()+((B[j]>>(b*n))&B[i]).count())%2==0);
 for(int i=0;i<16;i++)for(int j=0;j<i;j++){
 int w=0;for(int a=0;a<n;a++)w+=T[i][a]*T[j][a+n]-T[j][a]*T[i][a+n];assert(bool(w%p)==(j==14));}
 int count=0,x=0,y=0;
 for(unsigned c=0;c<(1<<n);c++)if(popcount(c)==n/2){
 K mask;for(int j=0;j<2*b*n;j++)mask[j]=!(c>>(j%n)&1);
 K L[136];auto reduce=[&](K w){w&=mask;while(w.any()){int j=w._Find_first();if(L[j].none())break;w^=L[j];}return w;};
 for(int i=0;i<n*b;i++){K w=reduce(B[i]);assert(w.any());L[w._Find_first()]=w;}
 bool bin=false;
 for(int m=1;m<(1<<h);m++){K w;for(int j=0;j<h;j++)if(m>>j&1)w^=B[n*b+j];bin|=reduce(w).none();}
 V F[34]{};bool other=false;
 for(int i=0;i<16;i++){
 V v=T[i];bool dep=true;
 for(int j=0;j<2*n;j++)if(!(c>>(j%n)&1)&&v[j]){
 if(!F[j][j]){F[j]=v;dep=false;break;}
 int t=v[j];for(int k=j;k<2*n;k++)v[k]=(v[k]*F[j][j]+p*p-t*F[j][k])%p;}
 if(dep){assert(i>=14);other=true;break;}}
 assert(!(bin&&other));x+=bin;y+=other;count++;}
 cout<<n<<" "<<b<<" "<<count<<" "<<x<<" "<<y<<endl;}
