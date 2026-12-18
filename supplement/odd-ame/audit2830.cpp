#ifdef NDEBUG
#error Assertions required
#endif
#include<bits/stdc++.h>
using namespace std;
using V=array<int,60>;
struct Mat{
 int p,h,N;vector<V> R;
 Mat(int p,int h,int m):p(p),h(h),R(m){N=(h==28?60:30);
 for(auto&v:R)for(int k=0;k<N;k++)assert(cin>>v[k]&&0<=v[k]&&v[k]<p);
 for(int i=0;i<m;i++)for(int j=0;j<i;j++){
 int w=0;for(int a=0;a<N/2;a++)w+=R[i][a]*R[j][a+N/2]-R[j][a]*R[i][a+N/2];
 assert((w%p!=0)==(h==28?(j>=h&&i==j+2):(j>=h&&(j-h)%2==0&&i==j+1)||(p==3&&j>=15)));}}
 int dim(int s,int mask, int*y=nullptr){
 V b[60]{};int d=0;
 for(int k=0;k<N+(y!=nullptr);k++)if(k==N||!(s>>(k%15)&1)){
 V v{};for(int j=0;j<R.size();j++)if(j<h||mask>>(j-h)&1)v[j]=k==N?y[j]:R[j][k];
 for(int j=0;j<R.size();j++)if(v[j]){
 if(!b[j][j]){int t=1;while(t*v[j]%p!=1)t++;for(int l=j;l<R.size();l++)b[j][l]=t*v[l]%p;d++;break;}
 int t=p-v[j];for(int l=j;l<R.size();l++)v[l]=(v[l]+t*b[j][l])%p;}
 }return d;}
};
int main(){
 Mat w(2,28,32),s(7,15,15);int y[15];for(int&v:y)assert(cin>>v&&0<=v&&v<7);
 Mat b(2,12,16),t(3,13,18),q(5,14,16);
 string a;assert(!(cin>>a));int count=0,x=0,g=0,r=0;
 for(unsigned i=0;i<32768;i++)if(popcount(i)==7){
 assert(s.dim(i,0)==15&&w.dim(i,0)==28&&b.dim(i,0)==12&&q.dim(i,0)==14&&t.dim(i,0)==13);
 assert(s.dim(i^32767,0)==14);
 bool l=s.dim(i^32767,0,y)==14;g+=l;
 bool red=w.dim(i,15)<32;r+=red;assert(!(red&&l));
 bool f=q.dim(i,3)!=16;
 if(f)assert(t.dim(i,3)==15&&b.dim(i,12)==14);
 bool e=false;for(int u:{4,8,16})e|=t.dim(i,(f?3:0)|u)<(f?16:14);
 if(e)assert(b.dim(i,f?15:3)==(f?16:14));
 if(e&&f)x++;
 count++;}
 assert(count==6435&&x==114&&g==777&&r==272);
 cout<<"Column audit for 28 and 30 "<<count<<" "<<r<<" "<<g<<" "<<x<<endl;}
