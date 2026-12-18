#ifdef NDEBUG
#error Assertions required
#endif
#define main unused
#include "verify.cpp"
#undef main
int main(){
 n=15;vector<Row>B(16),Q(16);
 auto read=[](vector<Row>&M,int p,int h){
 for(auto&v:M)for(int j=0;j<30;j++)assert(cin>>v[j]&&v[j]>=0&&v[j]<p);
 for(int j=0;j<16;j++)for(int i=0;i<j;i++)
 assert(bool(sp(M[i],M[j],p))==(i>=h&&(i-h)%2==0&&j==i+1));
 assert(rk(M,32767,p)==16);};
 read(B,2,12);read(Q,5,14);string rest;assert(!(cin>>rest));
 auto H=B,G=Q;H.resize(12);G.resize(14);
 int ct=0,x=0,y=0,z=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
 int r=c^32767;assert(rk(H,r,2)==12&&rk(G,r,5)==14);
 bool q=rk(Q,r,5)<16,b=false;
 for(int u=1;u<16;u++)if(u%4!=u/4){
 auto line=H;Row v{};
 for(int i=0;i<4;i++)if(u>>i&1)for(int j=0;j<30;j++)v[j]^=B[12+i][j];
 line.push_back(v);b|=rk(line,r,2)<13;}
 assert(!(q&&b));
 ct++;x+=b;y+=q;z+=q&&rk(B,r,2)<16;}
 cout<<"Bell10 cuts "<<ct<<" active "<<x<<" quinary "<<y<<" diagonal exceptions "<<z<<endl;
 assert(ct==6435&&x==900&&y==166&&z==7);
}
