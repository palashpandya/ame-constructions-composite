#ifdef NDEBUG
#error Assertions required
#endif
#include<bits/stdc++.h>
using namespace std;
using U=__uint128_t;
struct Basis{
 U b[70]{};
 bool add(U v){while(v){int i=uint64_t(v)?__builtin_ctzll(v):64+__builtin_ctzll(v>>64);if(!b[i]){b[i]=v;return true;}v^=b[i];}return false;}
};
#define main unused
#include "verify.cpp"
#undef main
int main(){
 n=15;constexpr int b=2,h=28;
 vector<U>B;U mask=(U(1)<<(b*n))-1;
 for(int u=0;u<h+4;u++){
 U x=0;for(int j=0;j<2*b*n;j++){int a;assert(cin>>a);assert(a==0||a==1);x|=U(a)<<j;}
 for(int j=0;j<u;j++){U w=(((x>>(b*n))&B[j])^((B[j]>>(b*n))&x))&mask;assert(__builtin_parityll(w)==(j>=h&&u==j+2));}
 B.push_back(x);}
 vector<Row>T(16),S(16),Q(16);
 auto read=[](istream&f,vector<Row>&M,int p){
 for(auto&v:M)for(int j=0;j<30;j++)assert(f>>v[j]&&v[j]>=0&&v[j]<p);
 for(int j=0;j<16;j++)for(int i=0;i<j;i++)
 assert(bool(sp(M[i],M[j],p))==(i==14&&j==15));
 assert(rk(M,32767,p)==16);};
 read(cin,T,3);read(cin,Q,5);read(cin,S,7);
 string more;assert(!(cin>>more));
 auto H=T,F=S,G=Q,A=T;H.resize(13);F.resize(14);G.resize(14);A.resize(15);
 int ct=0,x=0,y=0,z=0,u=0,v=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
 int r=c^32767;
 U keep=0;for(int e=0;e<4;e++)keep|=U(r)<<(15*e);
 Basis W;
 for(int j=0;j<h;j++)assert(W.add(B[j]&keep));
 bool bin=false;
 for(int j=h;j<h+4;j++)if(!W.add(B[j]&keep))bin=true;
 assert(rk(H,r,3)==13&&rk(F,r,7)==14&&rk(G,r,5)==14);
 bool d=rk(A,r,3)<15,block=rk(T,r,3)<16,s=rk(S,r,7)<16,q=rk(Q,r,5)<16;
 assert(bin+s+q<=1 && !(d&&(bin||q)) && !(block&&s));
 ct++;x+=d;y+=block;z+=s;u+=q;v+=bin;}
 cout<<"Pack420 "<<ct<<" diagonal "<<x<<" blocks "<<y<<" seven "<<z<<" five "<<u<<" four "<<v<<endl;
 assert(ct==6435&&x==591&&y==2130&&z==67&&u==173&&v==277);
}
