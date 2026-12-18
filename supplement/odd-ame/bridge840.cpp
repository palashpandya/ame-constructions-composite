#ifdef NDEBUG
#error Assertions required
#endif
#define main unused
#include "verify.cpp"
#undef main
int main(){
 n=15;
 vector<Row>T(16),S(16),Q(16);
 auto read=[](istream&f,vector<Row>&M,int p){
 for(auto&v:M)for(int j=0;j<30;j++)assert(f>>v[j]&&v[j]>=0&&v[j]<p);
 for(int j=0;j<16;j++)for(int i=0;i<j;i++)
 assert(bool(sp(M[i],M[j],p))==(i==14&&j==15));
 assert(rk(M,32767,p)==16);};
 read(cin,T,3);read(cin,S,7);
 array<int,15>P;int mask=0;for(int &x:P){assert(cin>>x&&x>=0&&x<15);mask|=1<<x;}
 assert(mask==32767);string rest;assert(!(cin>>rest));
 ifstream f("Pure40.txt");for(int i=0,x;i<48*90;i++)assert(f>>x);
 read(f,Q,5);assert(!(f>>rest));
 auto H=T,F=S,G=Q,A=T;H.resize(13);F.resize(14);G.resize(14);A.resize(15);
 int ct=0,x=0,y=0,z=0,u=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
 int r=c^32767,m=0;for(int j=0;j<15;j++)if(r>>P[j]&1)m|=1<<j;
 assert(rk(H,r,3)==13&&rk(F,r,7)==14&&rk(G,m,5)==14);
 bool d=rk(A,r,3)<15,b=rk(T,r,3)<16,s=rk(S,r,7)<16,q=rk(Q,m,5)<16;
 assert(!(b&&s)&&!(q&&(d||s)));
 ct++;x+=d;y+=b;z+=s;u+=q;}
 cout<<"Bridge840 "<<ct<<" diagonal "<<x<<" blocks "<<y<<" seven "<<z<<" five "<<u<<endl;
 assert(ct==6435&&x==670&&y==2112&&z==69&&u==192);
}
