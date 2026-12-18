#ifdef NDEBUG
#error Assertions required
#endif
#define main oldmain
#include "verify.cpp"
#undef main
int main(){
 n=15;vector<Row>B(16),T(18),Q(16);
 auto read=[&](vector<Row>&M,int p,int h){
 for(auto&v:M)for(int j=0;j<30;j++)assert(cin>>v[j]&&v[j]>=0&&v[j]<p);
 for(int j=0;j<M.size();j++)for(int i=0;i<j;i++)
 assert(bool(sp(M[i],M[j],p))==((p==3&&i>=15)||(i>=h&&(i-h)%2==0&&j==i+1)));
 assert(rk(M,32767,p)==(p==3?17:16));};
 read(B,2,12);read(T,3,13);read(Q,5,14);string s;assert(!(cin>>s));
 auto H=B,F=T,G=Q;H.resize(12);F.resize(13);G.resize(14);
 auto A=T;A.resize(15);auto K=B;K.resize(14);auto U=H;U.push_back(B[14]);U.push_back(B[15]);
 int ct=0,x=0,y=0,z=0,u=0,v=0,w=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
 int r=c^32767;assert(rk(H,r,2)==12&&rk(F,r,3)==13&&rk(G,r,5)==14);
 bool b=rk(K,r,2)<14,d=false,q=rk(Q,r,5)<16;
 bool a=rk(A,r,3)<15,j=rk(U,r,2)<14;
 bool mixed=false;
 for(int k=15;k<18;k++){
 auto line=F;line.push_back(T[k]);d|=rk(line,r,3)<14;
 auto ext=A;ext.push_back(T[k]);mixed|=rk(ext,r,3)<16;}
 assert(!(b&&d)&&!(a&&q)&&!(j&&q));
 if(q&&mixed){assert(rk(B,r,2)==16);w++;}
 ct++;x+=b;y+=d;z+=a;u+=q;v+=j;}
 assert(ct==6435&&x==135&&y==401&&z==668&&u==174&&v==135&&w==114);
 cout<<"Spin30 "<<ct<<" B "<<x<<" D "<<y<<" A "<<z<<" Q "<<u<<" U "<<v<<" mixed "<<w<<endl;
}
