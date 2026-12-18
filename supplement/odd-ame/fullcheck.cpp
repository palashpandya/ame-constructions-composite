#include<bits/stdc++.h>
using namespace std;
using U=__uint128_t;
struct Basis{
 U b[70]{};
 bool add(U v){while(v){int i=uint64_t(v)?__builtin_ctzll(v):64+__builtin_ctzll(v>>64);if(!b[i]){b[i]=v;return true;}v^=b[i];}return false;}
};
#define main oldmain
#include "verify.cpp"
#undef main
int main(int argc,char**argv){int b=atoi(argv[1]);assert(b==1||b==2);
 int h,g,t;assert(cin>>n>>h>>g>>t);assert(n<=17&&n%2&&(t==1||t==2||t==4));
 vector<U>B;vector<Row>T(g+t);U mask=(U(1)<<(b*n))-1;
 for(int u=0;u<h+4;u++){
 U x=0;for(int j=0;j<2*b*n;j++){int a;assert(cin>>a);assert(a==0||a==1);x|=U(a)<<j;}
 for(int j=0;j<u;j++){U w=(((x>>(b*n))&B[j])^((B[j]>>(b*n))&x))&mask;assert(__builtin_parityll(w)==(j>=h&&u==j+2));}
 B.push_back(x);}
 for(auto&v:T)for(int j=0;j<2*n;j++){assert(cin>>v[j]);assert(v[j]>=0&&v[j]<3);}
 string leftover;assert(!(cin>>leftover));
 for(int j=0;j<g;j++)for(auto v:T)assert(!sp(T[j],v,3));
 for(int i=0;i<t;i++)for(int j=0;j<i;j++)assert(bool(sp(T[g+i],T[g+j],3))==(j<t/2&&i==j+t/2));
 unsigned all=(1u<<n)-1;
 assert(rk(T,all,3)==g+t);
 auto S=T;S.resize(g);int count=0,x=0,y=0;
 for(unsigned c=0;c<=all;c++)if(popcount(c)==n/2){
 unsigned R=c^all;U keep=0;for(int e=0;e<2*b;e++)keep|=U(R)<<(e*n);
 Basis A;
 for(int j=0;j<h;j++)assert(A.add(B[j]&keep));
 bool bin=false;
 for(int j=h;j<h+4;j++)if(!A.add(B[j]&keep))bin=true;
 assert(rk(S,R,3)==g);bool tern=rk(T,R,3)<g+t;
 assert(!(bin&&tern));x+=bin;y+=tern;count++;
 }
 long K=1L<<(b*n-h);for(int j=g;j<n;j++)K*=3;
 cout<<n<<" K="<<K<<" rank="<<K/(t==1?2:t==2?6:12)<<" cuts="<<count<<" binary="<<x<<" ternary="<<y<<" overlaps=0"<<endl;
}
