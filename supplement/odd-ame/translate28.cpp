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
using Row=array<int,30>;
using Matrix=vector<Row>;
void require(bool ok){if(!ok)throw runtime_error("invalid certificate");}
int rankmod(Matrix a,int p,unsigned sites){
 int r=0;
 for(int j=0;j<30&&r<(int)a.size();j++)if(sites>>(j%15)&1){
   int i=r;while(i<(int)a.size()&&!a[i][j])i++;
   if(i==(int)a.size())continue;
   swap(a[r],a[i]);
   for(int k=r+1;k<(int)a.size();k++){
     int b=a[k][j];
     for(int z=j;z<30;z++)a[k][z]=(a[r][j]*a[k][z]-b*a[r][z]+p*p)%p;
   }
   r++;
 }
 return r;
}
Matrix read(int n,int p){
 Matrix m(n);
 for(int i=0;i<n;i++){
   for(auto&v:m[i])require(cin>>v&&v>=0&&v<p);
   for(int j=0;j<i;j++){
     int t=0;for(int u=0;u<15;u++)t+=m[i][u]*m[j][u+15]-m[i][u+15]*m[j][u];
     require((t%p!=0)==false);
   }
 }
 require(rankmod(m,p,32767)==n);
 return m;
}
int main(){
 constexpr int b=2,n=15,h=28;
 vector<U>B;U mask=(U(1)<<(b*n))-1;
 for(int u=0;u<h+4;u++){
 U x=0;for(int j=0;j<2*b*n;j++){int a;assert(cin>>a);assert(a==0||a==1);x|=U(a)<<j;}
 for(int j=0;j<u;j++){U w=(((x>>(b*n))&B[j])^((B[j]>>(b*n))&x))&mask;assert(__builtin_parityll(w)==(j>=h&&u==j+2));}
 B.push_back(x);}
 Matrix G=read(15,7);
 Row y{};for(int i=0;i<15;i++)require(cin>>y[i]&&y[i]>=0&&y[i]<7);
 string more;require(!(cin>>more));require(rankmod({y},7,32767)==1);
 int ct=0,x=0,z=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
    require(rankmod(G,7,c^32767)==15);
    U keep=0;for(int e=0;e<4;e++)keep|=U(c^32767)<<(15*e);
    Basis A;
    for(int j=0;j<h;j++)require(A.add(B[j]&keep));
    bool q=false;
    for(int j=h;j<h+4;j++)if(!A.add(B[j]&keep))q=true;
    Matrix m;
    for(int j=0;j<30;j++)if(c>>(j%15)&1){
       Row col{};for(int i=0;i<15;i++)col[i]=G[i][j];m.push_back(col);
    }
    require(rankmod(m,7,32767)==14);
    m.push_back(y);
    bool leak=rankmod(m,7,32767)<15;
    require(!(q&&leak));
    x+=q;z+=leak;ct++;
 }
 require(ct==6435&&x==272&&z==777);
 cout<<"Pure28 cuts "<<ct<<" ququart "<<x<<" seven "<<z<<" no overlaps\n";
}
