#include <array>
#include <bit>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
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
     require((t%p!=0)==(p==5&&i==15&&j==14));
   }
 }
 require(rankmod(m,p,32767)==n);
 return m;
}
int main(){
 Matrix Q=read(16,5),G=read(15,7),H=Q;H.resize(14);
 Row y{};for(int i=0;i<15;i++)require(cin>>y[i]&&y[i]>=0&&y[i]<7);
 string more;require(!(cin>>more));require(rankmod({y},7,32767)==1);
 int ct=0,x=0,z=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
    require(rankmod(H,5,c^32767)==14&&rankmod(G,7,c^32767)==15);
    bool q=rankmod(Q,5,c^32767)<16;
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
 require(ct==6435);
 cout<<"Pure35 cuts "<<ct<<" quinary "<<x<<" seven "<<z<<" no overlaps\n";
}
