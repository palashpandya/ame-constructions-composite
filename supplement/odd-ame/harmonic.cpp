#include <algorithm>
#include <array>
#include <bit>
#include <stdexcept>
#include <string>
#include <iostream>
#include <vector>
using namespace std;
void require(bool ok){ if(!ok) throw runtime_error("verification failed"); }
using Row=array<int,68>;
using Matrix=vector<Row>;
constexpr unsigned full=(1<<17)-1;
int rowrank(Matrix m,int w,int p,unsigned sites){
 size_t i=0;
 for(int col=0;col<2*w&&i<m.size();col++)if(sites>>(col%17)&1){
    size_t r=i;while(r<m.size()&&!m[r][col])r++;
    if(r==m.size())continue;
    swap(m[r],m[i]);
    for(size_t a=i+1;a<m.size();a++)if(m[a][col]){
        int b=m[i][col],d=m[a][col];
        for(int j=col;j<2*w;j++)m[a][j]=(b*m[a][j]-d*m[i][j]+p*p)%p;
    }
    i++;
 }
 return i;
}
int sym(const Row&a,const Row&b,int w,int p){
 int s=0;for(int j=0;j<w;j++)s+=a[j]*b[w+j]-a[w+j]*b[j];return (s%p+p)%p;
}
Matrix read(int w,int p,int h,int k){
 Matrix m(h+k);
 for(int i=0;i<h+k;i++){
    for(int j=0;j<2*w;j++){auto&v=m[i][j];require(cin>>v&&0<=v&&v<p);}
    for(int j=0;j<i;j++)require(bool(sym(m[i],m[j],w,p))==((p==2&&i>=h&&j>=h&&i==j+1&&((j-h)%2==0))));
 }
 require(rowrank(m,w,p,full)==h+k);
 return m;
}
int main(){
 int b,h,g,k,l;require(bool(cin>>b>>h>>g>>k>>l));require((b==1&&h==11&&g==14&&k==6&&l==2));
 int w=17*b;
 auto B=read(w,2,h,k),T=read(17,3,g,l);string extra;require(!(cin>>extra));
 auto H=B,G=T;H.resize(h);G.resize(g);
 vector<Matrix> tests;
 for(int i=0;i<8;i++){
    auto m=H;
    for(int j=0;j<3;j++)m.push_back(B[h+2*j+((i>>j)&1)]);
    tests.push_back(m);
 }
 int ct=0,nt=0;vector<int> counts(tests.size());
 for(unsigned c=0;c<=full;c++)if(popcount(c)==8){
    unsigned v=full^c;
    require(rowrank(H,w,2,v)==h&&rowrank(G,17,3,v)==g);
    bool t=rowrank(T,17,3,v)<g+l;
    for(size_t i=0;i<tests.size();i++){
       bool x=rowrank(tests[i],w,2,v)<h+3;
       require(!(t&&x));counts[i]+=x;
    }
    ct++;nt+=t;
 }
 require(ct==24310&&nt==175);
 require(counts==vector<int>{884,806,1200,984,1084,856,1088,1058});
 cout<<"Six216 cuts "<<ct<<" ternary "<<nt<<" binary";
 for(int n:counts)cout<<" "<<n;
 cout<<" no overlaps\n";
}
