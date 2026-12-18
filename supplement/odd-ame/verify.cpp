#include<bits/stdc++.h>
using namespace std;
using Row=array<int,40>;
int n;
int sp(Row x,Row y,int p){
 int h=0;for(int j=0;j<n;j++)h+=x[j]*y[j+n]-x[j+n]*y[j];return (h%p+p)%p;
}
int rk(vector<Row>A,unsigned keep,int p){
 int r=0;
 for(int j=0;j<2*n;j++)if(keep>>(j%n)&1){
 int z=r;while(z<A.size()&&!A[z][j])z++;if(z==A.size())continue;
 swap(A[z],A[r]);
 for(int k=r+1;k<A.size();k++)if(A[k][j]){
 int t=A[k][j];for(int y=j;y<2*n;y++)A[k][y]=(A[k][y]*A[r][j]+p*p-t*A[r][y])%p;}
 r++;
 }
 return r;
}
int main(){
 int h,g;assert(cin>>n>>h>>g);assert(n<=19&&n%2);
 vector<Row>B(h+2),T(g+1);
 unsigned all=(1u<<n)-1;
 auto check=[&](vector<Row>&A,int p,int r){
 for(auto&v:A)for(int j=0;j<2*n;j++){assert(cin>>v[j]);assert(v[j]>=0&&v[j]<p);}
 assert(rk(A,all,p)==A.size());
 for(int i=0;i<r;i++)for(auto&v:A)assert(!sp(A[i],v,p));
 };
 check(B,2,h);check(T,3,g);assert(sp(B[h],B[h+1],2)==1);
 auto A=B,C=T;A.resize(h);C.resize(g);int count=0,x=0,y=0,z=0;
 for(unsigned c=0;c<=all;c++)if(popcount(c)==n/2){
 unsigned R=c^all;
 assert(rk(A,R,2)==h&&rk(C,R,3)==g);
 bool q=rk(T,R,3)==g;z+=q;
 for(int j=0;j<2;j++){
 auto D=A;D.push_back(B[h+j]);bool hit=rk(D,R,2)==h;
 (j?y:x)+=hit;assert(!(hit&&q));}
 count++;
 }
 long K=1L<<(n-h);for(int j=g;j<n;j++)K*=3;
 cout<<n<<" sites, binary rank "<<(1<<(n-h))<<", ternary rank "<<(K>>(n-h))<<", joint rank "<<K/2<<", "<<count<<" cuts, coset counts "<<x<<" "<<y<<" "<<z<<", zero overlaps"<<endl;
 return 0;
}
