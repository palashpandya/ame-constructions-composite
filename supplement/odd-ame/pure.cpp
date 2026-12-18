#include<bits/stdc++.h>
using namespace std;
struct Space{
 int p,b,h,l,M[70][136]{};
 void read(int field,int width,int g,int add){
 p=field;b=width;h=g;l=add;
 for(int i=0;i<h+l;i++){
 for(int j=0;j<30*b;j++){int &a=M[i][j];assert(cin>>a&&a>=0&&a<p);}
 for(int j=0;j<i;j++){
 int w=0;for(int a=0;a<15*b;a++)w+=M[i][a]*M[j][15*b+a]-M[i][15*b+a]*M[j][a];
 if(p==5||i<h)assert((w%p!=0)==(p==5&&j>=h&&i==j+l/2));}}}
 int leak(int c){
 int A[136][70]{},r=0;
 for(int k=0;k<30*b;k++)if(!(c>>(k%15)&1)){
 for(int a=0;a<h+l;a++)A[r][a]=M[a][k];r++;}
 for(int j=0;j<h+l;j++){
 int i=j;while(i<r&&!A[i][j])i++;if(i==r){assert(j>=h);return 1;}swap(A[j],A[i]);
 for(int z=j+1;z<r;z++)if(A[z][j]){
 int d=A[z][j];for(int y=j;y<h+l;y++)A[z][y]=(A[z][y]*A[j][j]+p*p-d*A[j][y])%p;}}
 return 0;}
};
int main(int argc,char**argv){
 int b=atoi(argv[1]);assert(b==3);
 Space B,Q;B.read(2,b,15*b,3);Q.read(5,1,14,2);string s;assert(!(cin>>s));assert(!B.leak(0)&&!Q.leak(0));
 int n=0,x=0,y=0;
 for(unsigned c=0;c<32768;c++)if(popcount(c)==7){
 int a=B.leak(c),d=Q.leak(c);assert(!(a&&d));n++;x+=a;y+=d;}
 cout<<n<<" cuts, binary "<<x<<" quinary "<<y<<" disjoint"<<endl;}
