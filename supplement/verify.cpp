#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <bit>
using namespace std;
using Row=array<int,30>;
using Matrix=array<Row,13>;
int rank_on(Matrix a,int mask){
 int r=0;
 for(int col=0;col<30&&r<13;col++)if(mask>>(col%15)&1){
  int i=r;while(i<13&&!a[i][col])i++;if(i==13)continue;
  swap(a[r],a[i]);
  for(int j=r+1;j<13;j++){
   int c=(3-a[r][col]*a[j][col]%3)%3;
   for(int l=0;l<30;l++)a[j][l]=(a[j][l]+c*a[r][l])%3;
  }
  r++;
 }
 return r;
}
int main(){
 ifstream file("rows.txt");Matrix a;
 for(auto&r:a)for(int&v:r)if(!(file>>v)||v<0||v>2)return 1;
 file>>ws;if(!file.eof())return 2;
 for(auto&r:a)for(auto&s:a){
  int v=0;for(int j=0;j<15;j++)v+=r[j]*s[j+15]-s[j]*r[j+15];
  if(v%3)return 3;
 }
 if(rank_on(a,32767)!=13)return 4;
 int cuts=0;
 for(unsigned m=0;m<32768;m++)if(popcount(m)==8){
  if(rank_on(a,m)!=13)return 5;
  cuts++;
 }
 if(cuts!=6435)return 6;
 cout<<"13 independent commuting rows, "<<cuts<<" seven-party cuts passed\n";
 array<int,16> hist{};
 for(int u=0;u<1594323;u++){
  int x=u;Row s{};
  for(auto&r:a){int t=x%3;x/=3;for(int j=0;j<30;j++)s[j]+=t*r[j];}
  int w=0;for(int j=0;j<15;j++)w+=(s[j]%3!=0||s[j+15]%3!=0);hist[w]++;
 }
 if(hist[0]!=1)return 7;
 for(int w=1;w<=7;w++)if(hist[w])return 8;
 for(int w=0;w<=15;w++)if(hist[w])cout<<"weight "<<w<<" count "<<hist[w]<<"\n";
 cout<<"rank 9, seven-uniform on 15 qutrits\n";
}
