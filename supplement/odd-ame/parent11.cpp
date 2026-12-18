#include<bits/stdc++.h>
using namespace std;
int main(){
 ifstream f("parent11.txt");
 for(int p:{11}){
 int q,g[16][16]; if(!(f>>q)||q!=p)return 1;
 for(auto&r:g)for(int&v:r)if(!(f>>v)||v<0||v>=p)return 2;
 for(int i=0;i<16;i++)for(int j=0;j<16;j++)if(g[i][j]!=g[j][i]||(i==j&&g[i][j]))return 3;
 int count=0;
 for(unsigned m=0;m<65536;m++)if(popcount(m)==8){
 int a[8][8],x=0;
 for(int i=0;i<16;i++)if(m>>i&1){
 int y=0;for(int j=0;j<16;j++)if(!(m>>j&1))a[x][y++]=g[i][j];x++;
 }
 for(int i=0;i<8;i++){
 int k=i;while(k<8&&!a[k][i])k++;if(k==8)return 4;
 swap(a[i],a[k]);
 for(int j=i+1;j<8;j++)for(int l=7;l>=i;l--)
 a[j][l]=(p*p+a[j][l]*a[i][i]-a[j][i]*a[i][l])%p;
 }
 count++;
 }
 cout<<p<<" "<<count<<" full rank blocks for AME(16,11)"<<endl;
 }
}
