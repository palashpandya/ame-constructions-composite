// Binary8.txt: 12 commuting independent binary stabilizer rows on 15 qubits, x then z.
// The normalized projector (1/2^15) sum_{g in G} g reduces on a seven-set S to the terms
// supported in S. Such a nonidentity term exists iff the rows restricted to the eight-site
// complement are dependent. So rank 12 on every complement proves seven-uniformity, rank 2^3=8.
#include<bits/stdc++.h>
using namespace std;
int main(){
 const int n=15,h=12;vector<array<int,30>>M(h);
 for(auto&r:M)for(int&v:r)assert(cin>>v&&(v==0||v==1));string end;assert(!(cin>>end));
 for(int i=0;i<h;i++)for(int j=0;j<i;j++){int s=0;for(int k=0;k<n;k++)s+=M[i][k]*M[j][k+n]+M[i][k+n]*M[j][k];assert(s%2==0);}
 auto rk=[&](unsigned keep){auto A=M;int r=0;
  for(int c=0;c<2*n;c++)if(keep>>(c%n)&1){int z=r;while(z<h&&!A[z][c])z++;if(z==h)continue;swap(A[z],A[r]);
   for(int k=0;k<h;k++)if(k!=r&&A[k][c])for(int y=0;y<2*n;y++)A[k][y]^=A[r][y];r++;}return r;};
 assert(rk((1u<<n)-1)==h);int cuts=0;
 for(unsigned s=0;s<(1u<<n);s++)if(popcount(s)==7){assert(rk(((1u<<n)-1)^s)==h);cuts++;}
 assert(cuts==6435);cout<<"Binary8 rank 8, seven-uniform on all "<<cuts<<" seven-sets"<<endl;}
