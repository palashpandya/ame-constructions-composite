#include <bits/stdc++.h>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
// Polynomial bases, with i^2=-1 for p=3 and i^2=i+1 for p=2.
int add(int a,int b,int p){return (a%p+b%p)%p+p*((a/p+b/p)%p);}
int mul(int a,int b,int p){
 int h=a/p*(b/p);
 return (a%p*(b%p)+(p==2?1:2)*h)%p+p*((a%p*(b/p)+a/p*(b%p)+(p==2?h:0))%p);
}
using Matrix=vector<vector<int>>;
int rankof(Matrix a,int p){
 int n=0;
 for(int k=0;k<int(a[0].size());k++){
  int i=n;while(i<int(a.size())&&!a[i][k])i++;
  if(i==int(a.size()))continue;
  swap(a[n],a[i]);
  for(i=n+1;i<int(a.size());i++)if(a[i][k]){
   int v=mul(p-1,a[i][k],p);
   for(int j=k;j<int(a[i].size());j++)
    a[i][j]=add(mul(a[n][k],a[i][j],p),mul(v,a[n][j],p),p);
  }
  n++;
 }
 return n;
}
int main(){
 Matrix G(5,vector<int>(11));
 ifstream f("ternary.txt");for(auto &r:G)for(auto &x:r)assert(f>>x);
 string W="00012222100",E="12320212000";
 int t=0,q=0,c=0;
 for(unsigned A=0;A<2048;A++)if(popcount(A)==5){
  Matrix a(5),b(5),cross;
  for(int i=0;i<11;i++){
   for(int j=0;j<5;j++)((A>>i&1)?a:b)[j].push_back(G[j][i]);
   if(A>>i&1){
    cross.emplace_back();
    for(int k=0;k<11;k++)if(!(A>>k&1))cross.back().push_back(W[(11+k-i)%11]-48);
   }
  }
  assert(rankof(b,3)==5&&rankof(cross,2)==5);
  cross.emplace_back();for(int k=0;k<11;k++)if(!(A>>k&1))cross.back().push_back(E[k]-48);
  bool T=rankof(a,3)<5,Q=rankof(cross,2)==5;
  assert(!(T&&Q));t+=T;q+=Q;c++;
 }
 assert(c==462&&t==30&&q==105);
 cout<<"Independent cut ranks "<<c<<" ternary "<<t<<" graph "<<q<<" common 0\n";
 // Expand the entire projector on each representative, without row reduction.
 int v[]={0,0,0,0,0,1,0,0,0,1,0};
 vector<int> h(177147,-1),mult(177147);
 for(int m=0;m<59049;m++){
  int u[11]={},l=m;
  for(auto &r:G){for(int i=0;i<11;i++)u[i]=add(u[i],mul(l%9,r[i],3),3);l/=9;}
  for(int j=0;j<3;j++){
   int idx=0,p=0;
   for(int i=0;i<11;i++){
    int x=u[i]%3,z=u[i]/3;
    idx=3*idx+(x+j*v[i])%3;p+=(2*x+j*v[i])*z;
   }
   assert(h[idx]==-1||h[idx]==2*(p%3));h[idx]=2*(p%3);mult[idx]++;
  }
 }
 int nonzero=0;
 for(int i=0;i<177147;i++){
  int z;assert(cin>>z);assert(h[i]==z);
  if(z!=-1){assert(mult[i]==9);nonzero++;}
 }
 assert(nonzero==19683);
 cout<<"Ternary coefficients agree on 177147 inputs with 19683 nonzero\n";
 for(int j=0;j<3;j++)for(int i=0;i<22;i++)for(int k=i;k<22;k++){
  int a=i/2,b=k/2,x=1<<(i%2),y=1<<(k%2);
  int phase=mul(j,mul(E[a]-48,x,2),2);
  if(i!=k)phase^=mul(j,mul(E[b]-48,y,2),2)^mul(W[b-a]-48,mul(x,y,2),2);
  int z;assert(cin>>z);assert(z==3*(phase^mul(phase,phase,2)));
 }
 cout<<"Graph phases agree on 759 linear and quadratic probes\n";
}
