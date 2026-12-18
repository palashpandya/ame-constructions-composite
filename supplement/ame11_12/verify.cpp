#include <bits/stdc++.h>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using P=array<int,11>;
int mul(int a,int b){
 static constexpr int M[4][4]={{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
 return M[a][b];
}
using C=complex<int>;
C field(int a){return C(a%3,a/3);}
C red(C a){return C((a.real()%3+3)%3,(a.imag()%3+3)%3);}
int weight(C *u){
 int s=0;for(int j=0;j<11;j++)if(red(u[j])!=C())s|=1<<j;return s;
}
int main(int argc,char**argv){
 ifstream in("ternary.txt");C G[5][11];
 for(int i=0;i<5;i++)for(int j=0;j<11;j++){
  int x;in>>x;assert(in&&0<=x&&x<9);
  if(j<5)assert(x==(j==i)); G[i][j]=field(x);
 }
 for(auto &a:G)for(auto &b:G){
  C x{};for(int j=0;j<11;j++)x+=a[j]*conj(b[j]);assert(red(x)==C());
 }
 int st[2048]{},dual[2048]{},graph[4][2048]{};
 #pragma omp parallel for num_threads(4)
 for(int v=1;v<59049;v++){
  C u[11]{};int c=v;
  for(auto &row:G){C b=field(c%9);c/=9;for(int j=0;j<11;j++)u[j]+=b*row[j];}
  int s=weight(u);
  #pragma omp atomic
  st[s]++;
 }
 #pragma omp parallel for num_threads(4)
 for(int v=1;v<531441;v++){
  C u[11]{};int c=v;
  for(int j=5;j<11;j++){u[j]=field(c%9);c/=9;for(int i=0;i<5;i++)u[i]-=conj(G[i][j])*u[j];}
  int s=weight(u);
  #pragma omp atomic
  dual[s]++;
 }
 P e{};unsigned label=argc==1?39097:stoul(argv[1]);assert(label&&label<(1u<<22));
 cout<<"shift ";for(int j=0;j<11;j++){e[j]=label>>(2*j)&3;cout<<e[j];}cout<<endl;
 #pragma omp parallel num_threads(6)
 {
  int local[4][2048]{};
  #pragma omp for
  for(int v=0;v<(1<<22);v++){
   P x{},z{};int s=0;
   for(int j=0;j<11;j++){x[j]=v>>(2*j)&3;if(x[j])s|=1<<j;}
   for(int j=0;j<11;j++){
    z[j]=x[(j+3)%11]^x[(j+8)%11]^mul(2,x[(j+4)%11]^x[(j+5)%11]^x[(j+6)%11]^x[(j+7)%11]);
   }
   for(int k=!v;k<4;k++){
    int t=s;for(int j=0;j<11;j++)if(z[j]!=mul(k,e[j]))t|=1<<j;
    local[k][t]++;
   }
  }
  #pragma omp critical
  for(int k=0;k<4;k++)for(int j=0;j<2048;j++)graph[k][j]+=local[k][j];
 }
 auto info=[](int *a,int size){
  int w=12,c=0;for(int i=0;i<2048;i++)if(a[i]){w=min(w,popcount(unsigned(i)));c+=a[i];}
  assert(c==size);cout<<"count "<<c<<" min weight "<<w<<endl;return w;
 };
 assert(info(st,59048)>=6);info(dual,531440);assert(info(graph[0],4194303)>=6);
 for(int j=1;j<=3;j++)info(graph[j],4194304);
 int n=0,t=0,q=0,joint=0;
 for(unsigned A=0;A<2048;A++)if(popcount(A)==5){
  int a=0,b[4]={};
  for(unsigned s=A;;s=(s-1)&A){
   a+=dual[s];for(int j=0;j<4;j++)b[j]+=graph[j][s];
   if(!s)break;
  }
  assert(!b[0]&&b[1]==b[2]&&b[1]==b[3]);
  n++;t+=a!=0;q+=b[1]!=0;joint+=a&&b[1];
 }
 cout<<n<<" cuts, ternary "<<t<<", shifted ququart "<<q<<", common "<<joint<<endl;
 assert(n==462&&t==30);
 return joint!=0;
}
