#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
static int G[80][120],B[80][120],p,n,m,g,L,iv[20];
static int rank_cols(int *cs,int len){for(int i=0;i<g;i++)for(int j=0;j<len;j++)B[i][j]=G[i][cs[j]];int r=0;
 for(int j=0;j<len&&r<g;j++){int t=r;while(t<g&&!B[t][j])t++;if(t==g)continue;
 for(int c=j;c<len;c++){int v=B[r][c];B[r][c]=B[t][c];B[t][c]=v;}
 int v=iv[B[r][j]];for(int c=j;c<len;c++)B[r][c]=B[r][c]*v%p;
 for(int i=r+1;i<g;i++)if(B[i][j]){int v=p-B[i][j];for(int c=j;c<len;c++)B[i][c]=(B[i][c]+v*B[r][c])%p;}r++;}return r;
}
int main(int argc,char**argv){assert(argc==2);FILE*f=fopen(argv[1],"r");assert(f);assert(fscanf(f,"%d%d%d%d",&p,&n,&m,&g)==4);L=n*m;
 for(int i=0;i<g;i++)for(int j=0;j<2*L;j++)assert(fscanf(f,"%d",&G[i][j])==1);fclose(f);
 for(int a=1;a<p;a++)for(int b=1;b<p;b++)if(a*b%p==1)iv[a]=b;
 for(int i=0;i<g;i++)for(int j=0;j<g;j++){int s=0;for(int c=0;c<L;c++)s+=G[i][c]*G[j][L+c]-G[i][L+c]*G[j][c];assert(s%p==0);}
 int cs[120];for(int c=0;c<2*L;c++)cs[c]=c;assert(rank_cols(cs,2*L)==g);assert(g==L);
 int k=n/2,cut[40];for(int i=0;i<k;i++)cut[i]=i;int total=0,bad=0;
 while(1){int len=0;for(int j=0;j<k;j++)for(int b=0;b<m;b++){cs[len++]=cut[j]*m+b;cs[len++]=L+cut[j]*m+b;}
 total++;if(rank_cols(cs,len)!=len)bad++;
 int j=k-1;while(j>=0&&cut[j]==n-k+j)j--;if(j<0)break;cut[j]++;for(int c=j+1;c<k;c++)cut[c]=cut[c-1]+1;}
 printf("%s pure_stabilizer_rank=%d commutation=pass cuts=%d nonmaximal=%d AME=%s\n",argv[1],g,total,bad,bad?"no":"yes");return 0;
}
