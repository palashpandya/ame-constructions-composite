#include <algorithm>
#include <array>
#include <bit>
#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using Int=mpz_class;
using Rat=mpq_class;
using Mat=vector<vector<int>>;
void need(bool v,const string&s){if(!v)throw runtime_error(s);}
Rat ratio(const Int&a,const Int&b){Rat r(a,b);r.canonicalize();return r;}
Rat rat(string s){Rat r(s);r.canonicalize();return r;}
string str(const Rat&r){return r.get_num().get_str()+(r.get_den()==1?"":"/"+r.get_den().get_str());}
long binom(int n,int k){if(k<0||k>n)return 0;long z=1;for(int i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
Int ipow(int a,int n){Int z=1;while(n--)z*=a;return z;}
vector<string> blocks(const string&file){ifstream in(file);need(bool(in),"Missing "+file);string line;bool on=false;vector<string>v;while(getline(in,line)){if(line=="\\begin{verbatim}"){on=true;continue;}if(line=="\\end{verbatim}"){on=false;continue;}if(on){istringstream s(line);string t;while(s>>t)v.push_back(t);}}return v;}
struct Reader{vector<string>v;size_t i=0;explicit Reader(const string&f):v(blocks(f)){}string next(){need(i<v.size(),"Short printed data");return v[i++];}int num(){return stoi(next());}bool more(){return i<v.size();}};
int mul(int a,int b,int q){if(q!=4)return a*b%q;int r=0;for(int i=0;i<2;i++)if(b>>i&1)r^=a<<i;if(r&4)r^=7;return r;}
int add(int a,int b,int q){return q==4?a^b:(a+b)%q;}
int neg(int a,int q){return q==4?a:(q-a)%q;}
int inv(int a,int q){for(int b=1;b<q;b++)if(mul(a,b,q)==1)return b;throw runtime_error("zero inverse");}
int rankf(Mat a,int q){if(a.empty())return 0;int r=0;for(size_t c=0;c<a[0].size();c++){int j=r;while(j<(int)a.size()&&!a[j][c])j++;if(j==(int)a.size())continue;swap(a[j],a[r]);int z=inv(a[r][c],q);for(auto&v:a[r])v=mul(v,z,q);for(int i=0;i<(int)a.size();i++)if(i!=r){int f=a[i][c];for(size_t k=0;k<a[i].size();k++)a[i][k]=add(a[i][k],neg(mul(f,a[r][k],q),q),q);}if(++r==(int)a.size())break;}return r;}
vector<int>digits(const string&s,int n,int q){need((int)s.size()==n,"Printed row length");vector<int>v;for(char c:s){int x=c-'0';need(x>=0&&x<q,"Printed digit");v.push_back(x);}return v;}
Mat readmat(Reader&r,int n,int q){Mat a;for(int i=0;i<n;i++)a.push_back(digits(r.next(),n,q));return a;}
void graph(const Mat&g){int n=g.size();for(int i=0;i<n;i++){need(!g[i][i],"Graph diagonal");for(int j=0;j<n;j++)need(g[i][j]==g[j][i],"Graph symmetry");}}
Mat sub(const Mat&g,const vector<int>&T,const vector<int>&A){Mat b;for(int t:T){vector<int>r;for(int a:A)r.push_back(g[t][a]);b.push_back(r);}return b;}
pair<vector<int>,vector<int>> cut(int n,unsigned m){vector<int>a,t;for(int i=0;i<n;i++)(m>>i&1?a:t).push_back(i);return {a,t};}
Mat nullbasis(Mat a,int n,int q){vector<int>piv;int r=0;for(int c=0;c<n;c++){int j=r;while(j<(int)a.size()&&!a[j][c])j++;if(j==(int)a.size())continue;swap(a[j],a[r]);int z=inv(a[r][c],q);for(int&x:a[r])x=mul(x,z,q);for(int i=0;i<(int)a.size();i++)if(i!=r){int f=a[i][c];for(int k=0;k<n;k++)a[i][k]=add(a[i][k],neg(mul(f,a[r][k],q),q),q);}piv.push_back(c);r++;}
 Mat out;for(int c=0;c<n;c++)if(find(piv.begin(),piv.end(),c)==piv.end()){vector<int>x(n);x[c]=1;for(int i=0;i<r;i++)x[piv[i]]=neg(a[i][c],q);out.push_back(x);}return out;}
void seedcheck(const Mat&g,const Mat&m,int n,int block,int q,int kap,const string&name){graph(g);int v=n*block;need(rankf(m,q)==kap,"Label rank");auto ker=nullbasis(m,v,q);Mat st;
 for(auto x:ker){vector<int>z(v);for(int i=0;i<v;i++)for(int j=0;j<v;j++)z[i]=add(z[i],mul(g[i][j],x[j],q),q);x.insert(x.end(),z.begin(),z.end());st.push_back(x);}need((int)st.size()==v-kap,"Subgroup dimension");int count=0;
 for(unsigned mask=0;mask<(1u<<n);mask++)if(popcount(mask)==n/2){auto [A,T]=cut(n,mask);vector<int>aq,tq;for(int i:A)for(int b=0;b<block;b++)aq.push_back(block*i+b);for(int i:T)for(int b=0;b<block;b++)tq.push_back(block*i+b);Mat a=sub(g,tq,aq);for(auto row:m){vector<int>r;for(int j:aq)r.push_back(row[j]);a.push_back(r);}need(rankf(a,q)==(int)aq.size(),name+" stacked cut");Mat b;for(auto row:st){vector<int>r;for(int j:tq)r.push_back(row[j]);for(int j:tq)r.push_back(row[j+v]);b.push_back(r);}need(rankf(b,q)==v-kap,name+" stabilizer cut");count++;}
 cout<<"PASS "<<name<<" cuts="<<count<<" label_rank="<<kap<<" two_rank_methods\n";}
void seeds(const string&H){Reader r(H+"/appendix_seed_data.tex");while(r.more()){string type=r.next();int n=r.num(),q=r.num(),b=r.num(),kap=r.num(),v=n*b;Mat g(v,vector<int>(v)),m;
 if(type=="SEED"){g=readmat(r,v,q);}else{need(type=="BLOCKSEED"&&q==2&&b==2,"Seed type");for(int d=1;d<=n/2;d++){auto bs=digits(r.next(),4,2);for(int i=0;i<n;i++)for(int j=0;j<2;j++)for(int k=0;k<2;k++)if(bs[2*j+k])g[2*i+j][2*((i+d)%n)+k]=g[2*((i+d)%n)+k][2*i+j]=1;}}
 for(int i=0;i<kap;i++){m.push_back(digits(r.next(),v,q));}seedcheck(g,m,n,b,q,kap,"seed_N"+to_string(n)+"_p"+to_string(q)+"_block"+to_string(b));}}
void pure4(const string&H){Reader r(H+"/appendix_parent_table.tex");need(r.next()=="PURE4","PURE4 header");int n=r.num();auto first=digits(r.next(),n,4);Mat g(n,vector<int>(n));for(int i=0;i<n;i++)for(int j=0;j<n;j++)g[i][j]=first[(j-i+n)%n];graph(g);int count=0;for(unsigned mask=0;mask<(1u<<n);mask++)if(popcount(mask)==n/2){auto[A,T]=cut(n,mask);need(rankf(sub(g,T,A),4)==n/2,"PURE4 cut");count++;}cout<<"PASS pure_AME11_4 cuts="<<count<<" from_printed_F4_first_row\n";}
void tag(const string&H){Reader r(H+"/appendix_parent_tag_chart.tex");need(r.next()=="TAG","tag header");int n=r.num();Mat g=readmat(r,n,2);graph(g);unsigned S=0;for(int i=0;i<5;i++)S|=1u<<r.num();set<unsigned>patterns;int count=0;for(unsigned e=1;e<(1u<<n);e++){unsigned supp=e;for(int j=0;j<n;j++){int a=0;for(int i=0;i<n;i++)if(e>>i&1)a+=g[j][i];if(a%2)supp|=1u<<j;}if(popcount(supp)<=5){count++;patterns.insert(e&S);}}set<unsigned>expected;for(unsigned m=S;m;m=(m-1)&S)if(popcount(m)==1||popcount(m)==3)expected.insert(m);need(patterns==expected&&count==66,"tag patterns");cout<<"PASS tag_low_weight_stabilizers="<<count<<" intersections="<<patterns.size()<<" singleton_or_triple\n";}
bool crosszero(const Mat&g,const vector<int>&l,const vector<int>&T,const vector<int>&A,int q){Mat a=sub(g,T,A),b=a;for(size_t i=0;i<T.size();i++)b[i].push_back(l[T[i]]);return rankf(b,q)>rankf(a,q);}
void d30(const string&H){Reader r(H+"/appendix_d30.tex");need(r.next()=="D30","d30header");int n=r.num();Mat g2=readmat(r,n,2);auto ell=digits(r.next(),n,2);Mat g3=readmat(r,n,3);auto lam=digits(r.next(),n,3);Mat c=readmat(r,n,5);auto tau=digits(r.next(),n,5);seedcheck(g2,Mat{ell},n,1,2,1,"d30_binary");vector<int>e(n);e[0]=1;seedcheck(g3,Mat{e},n,1,3,1,"d30_ternary");graph(c);int bz=0,tz=0,both=0,total=0;ofstream ex(H+"/d30_exceptional_cuts.txt");
 for(unsigned mask=0;mask<(1u<<n);mask++)if(popcount(mask)==5){auto[A,T]=cut(n,mask);bool b=crosszero(g2,ell,T,A,2),t=crosszero(g3,lam,T,A,3);need(b||t,"d30 nonzero cross product");bz+=b;tz+=t;both+=b&&t;total++;if(!b){for(int x:A)ex<<x<<" ";ex<<"\n";}Mat a=sub(c,T,A);for(size_t i=0;i<T.size();i++)a[i].push_back(tau[T[i]]);need(rankf(a,5)==6,"d30 erasure");}
 Mat par(n+1,vector<int>(n+1));for(int i=0;i<n;i++){par[i][n]=par[n][i]=tau[i];for(int j=0;j<n;j++)par[i][j]=c[i][j];}int pc=0;for(unsigned mask=0;mask<(1u<<(n+1));mask++)if(popcount(mask)==6){auto[A,T]=cut(n+1,mask);need(rankf(sub(par,T,A),5)==6,"d30 parent");pc++;}need(bz==333&&tz==443&&both==314&&total==462&&pc==924,"d30counts");cout<<"PASS d30 cuts="<<total<<" binary_zero="<<bz<<" ternary_zero="<<tz<<" both="<<both<<" exception="<<total-bz<<" parent_cuts="<<pc<<"\n";}
using Event=tuple<unsigned,unsigned,unsigned>;
int mod(int a,int p){a%=p;return a<0?a+p:a;}
int value(unsigned A,unsigned S,unsigned P){int sum=0;for(int i=0;i<13;i++)if(S>>i&1){int d=1;for(int j=0;j<13;j++)if((A>>j&1)&&j!=i)d=d*mod(i-j,13)%13;sum+=((P>>i&1)?1:-1)*d;}return mod(sum,13);}
Event canonical(unsigned A,unsigned S,unsigned P){if(!(P&(S&-S)))P=S^P;return {A,S,P};}
void orbits(const string&H){Reader r(H+"/appendix_orbits.tex");need(r.next()=="ORBITS"&&r.num()==32,"orbits header");set<int>sq={1,3,4,9,10,12};set<Event>all,covered;for(unsigned A=0;A<(1u<<13);A++)if(popcount(A)==6)for(unsigned S=A;S;S=(S-1)&A){bool bad=true;for(int j=0;j<13;j++)if(!(A>>j&1)){int s=0;for(int i=0;i<13;i++)if(S>>i&1)s+=sq.count(mod(i-j,13));if(s%2){bad=false;break;}}if(bad)for(unsigned P=S;;P=(P-1)&S){if(P&(S&-S))all.insert({A,S,P});if(!P)break;}}
 for(int row=0;row<32;row++){string ac=r.next(),dc=r.next();int val=r.num();need(ac.size()==6&&dc.size()==6,"orbit width");unsigned A=0,S=0,P=0;for(int i=0;i<6;i++){int a=isdigit(ac[i])?ac[i]-'0':ac[i]-'a'+10;need(a<13&&a>=0,"orbit label");A|=1u<<a;if(dc[i]!='0'){need(dc[i]=='+'||dc[i]=='-',"orbit sign");S|=1u<<a;if(dc[i]=='+')P|=1u<<a;}}need(popcount(A)==6&&all.count(canonical(A,S,P)),"orbit event");need(value(A,S,P)==val&&val!=0,"orbit residue");set<Event>orbit;for(int u:sq)for(int v=0;v<13;v++){unsigned aa=0,ss=0,pp=0;for(int i=0;i<13;i++){int j=(u*i+v)%13;if(A>>i&1)aa|=1u<<j;if(S>>i&1)ss|=1u<<j;if(P>>i&1)pp|=1u<<j;}need(value(aa,ss,pp)==mod(val*u*u*u*u*u,13),"affine covariance");orbit.insert(canonical(aa,ss,pp));}need(orbit.size()==78,"orbit stabilizer");for(auto e:orbit)need(covered.insert(e).second,"overlapping orbits");}
 need(covered==all&&all.size()==2496,"orbit completeness");cout<<"PASS orbit_representatives=32 orbit_size=78 covered_signed_events="<<all.size()<<"\n";}
using Row=vector<Rat>;
Rat hval(const string&key,const vector<Rat>&p){int n=13,q=3,j=stoi(key.substr(1));if(key[0]=='B'){Rat s(0);for(int l=0;l<=j;l++)s+=Rat(Int(binom(n,j)*binom(j,l)*( ((j-l)%2)?-1:1))*ipow(q,l))*p[n-l];return s;}if(key[0]=='S'){Rat s(0);for(int l=0;l<=n;l++){long coef=0;for(int a=0;a<=l;a++)coef+=((a%2)?-1:1)*binom(l,a)*binom(n-l,j-a);s+=Rat(Int(binom(n,l)*coef))*p[l];}return s;}if(key[0]=='C')return Rat(2)*p[n-j]-p[j];if(key[0]=='D')return Rat(3)*p[j]-p[j+1];throw runtime_error("LP label");}
Row row(const string&key){vector<Rat>p(14);for(int l=0;l<=6;l++)p[l]=ratio(Int(1),ipow(3,l));Rat c=hval(key,p);Row r={c};for(int l=7;l<=13;l++){p[l]=ratio(Int(1),ipow(3,13-l));r.push_back(hval(key,p)-c);p[l]=Rat(0);}return r;}
void emitlp(){vector<string>labels={"B1","B3","B4","B5","S12","S13","C1","D8"};vector<string>ys={"48/3887","24/299","21/299","105/299","243/598","33/598","17/3887","6/299"};cout<<"\\begin{verbatim}\nLP 8\n";for(int i=0;i<8;i++){Row r=row(labels[i]);Rat norm(0);for(auto x:r){if(x<0)x=-x;if(x>norm)norm=x;}cout<<labels[i]<<" "<<str(rat(ys[i])/norm)<<"\n";}cout<<"CONSTANT -1/23322\n\\end{verbatim}\n";}
void lp(const string&H){Reader r(H+"/appendix_rank_lp.tex");need(r.next()=="LP","LP header");int n=r.num();Row total(8);for(int i=0;i<n;i++){string key=r.next();Rat w=rat(r.next());need(w>=0,"negative dual multiplier");Row a=row(key);for(int j=0;j<8;j++)total[j]+=w*a[j];}need(r.next()=="CONSTANT","constant header");Rat constant=rat(r.next());need(total[0]==constant&&constant<0,"LP negative constant");for(int i=1;i<8;i++)need(total[i]==0,"LP variable coefficient");Rat shadow(0);for(int i=0;i<=5;i++)shadow+=ratio(Int(((i%2)?-1:1)*binom(11,i)),ipow(4,i));need(shadow==ratio(Int(-27),Int(512)),"A1 certificate");cout<<"PASS printed_LP_dual="<<str(constant)<<" A1_swap_coefficient="<<str(shadow)<<"\n";}
void n15_resources(const string&H){Reader r(H+"/appendix_n15_resources.tex");int count=0;set<int> seen;
 while(r.more()){
  need(r.next()=="STABILIZER","N15 stabilizer record");int n=r.num(),p=r.num(),block=r.num(),ng=r.num();
  need(n==15&&block==1&&((p==5&&ng==14)||(p==7&&ng==15)),"N15 resource parameters");need(seen.insert(p).second,"duplicate N15 resource");
  Mat s;for(int i=0;i<ng;i++)s.push_back(digits(r.next(),2*n,p));
  need(rankf(s,p)==ng,"N15 generator rank");
  for(auto&a:s)for(auto&b:s){int z=0;for(int i=0;i<n;i++)z+=a[i]*b[n+i]-a[n+i]*b[i];need(mod(z,p)==0,"N15 generator commutation");}
  int cuts=0;for(unsigned mask=0;mask<(1u<<n);mask++)if(popcount(mask)==7){Mat outside;for(auto&row:s){vector<int>v;for(int half=0;half<2;half++)for(int j=0;j<n;j++)if(!(mask>>j&1))v.push_back(row[half*n+j]);outside.push_back(v);}need(rankf(outside,p)==ng,"N15 uniformity");cuts++;}
  cout<<"PASS N15_resource dimension="<<p<<" rank="<<(p==5?5:1)<<" cuts="<<cuts<<"\n";count++;
 }
 need(count==2,"both N15 resources checked");
}
void ranksandbound(){int rs[2][4]={{1,8,64,512},{27,96,768,6144}};long long mx=0;for(int j=0;j<2;j++)for(int i=0;i<4;i++){int r=(1<<i)*(j?3:1);mx=max(mx,175LL*r*rs[j][i]);}need(mx==25804800,"N15 bound");for(int p:{1000003,999979,999961}){for(int d=2;d*d<=p;d++)need(p%d!=0,"composite reduction prime");need(p%3==1,"nonsplit prime");}cout<<"PASS N15_bound="<<mx<<" split_primes=1000003,999979,999961\n";
 map<int,int>ranks={{1,1},{2,16},{3,9},{4,4},{6,64},{12,36}};int count=0,last=0;for(int d=2;d<=3000;d++){int m=d,a=0,b=0;while(m%2==0){m/=2;a++;}while(m%3==0){m/=3;b++;}int r=(a<3?(1<<a):1)*(b<2?(b?3:1):1);bool covered=d/r>=ranks[r]||d==26;if(!covered){count++;last=d;}if(d>=421&&d<=431)need(covered,"N13 bridge");}need(count==43&&last==420,"N13 coverage count");cout<<"PASS N13_threshold=421 uncovered=43 last=420 (direct_residual_rule_and_d26)\n";}
int main(int argc,char**argv){try{if(argc==2&&string(argv[1])=="--emit-lp"){emitlp();return 0;}need(argc==2,"argument: appendix directory");string H=argv[1];pure4(H);seeds(H);tag(H);d30(H);orbits(H);lp(H);n15_resources(H);ranksandbound();}catch(exception&e){cerr<<"FAILED "<<e.what()<<"\n";return 1;}}
