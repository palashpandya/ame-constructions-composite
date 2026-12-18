#include <algorithm>
#include <stdexcept>
#include <string>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
void require(bool ok){ if(!ok) throw runtime_error("verification failed"); }

void verify(int n, int residual, int bound, int last_gap, map<int,int> seeds) {
    vector<int> prime(bound+1);
    vector<bool> parent(bound+1);
    vector<long long> rank(bound+1, 100000000);
    for(int p=2;p<=bound;++p) if(!prime[p])
        for(int i=p;i<=bound;i+=p) prime[i]=p;
    parent[1]=true;
    rank[1]=1;
    for(auto [d,r]:seeds) rank[d]=r;
    long long tail=0;
    int gap=0, gaps=0;
    cout<<n<<" uncovered by these inputs";
    for(int d=2;d<=bound;++d) {
        int p=prime[d], rest=d;
        while(rest%p==0) rest/=p;
        int cutoff=p==2 ? (n==15?16:32) : (n==15?9:5);
        parent[d]=parent[rest] && d/rest>=cutoff;
        if(rest==1 && d>=(n==15?7:5)) rank[d]=1;
        if(residual%d==0) tail=max(tail,d*rank[d]);
        if(rank[d]>1) {gap=d; ++gaps; cout<<' '<<d;}
        // d is the larger factor. Both ranks are final at this point.
        for(int j=2;j<=d && j*d<=bound;++j) {
            bool lift=(parent[d] && d>=rank[j]) || (parent[j] && j>=rank[d]);
            rank[d*j]=min(rank[d*j], lift?1LL:rank[d]*rank[j]);
        }
    }
    cout<<endl<<n<<" tail "<<tail<<" last gap "<<gap<<" count "<<gaps<<endl;
    require(gaps==(n==15?27:180));
    require(tail==bound && gap==last_gap);
}
int main(){
    verify(15,840,1680,210,{{2,8},{3,9},{4,4},{5,5},{6,24},{10,10},{12,6},{15,9},{20,2},{28,1},
                             {30,8},{35,1},{40,1},{42,8},{60,9},{140,1},{420,1},{840,1}});
    verify(17,48,1536,1524,{{2,64},{3,27},{4,64},{6,216},{12,128},{24,9},{48,9}});
}
