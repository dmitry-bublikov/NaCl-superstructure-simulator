// Independent geometry + full neutral D=0 oracle by forward differences;
// sampled arbitrary D oracle by unreduced permutations and monotone minimax DP.
// g++ tests/test_hnf43.cpp HNF_common.cpp HNF/HNF_43_a.cpp HNF/HNF_43_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf43
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <vector>
using V=std::array<int,3>;
constexpr int N=12;
using X=std::array<int,N>;
using Matrix=std::array<X,N>;
using Pair=std::pair<X,X>; // cation charges, anion magnitudes, both sorted
V cart(V n){return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r){assert((r[0]+r[1]+r[2])%2==0);return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};}
bool member(V r){const int H[3][3]={{1,0,1},{0,2,3},{0,0,6}};for(int i=0;i<3;++i){if(r[i]%H[i][i])return false;int a=r[i]/H[i][i];for(int j=i;j<3;++j)r[j]-=a*H[i][j];}return r==V{0,0,0};}
int label(V r){return ((-2*r[0]+3*r[1]+2*r[2])%12+12)%12;}
Matrix geometry(){
    std::array<V,N> reps{};for(int u=0;u<2;++u)for(int v=0;v<6;++v)reps[label({0,u,v})]={0,u,v};
    Matrix m{};const V dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<N;++i){V r=cart(reps[i]);--r[0];for(auto d:dirs){V v=r;for(int k=0;k<3;++k)v[k]+=d[k];v=prim(v);int hits=0;for(int j=0;j<N;++j){V diff=v;for(int k=0;k<3;++k)diff[k]-=reps[j][k];if(member(diff)){++m[i][j];++hits;}}assert(hits==1);}}
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)assert(m[i][j]==int((j-i+N)%N==0||(j-i+N)%N==5||(j-i+N)%N==7||(j-i+N)%N==8||(j-i+N)%N==9||(j-i+N)%N==10));
    return m;
}
X sorted(X q){std::sort(q.begin(),q.end());return q;}
int total(const X& q){return std::accumulate(q.begin(),q.end(),0);}
Stoichiometry hist(const Pair& p){Stoichiometry s;for(int z:p.first)++s.cation[z];for(int z:p.second)++s.anion[z];return s;}
void gen(int i,int low,int classes,X& x,std::vector<X>& out){if(i==N){out.push_back(x);return;}for(int q=low;q<classes;++q){x[i]=q;gen(i+1,q,classes,x,out);}}
std::vector<X> histograms(int classes){X x{};std::vector<X> out;gen(0,0,classes,x,out);return out;}
// Forward oracle: enumerate all signed pair differences and reconstruct
// geometric local sums directly, then enumerate all possible pair bases.
// This does not use the inverse matrix or the solver's pair-matching routine.
using Diff=std::array<int,6>;
using Key=std::pair<Diff,int>;
std::array<std::set<Pair>,2> strict_oracle(const Matrix& m){
    // Check geometry pair complement and certify GF(3) kernel: rank 7
    // is not required: the 6x6 difference block has full rank mod 3.
    int a[6][6]{};
    for(int i=0;i<6;++i)for(int j=0;j<6;++j){assert(m[i][j]+m[i][j+6]==1);assert(m[i][j]+m[i+6][j]==1);a[i][j]=(m[i][j]-m[i][j+6]+3)%3;}
    for(int j=0;j<6;++j){int k=j;while(k<6&&!a[k][j])++k;assert(k<6);for(int l=0;l<6;++l)std::swap(a[k][l],a[j][l]);int inv=a[j][j];for(int l=0;l<6;++l)a[j][l]=a[j][l]*inv%3;for(k=0;k<6;++k)if(k!=j){int t=a[k][j];for(int l=0;l<6;++l)a[k][l]=(a[k][l]-t*a[j][l]+6)%3;}}
    std::array<std::set<Pair>,2> out;
    for(int mode=0;mode<2;++mode){int maxq=mode?3:7,maxc=mode?7:3;std::map<Key,std::set<X>> patterns;
        int radix=2*(maxq/3)+1, lim=1;for(int i=0;i<6;++i)lim*=radix;
        for(int code=0;code<lim;++code){Diff d{},absd{};X q{},s{};int n=code;
            for(int i=0;i<6;++i){d[i]=3*(n%radix-maxq/3);n/=radix;absd[i]=std::abs(d[i]);q[i]=std::max(0,d[i]);q[i+6]=std::max(0,-d[i]);}
            std::sort(absd.begin(),absd.end());int base=total(q);
            for(int i=0;i<N;++i)for(int j=0;j<N;++j)s[i]+=(mode?m[j][i]:m[i][j])*q[j];
            // Every pair receives a common added base. Each row sees one
            // member of every pair, so the common shift is (Q-base)/2.
            for(int Q=base;Q<=36&&Q<=N*maxq;Q+=2){if(Q%6)continue;X c{};bool ok=true;for(int i=0;i<N;++i){int v=s[i]+(Q-base)/2;if(v%6||v/6>maxc){ok=false;break;}c[i]=v/6;}if(ok)patterns[{absd,Q}].insert(sorted(c));}
        }
        // Independent exhaustive enumeration of pair bases for each pattern.
        for(const auto& item:patterns){const auto& d=item.first.first;int Q=item.first.second;X q{};
            auto rec=[&](auto&& self,int i,int left)->void{if(i==6){if(left)return;X nq=sorted(q);for(const auto& c:item.second){if(mode)out[mode].insert({c,nq});else out[mode].insert({nq,c});}return;}for(int z=0;z+d[i]<=maxq&&2*z+d[i]<=left;++z){q[i]=z;q[i+6]=z+d[i];self(self,i+1,left-2*z-d[i]);}};
            rec(rec,0,Q);
        }
    }
    return out;
}
// Oracle for arbitrary D: enumerate every distinct neighbor permutation, no
// rotation/reflection pruning. At vacancy centers allow skipping local sums.
int oracle_threshold(const Pair& p,bool cat,const Matrix& m){
    X q=cat?p.second:p.first, c=cat?p.first:p.second;int first=0;while(first<N&&c[first]==0)++first;
    if(first==N)return 0;int best=42;
    do{X s{};for(int i=0;i<N;++i)for(int j=0;j<N;++j)if(cat?m[j][i]:m[i][j])s[i]+=q[j];std::sort(s.begin(),s.end());int d=0;
        if(first==0){for(int i=0;i<N;++i)d=std::max(d,std::abs(s[i]-6*c[i]));}
        else{std::array<int,N+1> dp{};dp.fill(100);dp[0]=0;int k=N-first;for(int v:s)for(int j=k;j>=1;--j)dp[j]=std::min(dp[j],std::max(dp[j-1],std::abs(v-6*c[first+j-1])));d=dp[k];}
        best=std::min(best,d);if(best==0)break;
    }while(std::next_permutation(q.begin(),q.end()));return best;
}
void print_pair(std::ostream& out,const Pair& p){for(int z:p.first)out<<z;out<<' ';for(int z:p.second)out<<z;}
int main(int argc,char** argv){
    auto m=geometry();auto strict=strict_oracle(m);auto qs=histograms(8),as=histograms(4);std::vector<Pair> neutral;
    std::array<std::vector<X>,85> by_total;for(const auto& a:as)by_total[total(a)].push_back(a);
    for(const auto& q:qs)for(const auto& a:by_total[total(q)])neutral.emplace_back(q,a);
    std::ofstream data(argc>1?argv[1]:"hnf43_oracle.txt");assert(data);
    std::cout<<"Neutral histogram pairs: "<<neutral.size()<<"\n";
    // All strict neutral pairs, independent forward oracle. Check
    // exact sets and export reference for CLI, not just counts.
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_43_c:HNF_43_a;assert(sol.cell==43&&sol.sites==N);assert((sol.row_hnf==std::array<std::array<int,3>,3>{{{1,0,1},{0,2,3},{0,0,6}}}));RunContext ctx(43,N,0,sol.center);std::size_t count=0;
        for(const auto& p:neutral){bool expected=strict[mode].count(p)!=0;bool got=sol.solve(hist(p),ctx);if(got!=expected){std::cerr<<"strict mismatch "<<mode<<' ';print_pair(std::cerr,p);return 1;}if(expected){++count;data<<"strict "<<mode<<' ';print_pair(data,p);data<<'\n';}}
        std::cout<<"Strict mode "<<(mode?'c':'a')<<": "<<count<<" / "<<neutral.size()<<" accepted, mismatches=0\n";
    }
    std::mt19937 rng(4302026);std::set<Pair> sample;
    // Sample all neutral ranges and nonneutral cases, including exact witnesses
    // and vacancy edge cases. Deterministic seed; both modes use same sample.
    auto manageable=[](const X& q){long long n=479001600;std::array<int,8> h{};for(int z:q)++h[z];for(int k:h)for(int i=2;i<=k;++i)n/=i;return n<=150000;};
    // Full raw permutation oracle on a deterministic, bounded sample.
    for(int i=0;i<70;){const auto& p=neutral[rng()%neutral.size()];if(manageable(p.first)&&manageable(p.second)){sample.insert(p);++i;}}
    for(int i=0;i<50;){Pair p{qs[rng()%qs.size()],as[rng()%as.size()]};if(manageable(p.first)&&manageable(p.second)){sample.insert(p);++i;}}
    for(const auto& set:strict){int k=0;for(const auto& p:set)if(manageable(p.first)&&manageable(p.second)&&k++%7==0)sample.insert(p);}
    X zero{},ones{},threes{},sevens{};ones.fill(1);threes.fill(3);sevens.fill(7);
    sample.insert({ones,zero});sample.insert({zero,ones});sample.insert({sevens,threes});
    std::size_t sample_neutral=0;for(const auto& p:sample)sample_neutral+=total(p.first)==total(p.second);
    std::cout<<"Arbitrary D sample: "<<sample.size()<<" pairs; neutral="<<sample_neutral<<", nonneutral="<<sample.size()-sample_neutral<<"\n"<<std::flush;
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_43_c:HNF_43_a;std::vector<std::unique_ptr<RunContext>> contexts;for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(43,N,d,sol.center));RunContext huge(43,N,100000000,sol.center);
        std::array<int,43> accepted{};
        for(const auto& p:sample){int best=oracle_threshold(p,mode!=0,m);auto st=hist(p);for(int d=0;d<=42;++d){bool expected=d>=best;bool got=sol.solve(st,*contexts[d]);if(got!=expected){std::cerr<<"sample mismatch mode="<<mode<<" D="<<d<<" threshold="<<best<<' ';print_pair(std::cerr,p);return 2;}accepted[d]+=got;}
            assert(sol.solve(st,huge));data<<"sample "<<mode<<' ';print_pair(data,p);data<<' '<<best<<'\n';
        }
        std::cout<<"Sample mode "<<(mode?'c':'a')<<": "<<sample.size()*44<<" checks, mismatches=0\nD / sample accepted\n";for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<'\n';std::cout<<std::flush;
    }
    std::cout<<"Total comparisons: "<<2*neutral.size()+2*sample.size()*44<<"; mismatches=0\n";
}
