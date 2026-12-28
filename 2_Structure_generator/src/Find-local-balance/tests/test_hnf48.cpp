// Independent geometry + full neutral D=0 oracle by exact rank-13 minor inversion;
// sampled arbitrary D oracle by unreduced permutations and monotone minimax DP.
// g++ tests/test_hnf48.cpp HNF_common.cpp HNF/HNF_48_a.cpp HNF/HNF_48_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf48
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
constexpr int N=14;
using X=std::array<int,N>;
using Matrix=std::array<X,N>;
using Pair=std::pair<X,X>; // cation charges, anion magnitudes, both sorted
V cart(V n){return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r){assert((r[0]+r[1]+r[2])%2==0);return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};}
bool member(V r){const int H[3][3]={{1,0,3},{0,1,5},{0,0,14}};for(int i=0;i<3;++i){if(r[i]%H[i][i])return false;int a=r[i]/H[i][i];for(int j=i;j<3;++j)r[j]-=a*H[i][j];}return r==V{0,0,0};}
int label(V r){return ((r[2]-3*r[0]-5*r[1])%14+14)%14;}
Matrix geometry(){
    std::array<V,N> reps{};for(int u=0;u<1;++u)for(int v=0;v<14;++v)reps[label({0,u,v})]={0,u,v};
    Matrix m{};const V dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<N;++i){V r=cart(reps[i]);--r[0];for(auto d:dirs){V v=r;for(int k=0;k<3;++k)v[k]+=d[k];v=prim(v);int hits=0;for(int j=0;j<N;++j){V diff=v;for(int k=0;k<3;++k)diff[k]-=reps[j][k];if(member(diff)){++m[i][j];++hits;}}assert(hits==1);}}
    const X row{1,1,1,0,0,1,0,0,0,0,1,0,0,1};
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)assert(m[i][j]==row[(j-i+N)%N]);
    return m;
}
X sorted(X q){std::sort(q.begin(),q.end());return q;}
int total(const X& q){return std::accumulate(q.begin(),q.end(),0);}
Stoichiometry hist(const Pair& p){Stoichiometry s;for(int z:p.first)++s.cation[z];for(int z:p.second)++s.anion[z];return s;}
void gen(int i,int low,int classes,X& x,std::vector<X>& out){if(i==N){out.push_back(x);return;}for(int q=low;q<classes;++q){x[i]=q;gen(i+1,q,classes,x,out);}}
std::vector<X> histograms(int classes){X x{};std::vector<X> out;gen(0,0,classes,x,out);return out;}
// Independent strict oracle: all 4^14 anion assignments, forward product
// and exact rank-13 minor inverse. No mod-6 motif enumeration.
std::array<std::set<Pair>,2> strict_oracle(const Matrix& m){
    constexpr int B[13][13]={{26,-6,-4,-24,20,-12,14,-12,20,-24,-4,-6,26},{0,6,24,-6,-18,6,0,0,-6,18,6,-24,-6},{20,0,-4,6,8,-24,14,-6,14,-24,8,6,-4},{-30,30,0,24,-18,24,-42,30,-30,42,-24,18,-24},{2,-12,2,0,20,-6,14,-30,26,-30,14,-6,20},{-6,-12,12,6,0,12,0,6,-30,30,-6,0,-12},{14,0,-28,0,14,0,14,0,14,-42,14,0,14},{-12,6,18,-18,-6,12,0,12,-6,24,-24,6,-12},{14,-6,-10,6,-10,-6,14,0,20,-18,8,-18,20},{-6,0,18,-6,6,-18,0,6,0,24,6,-6,-24},{2,12,-28,18,-10,18,-28,12,2,0,-4,24,-4},{-30,12,12,0,-6,6,0,-12,-12,30,0,6,-6},{20,-30,2,-6,14,-12,14,-6,2,-30,20,0,26}};
    for(int i=0;i<13;++i)for(int j=0;j<13;++j){int v=0;for(int k=0;k<13;++k)v+=m[i][k]*B[k][j];assert(v==42*int(i==j));}
    for(int i=0;i<N;++i){int v=0,w=0;for(int k=0;k<N;++k){int d=k%2?-1:1;v+=m[i][k]*d;w+=m[k][i]*d;}assert(v==0&&w==0);}
    std::array<std::set<Pair>,2> out;
    std::array<std::array<int,6>,N> neighbors{};
    for(int i=0;i<N;++i){int k=0;for(int j=0;j<N;++j)for(int z=0;z<m[j][i];++z)neighbors[i][k++]=j;assert(k==6);}
    for(unsigned code=0;code<(1u<<(2*N));++code){X a{},q{},c{};unsigned n=code;int alt=0;for(int i=0;i<N;++i){a[i]=n&3u;n>>=2;alt+=(i%2?-1:1)*a[i];}
        bool ok=true;for(int i=0;i<N;++i){int v=0;for(int j:neighbors[i])v+=a[j];if(v%6){ok=false;break;}c[i]=v/6;}
        if(ok)out[1].insert({sorted(c),sorted(a)});
        if(alt)continue;
        ok=true;for(int i=0;i<13;++i){int v=0;for(int j=0;j<13;++j)v+=B[i][j]*a[j];if(v%7){ok=false;break;}q[i]=v/7;}
        if(!ok)continue;
        // q[13]=0 particular solution; full integer kernel shifts by t*(-1)^i.
        int lo=-100,hi=100;for(int i=0;i<N;++i){if(i%2){lo=std::max(lo,q[i]-7);hi=std::min(hi,q[i]);}else{lo=std::max(lo,-q[i]);hi=std::min(hi,7-q[i]);}}
        for(int t=lo;t<=hi;++t){X x=q;for(int i=0;i<N;++i)x[i]+=(i%2?-t:t);
            for(int i=0;i<N;++i){int v=0;for(int j=0;j<N;++j)v+=m[i][j]*x[j];assert(v==6*a[i]);}
            out[0].insert({sorted(x),sorted(a)});
        }
    }
    return out;
}
// Oracle for arbitrary D: enumerate every distinct neighbor permutation, no
// rotation/reflection pruning. At vacancy centers allow skipping local sums.
int oracle_threshold(const Pair& p,bool cat,const Matrix& m){
    X q=cat?p.second:p.first, c=cat?p.first:p.second;int first=0;while(first<N&&c[first]==0)++first;
    if(first==N)return 0;int best=42;
    do{X s{};for(int i=0;i<N;++i)for(int j=0;j<N;++j)s[i]+=(cat?m[j][i]:m[i][j])*q[j];std::sort(s.begin(),s.end());int d=0;
        if(first==0){for(int i=0;i<N;++i)d=std::max(d,std::abs(s[i]-6*c[i]));}
        else{std::array<int,N+1> dp{};dp.fill(100);dp[0]=0;int k=N-first;for(int v:s)for(int j=k;j>=1;--j)dp[j]=std::min(dp[j],std::max(dp[j-1],std::abs(v-6*c[first+j-1])));d=dp[k];}
        best=std::min(best,d);if(best==0)break;
    }while(std::next_permutation(q.begin(),q.end()));return best;
}
void print_pair(std::ostream& out,const Pair& p){for(int z:p.first)out<<z;out<<' ';for(int z:p.second)out<<z;}
int main(int argc,char** argv){
    auto m=geometry();auto strict=strict_oracle(m);auto qs=histograms(8),as=histograms(4);std::vector<Pair> neutral;
    std::array<std::vector<X>,99> by_total;for(const auto& a:as)by_total[total(a)].push_back(a);
    for(const auto& q:qs)for(const auto& a:by_total[total(q)])neutral.emplace_back(q,a);
    std::ofstream data(argc>1?argv[1]:"hnf48_oracle.txt");assert(data);
    std::cout<<"Neutral histogram pairs: "<<neutral.size()<<"\n";
    // All strict neutral pairs, independent rank-13 minor inversion / forward oracle. Check
    // exact sets and export reference for CLI, not just counts.
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_48_c:HNF_48_a;assert(sol.cell==48&&sol.sites==N);assert((sol.row_hnf==std::array<std::array<int,3>,3>{{{1,0,3},{0,1,5},{0,0,14}}}));RunContext ctx(48,N,0,sol.center);std::size_t count=0;
        for(const auto& p:neutral){bool expected=strict[mode].count(p)!=0;bool got=sol.solve(hist(p),ctx);if(got!=expected){std::cerr<<"strict mismatch "<<mode<<' ';print_pair(std::cerr,p);return 1;}if(expected){++count;data<<"strict "<<mode<<' ';print_pair(data,p);data<<'\n';}}
        std::cout<<"Strict mode "<<(mode?'c':'a')<<": "<<count<<" / "<<neutral.size()<<" accepted, mismatches=0\n";
    }
    std::mt19937 rng(4802026);std::set<Pair> sample;
    // Sample all neutral ranges and nonneutral cases, including exact witnesses
    // and vacancy edge cases. Deterministic seed; both modes use same sample.
    auto manageable=[](const X& q){long long n=87178291200LL;std::array<int,8> h{};for(int z:q)++h[z];for(int k:h)for(int i=2;i<=k;++i)n/=i;return n<=60000;};
    // Full raw permutation oracle on a deterministic, bounded sample.
    for(int i=0;i<40;){const auto& p=neutral[rng()%neutral.size()];if(manageable(p.first)&&manageable(p.second)){sample.insert(p);++i;}}
    for(int i=0;i<30;){Pair p{qs[rng()%qs.size()],as[rng()%as.size()]};if(manageable(p.first)&&manageable(p.second)){sample.insert(p);++i;}}
    for(const auto& set:strict){int k=0;for(const auto& p:set)if(manageable(p.first)&&manageable(p.second)&&k++%7==0)sample.insert(p);}
    X zero{},ones{},threes{},sevens{};ones.fill(1);threes.fill(3);sevens.fill(7);
    sample.insert({ones,zero});sample.insert({zero,ones});sample.insert({sevens,threes});
    std::size_t sample_neutral=0;for(const auto& p:sample)sample_neutral+=total(p.first)==total(p.second);
    std::cout<<"Arbitrary D sample: "<<sample.size()<<" pairs; neutral="<<sample_neutral<<", nonneutral="<<sample.size()-sample_neutral<<"\n"<<std::flush;
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_48_c:HNF_48_a;std::vector<std::unique_ptr<RunContext>> contexts;for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(48,N,d,sol.center));RunContext huge(48,N,100000000,sol.center);
        std::array<int,43> accepted{};
        for(const auto& p:sample){int best=oracle_threshold(p,mode!=0,m);auto st=hist(p);for(int d=0;d<=42;++d){bool expected=d>=best;bool got=sol.solve(st,*contexts[d]);if(got!=expected){std::cerr<<"sample mismatch mode="<<mode<<" D="<<d<<" threshold="<<best<<' ';print_pair(std::cerr,p);return 2;}accepted[d]+=got;}
            assert(sol.solve(st,huge));data<<"sample "<<mode<<' ';print_pair(data,p);data<<' '<<best<<'\n';
        }
        std::cout<<"Sample mode "<<(mode?'c':'a')<<": "<<sample.size()*44<<" checks, mismatches=0\nD / sample accepted\n";for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<'\n';std::cout<<std::flush;
    }
    std::cout<<"Total comparisons: "<<2*neutral.size()+2*sample.size()*44<<"; mismatches=0\n";
}
