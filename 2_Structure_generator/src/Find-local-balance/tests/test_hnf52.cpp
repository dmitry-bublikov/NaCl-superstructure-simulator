// Independent geometry + direct modular residue scan for full neutral D=0;
// sampled arbitrary D oracle by unreduced permutations and monotone minimax DP.
// g++ tests/test_hnf52.cpp HNF_common.cpp HNF/HNF_52_a.cpp HNF/HNF_52_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf52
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
constexpr int N=20;
using X=std::array<int,N>;
using Matrix=std::array<X,N>;
using Pair=std::pair<X,X>; // cation charges, anion magnitudes, both sorted
V cart(V n){return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r){assert((r[0]+r[1]+r[2])%2==0);return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};}
bool member(V r){const int H[3][3]={{1,0,3},{0,1,12},{0,0,20}};for(int i=0;i<3;++i){if(r[i]%H[i][i])return false;int a=r[i]/H[i][i];for(int j=i;j<3;++j)r[j]-=a*H[i][j];}return r==V{0,0,0};}
int label(V r){return ((r[2]-3*r[0]-12*r[1])%20+20)%20;}
Matrix geometry(){
    std::array<V,N> reps{};for(int u=0;u<1;++u)for(int v=0;v<20;++v)reps[label({0,u,v})]={0,u,v};
    Matrix m{};const V dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<N;++i){V r=cart(reps[i]);--r[0];for(auto d:dirs){V v=r;for(int k=0;k<3;++k)v[k]+=d[k];v=prim(v);int hits=0;for(int j=0;j<N;++j){V diff=v;for(int k=0;k<3;++k)diff[k]-=reps[j][k];if(member(diff)){++m[i][j];++hits;}}assert(hits==1);}}
    const X row{1,0,0,0,0,0,0,0,1,1,0,0,1,0,0,0,1,0,0,1};
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)assert(m[i][j]==row[(j-i+N)%N]);
    return m;
}
X sorted(X q){std::sort(q.begin(),q.end());return q;}
int total(const X& q){return std::accumulate(q.begin(),q.end(),0);}
Stoichiometry hist(const Pair& p){Stoichiometry s;for(int z:p.first)++s.cation[z];for(int z:p.second)++s.anion[z];return s;}
void gen(int i,int low,int classes,X& x,std::vector<X>& out){if(i==N){out.push_back(x);return;}for(int q=low;q<classes;++q){x[i]=q;gen(i+1,q,classes,x,out);}}
std::vector<X> histograms(int classes){X x{};std::vector<X> out;gen(0,0,classes,x,out);return out;}
// Independent strict oracle: directly scan the period-ten residue space.
int modular_rank(Matrix a,int p){
    int r=0;for(int j=0;j<N&&r<N;++j){int k=r;while(k<N&&a[k][j]%p==0)++k;if(k==N)continue;
        std::swap(a[k],a[r]);int inv=a[r][j]==1?1:2;for(int& x:a[r])x=x*inv%p;
        for(int i=0;i<N;++i)if(i!=r){int d=a[i][j];for(int c=0;c<N;++c)a[i][c]=(a[i][c]-d*a[r][c]+2*p)%p;}++r;
    }return r;
}
std::array<std::set<Pair>,2> strict_oracle(const Matrix& m){
    assert(modular_rank(m,2)==18&&modular_rank(m,3)==15);
    std::array<std::array<int,6>,N> neighbors{};
    for(int i=0;i<N;++i){int k=0;for(int j=0;j<N;++j){assert(m[j][i]==m[(i+12)%N][j]);for(int z=0;z<m[i][j];++z)neighbors[i][k++]=j;}assert(k==6);}
    std::array<std::set<Pair>,2> out;X r{},q{};std::size_t residues=0,lifts=0,exact=0;
    // The 972 solutions found exhaust the entire mod-6 kernel by its size.
    for(unsigned code=0;code<60466176u;++code){
        unsigned v=code;for(int i=0;i<10;++i){r[i]=r[i+10]=v%6;v/=6;}
        bool ok=true;for(int i=0;i<N;++i){int s=0;for(int j:neighbors[i])s+=r[j];if(s%6){ok=false;break;}}
        if(!ok)continue;++residues;
        auto rec=[&](auto&& self,int i)->void{
            if(i==N){++lifts;X a{};for(int k=0;k<N;++k){int s=0;for(int j:neighbors[k])s+=q[j];assert(s%6==0);if(s/6>3)return;a[k]=s/6;}
                ++exact;auto qs=sorted(q),as=sorted(a);out[0].insert({qs,as});if(qs.back()<=3)out[1].insert({as,qs});return;}
            for(int z=r[i];z<=7;z+=6){q[i]=z;self(self,i+1);}
        };rec(rec,0);
    }
    assert(residues==972&&lifts==3182814);
    std::cout<<"Direct residue scan: 60466176 vectors; valid="<<residues<<", lifts="<<lifts<<", exact a assignments="<<exact<<"\n"<<std::flush;
    return out;
}
// Oracle for arbitrary D: enumerate every distinct neighbor permutation, no
// rotation/reflection pruning. At vacancy centers allow skipping local sums.
int oracle_threshold(const Pair& p,bool cat,const Matrix& m){
    X q=cat?p.second:p.first, c=cat?p.first:p.second;int first=0;while(first<N&&c[first]==0)++first;
    if(first==N)return 0;int best=42;
    std::array<std::array<int,6>,N> nn{};for(int i=0;i<N;++i){int k=0;for(int j=0;j<N;++j)for(int z=0;z<(cat?m[j][i]:m[i][j]);++z)nn[i][k++]=j;assert(k==6);}
    do{X s{};for(int i=0;i<N;++i)for(int j:nn[i])s[i]+=q[j];std::sort(s.begin(),s.end());int d=0;
        if(first==0){for(int i=0;i<N;++i)d=std::max(d,std::abs(s[i]-6*c[i]));}
        else{std::array<int,N+1> dp{};dp.fill(100);dp[0]=0;int k=N-first;for(int v:s)for(int j=k;j>=1;--j)dp[j]=std::min(dp[j],std::max(dp[j-1],std::abs(v-6*c[first+j-1])));d=dp[k];}
        best=std::min(best,d);if(best==0)break;
    }while(std::next_permutation(q.begin(),q.end()));return best;
}
void print_pair(std::ostream& out,const Pair& p){for(int z:p.first)out<<z;out<<' ';for(int z:p.second)out<<z;}
int main(int argc,char** argv){
    auto m=geometry();auto strict=strict_oracle(m);auto qs=histograms(8),as=histograms(4);
    std::array<std::vector<X>,141> by_total,small_a;for(const auto& a:as)by_total[total(a)].push_back(a);
    auto manageable=[](const X& q){long long n=2432902008176640000LL;std::array<int,8> h{};for(int z:q)++h[z];for(int k:h)for(int i=2;i<=k;++i)n/=i;return n<=30000;};
    std::vector<X> small_q,small_an;for(const auto& a:as)if(manageable(a)){small_a[total(a)].push_back(a);small_an.push_back(a);}
    std::size_t neutral_count=0;for(const auto& q:qs){neutral_count+=by_total[total(q)].size();if(manageable(q))small_q.push_back(q);}
    std::ofstream data(argc>1?argv[1]:"hnf52_oracle.txt");assert(data);
    std::cout<<"Neutral histogram pairs: "<<neutral_count<<"\n"<<std::flush;
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_52_c:HNF_52_a;assert(sol.cell==52&&sol.sites==N);assert((sol.row_hnf==std::array<std::array<int,3>,3>{{{1,0,3},{0,1,12},{0,0,20}}}));RunContext ctx(52,N,0,sol.center);std::size_t count=0;
        for(const auto& q:qs)for(const auto& a:by_total[total(q)]){Pair p{q,a};bool expected=strict[mode].count(p)!=0;bool got=sol.solve(hist(p),ctx);if(got!=expected){std::cerr<<"strict mismatch "<<mode<<' ';print_pair(std::cerr,p);return 1;}if(expected){++count;data<<"strict "<<mode<<' ';print_pair(data,p);data<<'\n';}}
        assert(count==strict[mode].size());std::cout<<"Strict mode "<<(mode?'c':'a')<<": "<<count<<" / "<<neutral_count<<" accepted, mismatches=0\n"<<std::flush;
    }
    std::mt19937 rng(5202026);std::set<Pair> sample;
    for(int attempt=0;attempt<200000&&sample.size()<32;++attempt){const auto& q=small_q[rng()%small_q.size()];auto& aa=small_a[total(q)];if(!aa.empty())sample.insert({q,aa[rng()%aa.size()]});}
    auto sample_count=sample.size();for(int attempt=0;attempt<200000&&sample.size()<sample_count+24;++attempt){Pair p{small_q[rng()%small_q.size()],small_an[rng()%small_an.size()]};if(total(p.first)!=total(p.second))sample.insert(p);}
    for(int i=0;i<20;++i){X q{},a{};q.fill(rng()%5);a.fill(rng()%4);for(int j=0;j<3;++j){q[rng()%N]=rng()%8;a[rng()%N]=rng()%4;}Pair p{sorted(q),sorted(a)};if(manageable(p.first)&&manageable(p.second))sample.insert(p);}
    for(const auto& set:strict){int k=0;for(const auto& p:set)if(manageable(p.first)&&manageable(p.second)&&k++%7==0)sample.insert(p);}
    X zero{},ones{},threes{},sevens{};ones.fill(1);threes.fill(3);sevens.fill(7);
    sample.insert({ones,zero});sample.insert({zero,ones});sample.insert({sevens,threes});
    std::size_t sample_neutral=0;for(const auto& p:sample)sample_neutral+=total(p.first)==total(p.second);
    std::cout<<"Arbitrary D sample: "<<sample.size()<<" pairs; neutral="<<sample_neutral<<", nonneutral="<<sample.size()-sample_neutral<<"\n"<<std::flush;
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_52_c:HNF_52_a;std::vector<std::unique_ptr<RunContext>> contexts;for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(52,N,d,sol.center));RunContext huge(52,N,100000000,sol.center);
        std::array<int,43> accepted{};
        for(const auto& p:sample){int best=oracle_threshold(p,mode!=0,m);auto st=hist(p);for(int d=0;d<=42;++d){bool expected=d>=best;bool got=sol.solve(st,*contexts[d]);if(got!=expected){std::cerr<<"sample mismatch mode="<<mode<<" D="<<d<<" threshold="<<best<<' ';print_pair(std::cerr,p);return 2;}accepted[d]+=got;}
            assert(sol.solve(st,huge));data<<"sample "<<mode<<' ';print_pair(data,p);data<<' '<<best<<'\n';
        }
        std::cout<<"Sample mode "<<(mode?'c':'a')<<": "<<sample.size()*44<<" checks, mismatches=0\nD / sample accepted\n";for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<'\n';std::cout<<std::flush;
    }
    std::cout<<"Total comparisons: "<<2*neutral_count+2*sample.size()*44<<"; mismatches=0\n";
}
