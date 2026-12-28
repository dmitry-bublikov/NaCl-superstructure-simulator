// Independent geometry + full neutral D=0 oracle by exact inversion;
// sampled arbitrary D oracle by unreduced permutations and monotone minimax DP.
// g++ tests/test_hnf42.cpp HNF_common.cpp HNF/HNF_42_a.cpp HNF/HNF_42_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf42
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
constexpr int N=10;
using X=std::array<int,N>;
using Matrix=std::array<X,N>;
using Pair=std::pair<X,X>; // cation charges, anion magnitudes, both sorted
V cart(V n){return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r){assert((r[0]+r[1]+r[2])%2==0);return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};}
bool member(V r){const int H[3][3]={{1,1,0},{0,2,2},{0,0,5}};for(int i=0;i<3;++i){if(r[i]%H[i][i])return false;int a=r[i]/H[i][i];for(int j=i;j<3;++j)r[j]-=a*H[i][j];}return r==V{0,0,0};}
int label(V r){return ((-3*r[0]+3*r[1]+2*r[2])%10+10)%10;}
Matrix geometry(){
    std::array<V,N> reps{};for(int u=0;u<2;++u)for(int v=0;v<5;++v)reps[label({0,u,v})]={0,u,v};
    Matrix m{};const V dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<N;++i){V r=cart(reps[i]);--r[0];for(auto d:dirs){V v=r;for(int k=0;k<3;++k)v[k]+=d[k];v=prim(v);int hits=0;for(int j=0;j<N;++j){V diff=v;for(int k=0;k<3;++k)diff[k]-=reps[j][k];if(member(diff)){++m[i][j];++hits;}}assert(hits==1);}}
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)assert(m[i][j]==int((j-i+N)%N==0||(j-i+N)%N==2||(j-i+N)%N==4||(j-i+N)%N==5||(j-i+N)%N==7||(j-i+N)%N==8));
    return m;
}
X sorted(X q){std::sort(q.begin(),q.end());return q;}
int total(const X& q){return std::accumulate(q.begin(),q.end(),0);}
Stoichiometry hist(const Pair& p){Stoichiometry s;for(int z:p.first)++s.cation[z];for(int z:p.second)++s.anion[z];return s;}
void gen(int i,int low,int classes,X& x,std::vector<X>& out){if(i==N){out.push_back(x);return;}for(int q=low;q<classes;++q){x[i]=q;gen(i+1,q,classes,x,out);}}
std::vector<X> histograms(int classes){X x{};std::vector<X> out;gen(0,0,classes,x,out);return out;}
std::array<std::set<Pair>,2> strict_oracle(const Matrix& m){
    const X row{-2,1,4,1,-2,1,4,1,-2,-5};Matrix b{};
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)b[i][j]=row[(j-i+N)%N];
    // Verify integer matrix B=6*M^{-1} against the independently built geometry.
    for(int i=0;i<N;++i)for(int j=0;j<N;++j){int v=0;for(int k=0;k<N;++k)v+=m[i][k]*b[k][j];assert(v==6*int(i==j));}
    std::array<std::set<Pair>,2> out;
    for(int code=0;code<(1<<(2*N));++code){X a{},q{},c{};int n=code;for(int& z:a){z=n%4;n/=4;}
        bool valid=true;for(int i=0;i<N;++i){for(int j=0;j<N;++j)q[i]+=b[i][j]*a[j];if(q[i]<0||q[i]>7){valid=false;break;}}
        if(valid){assert(total(q)==total(a));out[0].insert({sorted(q),sorted(a)});}
        valid=true;for(int i=0;i<N;++i){for(int j=0;j<N;++j)c[i]+=m[j][i]*a[j];if(c[i]%6||c[i]/6>7){valid=false;break;}c[i]/=6;}
        if(valid){assert(total(c)==total(a));out[1].insert({sorted(c),sorted(a)});}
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
    std::array<std::vector<X>,71> by_total;for(const auto& a:as)by_total[total(a)].push_back(a);
    for(const auto& q:qs)for(const auto& a:by_total[total(q)])neutral.emplace_back(q,a);
    std::ofstream data(argc>1?argv[1]:"hnf42_oracle.txt");assert(data);
    std::cout<<"Neutral histogram pairs: "<<neutral.size()<<"\n";
    // All strict neutral pairs, independent inverse/forward oracle. Check
    // exact sets and export reference for CLI, not just counts.
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_42_c:HNF_42_a;assert(sol.cell==42&&sol.sites==N);assert((sol.row_hnf==std::array<std::array<int,3>,3>{{{1,1,0},{0,2,2},{0,0,5}}}));RunContext ctx(42,N,0,sol.center);std::size_t count=0;
        for(const auto& p:neutral){bool expected=strict[mode].count(p)!=0;bool got=sol.solve(hist(p),ctx);if(got!=expected){std::cerr<<"strict mismatch "<<mode<<' ';print_pair(std::cerr,p);return 1;}if(expected){++count;data<<"strict "<<mode<<' ';print_pair(data,p);data<<'\n';}}
        std::cout<<"Strict mode "<<(mode?'c':'a')<<": "<<count<<" / "<<neutral.size()<<" accepted, mismatches=0\n";
    }
    std::mt19937 rng(4202026);std::set<Pair> sample;
    // Sample all neutral ranges and nonneutral cases, including exact witnesses
    // and vacancy edge cases. Deterministic seed; both modes use same sample.
    for(int i=0;i<160;++i)sample.insert(neutral[rng()%neutral.size()]);
    for(int i=0;i<120;++i)sample.insert({qs[rng()%qs.size()],as[rng()%as.size()]});
    for(const auto& set:strict)sample.insert(set.begin(),set.end());
    X zero{},ones{},threes{},sevens{};ones.fill(1);threes.fill(3);sevens.fill(7);
    sample.insert({ones,zero});sample.insert({zero,ones});sample.insert({sevens,threes});
    std::size_t sample_neutral=0;for(const auto& p:sample)sample_neutral+=total(p.first)==total(p.second);
    std::cout<<"Arbitrary D sample: "<<sample.size()<<" pairs; neutral="<<sample_neutral<<", nonneutral="<<sample.size()-sample_neutral<<"\n"<<std::flush;
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_42_c:HNF_42_a;std::vector<std::unique_ptr<RunContext>> contexts;for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(42,N,d,sol.center));RunContext huge(42,N,100000000,sol.center);
        std::array<int,43> accepted{};
        for(const auto& p:sample){int best=oracle_threshold(p,mode!=0,m);auto st=hist(p);for(int d=0;d<=42;++d){bool expected=d>=best;bool got=sol.solve(st,*contexts[d]);if(got!=expected){std::cerr<<"sample mismatch mode="<<mode<<" D="<<d<<" threshold="<<best<<' ';print_pair(std::cerr,p);return 2;}accepted[d]+=got;}
            assert(sol.solve(st,huge));data<<"sample "<<mode<<' ';print_pair(data,p);data<<' '<<best<<'\n';
        }
        std::cout<<"Sample mode "<<(mode?'c':'a')<<": "<<sample.size()*44<<" checks, mismatches=0\nD / sample accepted\n";for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<'\n';std::cout<<std::flush;
    }
    std::cout<<"Total comparisons: "<<2*neutral.size()+2*sample.size()*44<<"; mismatches=0\n";
}
