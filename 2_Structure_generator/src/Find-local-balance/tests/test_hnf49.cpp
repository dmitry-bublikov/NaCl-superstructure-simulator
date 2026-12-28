// Independent geometry + full neutral D=0 oracle by paired-sum inversion;
// sampled arbitrary D oracle by unreduced permutations and monotone minimax DP.
// g++ tests/test_hnf49.cpp HNF_common.cpp HNF/HNF_49_a.cpp HNF/HNF_49_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf49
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
constexpr int N=16;
using X=std::array<int,N>;
using Matrix=std::array<X,N>;
using Pair=std::pair<X,X>; // cation charges, anion magnitudes, both sorted
V cart(V n){return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r){assert((r[0]+r[1]+r[2])%2==0);return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};}
bool member(V r){const int H[3][3]={{1,0,3},{0,2,4},{0,0,8}};for(int i=0;i<3;++i){if(r[i]%H[i][i])return false;int a=r[i]/H[i][i];for(int j=i;j<3;++j)r[j]-=a*H[i][j];}return r==V{0,0,0};}
int label(V r){return 8*((r[1]%2+2)%2)+((r[2]-3*r[0]-2*r[1])%8+8)%8;}
Matrix geometry(){
    std::array<V,N> reps{};for(int u=0;u<2;++u)for(int v=0;v<8;++v)reps[label({0,u,v})]={0,u,v};
    Matrix m{};const V dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<N;++i){V r=cart(reps[i]);--r[0];for(auto d:dirs){V v=r;for(int k=0;k<3;++k)v[k]+=d[k];v=prim(v);int hits=0;for(int j=0;j<N;++j){V diff=v;for(int k=0;k<3;++k)diff[k]-=reps[j][k];if(member(diff)){++m[i][j];++hits;}}assert(hits==1);}}
    const X row{1,0,0,0,1,0,0,1,0,0,1,0,0,0,1,1};
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)assert(m[i][j]==row[8*((j/8-i/8+2)%2)+(j%8-i%8+8)%8]);
    return m;
}
X sorted(X q){std::sort(q.begin(),q.end());return q;}
int total(const X& q){return std::accumulate(q.begin(),q.end(),0);}
Stoichiometry hist(const Pair& p){Stoichiometry s;for(int z:p.first)++s.cation[z];for(int z:p.second)++s.anion[z];return s;}
void gen(int i,int low,int classes,X& x,std::vector<X>& out){if(i==N){out.push_back(x);return;}for(int q=low;q<classes;++q){x[i]=q;gen(i+1,q,classes,x,out);}}
std::vector<X> histograms(int classes){X x{};std::vector<X> out;gen(0,0,classes,x,out);return out;}
// Independent strict oracle inverts summed-layer equations for center-pair
// sums, then assigns each of the two charges of each neighbor pair directly.
// Does not use forward group-pair patterns or mod-6 filters.
using Four=std::array<int,4>;
using H=std::array<int,8>;
using GroupKey=std::pair<Four,int>;
std::map<GroupKey,std::set<H>> memo;
const std::set<H>& group_inverse(Four x,int T){
    std::sort(x.begin(),x.end());auto [it,fresh]=memo.try_emplace({x,T});if(!fresh)return it->second;
    H h{};auto rec=[&](auto&& self,int i,int d)->void{
        if(i==4){if(d==T)it->second.insert(h);return;}
        for(int a=std::max(0,x[i]-7);a<=std::min(7,x[i]);++a){int b=x[i]-a;++h[a];++h[b];self(self,i+1,d+(i%2?-1:1)*(a-b));--h[a];--h[b];}
    };rec(rec,0,0);return it->second;
}
std::array<std::set<Pair>,2> strict_oracle(const Matrix& m){
    // Check geometry-derived sum and difference equations for every basis vector.
    for(int j=0;j<N;++j)for(int r=0;r<8;++r){
        int x[8]{},d[8]{};x[j%8]=1;d[j%8]=j<8?1:-1;
        int P=0,T=0;for(int k=r%2;k<8;k+=2){P+=x[k];T+=((k/2-r/2)%2?-1:1)*d[k];}
        P+=2*x[(r+7)%8];assert(m[r][j]+m[r+8][j]==P);assert(m[r][j]-m[r+8][j]==T);
    }
    std::vector<Four> sums;for(int a=0;a<=6;++a)for(int b=a;b<=6;++b)for(int c=b;c<=6;++c)for(int d=c;d<=6;++d)sums.push_back({a,b,c,d});
    std::array<std::set<Pair>,2> out;
    for(const auto& te:sums)for(const auto& to:sums){
        int A=std::accumulate(te.begin(),te.end(),0),B=std::accumulate(to.begin(),to.end(),0);
        int E=2*A-B,O=2*B-A;if(E<0||O<0||E%2||O%2)continue;
        Four xe{},xo{};bool ok=true;for(int i=0;i<4;++i){xe[i]=3*to[i]-O/2;xo[i]=3*te[i]-E/2;if(xe[i]<0||xe[i]>14||xo[i]<0||xo[i]>14)ok=false;}if(!ok)continue;
        for(int w=0;w<=3;++w)for(int v=0;v<=3;++v){
            X a{};ok=true;for(int i=0;i<4;++i){if((te[i]+w)%2||(to[i]+v)%2||te[i]<w||to[i]<v||te[i]+w>6||to[i]+v>6){ok=false;break;}a[2*i]=(te[i]+w)/2;a[2*i+1]=(te[i]-w)/2;a[8+2*i]=(to[i]+v)/2;a[9+2*i]=(to[i]-v)/2;}
            if(!ok)continue;a=sorted(a);
            for(const auto& he:group_inverse(xe,6*w))for(const auto& ho:group_inverse(xo,6*v)){
                X q{};int k=0;for(int z=0;z<8;++z)for(int n=0;n<he[z]+ho[z];++n)q[k++]=z;out[0].insert({q,a});
            }
        }
    }
    // Reverse direction: exact center charges cannot exceed 3. M^T is a
    // row permutation of M, verified directly from geometry.
    for(int i=0;i<N;++i)for(int j=0;j<N;++j){int k=8*(1-i/8)+(i%8+2)%8;assert(m[j][i]==m[k][j]);}
    for(const auto& p:out[0])if(p.first.back()<=3)out[1].insert({p.second,p.first});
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
    std::array<std::vector<X>,113> by_total;for(const auto& a:as)by_total[total(a)].push_back(a);
    for(const auto& q:qs)for(const auto& a:by_total[total(q)])neutral.emplace_back(q,a);
    std::ofstream data(argc>1?argv[1]:"hnf49_oracle.txt");assert(data);
    std::cout<<"Neutral histogram pairs: "<<neutral.size()<<"\n";
    // All strict neutral pairs, independent paired-sum inverse oracle. Check
    // exact sets and export reference for CLI, not just counts.
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_49_c:HNF_49_a;assert(sol.cell==49&&sol.sites==N);assert((sol.row_hnf==std::array<std::array<int,3>,3>{{{1,0,3},{0,2,4},{0,0,8}}}));RunContext ctx(49,N,0,sol.center);std::size_t count=0;
        for(const auto& p:neutral){bool expected=strict[mode].count(p)!=0;bool got=sol.solve(hist(p),ctx);if(got!=expected){std::cerr<<"strict mismatch "<<mode<<' ';print_pair(std::cerr,p);return 1;}if(expected){++count;data<<"strict "<<mode<<' ';print_pair(data,p);data<<'\n';}}
        std::cout<<"Strict mode "<<(mode?'c':'a')<<": "<<count<<" / "<<neutral.size()<<" accepted, mismatches=0\n";
    }
    std::mt19937 rng(4902026);std::set<Pair> sample;
    // Sample all neutral ranges and nonneutral cases, including exact witnesses
    // and vacancy edge cases. Deterministic seed; both modes use same sample.
    auto manageable=[](const X& q){long long n=20922789888000LL;std::array<int,8> h{};for(int z:q)++h[z];for(int k:h)for(int i=2;i<=k;++i)n/=i;return n<=30000;};
    // Full raw permutation oracle on a deterministic, bounded sample.
    for(int attempt=0;attempt<200000&&sample.size()<32;++attempt){const auto& p=neutral[rng()%neutral.size()];if(manageable(p.first)&&manageable(p.second))sample.insert(p);}
    auto sample_count=sample.size();for(int attempt=0;attempt<200000&&sample.size()<sample_count+24;++attempt){Pair p{qs[rng()%qs.size()],as[rng()%as.size()]};if(manageable(p.first)&&manageable(p.second))sample.insert(p);}
    for(int i=0;i<20;++i){X q{},a{};q.fill(rng()%5);a.fill(rng()%4);for(int j=0;j<3;++j){q[rng()%N]=rng()%8;a[rng()%N]=rng()%4;}Pair p{sorted(q),sorted(a)};if(manageable(p.first)&&manageable(p.second))sample.insert(p);}
    for(const auto& set:strict){int k=0;for(const auto& p:set)if(manageable(p.first)&&manageable(p.second)&&k++%7==0)sample.insert(p);}
    X zero{},ones{},threes{},sevens{};ones.fill(1);threes.fill(3);sevens.fill(7);
    sample.insert({ones,zero});sample.insert({zero,ones});sample.insert({sevens,threes});
    std::size_t sample_neutral=0;for(const auto& p:sample)sample_neutral+=total(p.first)==total(p.second);
    std::cout<<"Arbitrary D sample: "<<sample.size()<<" pairs; neutral="<<sample_neutral<<", nonneutral="<<sample.size()-sample_neutral<<"\n"<<std::flush;
    for(int mode=0;mode<2;++mode){const auto& sol=mode?HNF_49_c:HNF_49_a;std::vector<std::unique_ptr<RunContext>> contexts;for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(49,N,d,sol.center));RunContext huge(49,N,100000000,sol.center);
        std::array<int,43> accepted{};
        for(const auto& p:sample){int best=oracle_threshold(p,mode!=0,m);auto st=hist(p);for(int d=0;d<=42;++d){bool expected=d>=best;bool got=sol.solve(st,*contexts[d]);if(got!=expected){std::cerr<<"sample mismatch mode="<<mode<<" D="<<d<<" threshold="<<best<<' ';print_pair(std::cerr,p);return 2;}accepted[d]+=got;}
            assert(sol.solve(st,huge));data<<"sample "<<mode<<' ';print_pair(data,p);data<<' '<<best<<'\n';
        }
        std::cout<<"Sample mode "<<(mode?'c':'a')<<": "<<sample.size()*44<<" checks, mismatches=0\nD / sample accepted\n";for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<'\n';std::cout<<std::flush;
    }
    std::cout<<"Total comparisons: "<<2*neutral.size()+2*sample.size()*44<<"; mismatches=0\n";
}
