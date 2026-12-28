// Independent oracle: all neutral pairs + deterministic nonneutral sample.
// No symmetry reduction, dense ranks or ordered DP; independent fixed-D greedy interval matching.
// g++ tests/test_hnf40.cpp HNF_common.cpp HNF/HNF_40_a.cpp HNF/HNF_40_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf40
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <vector>
using V=std::array<int,3>;
using X=std::array<int,9>;
using Octs=std::array<std::array<int,6>,9>;
constexpr int N=9;
V cart(V n) {return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r) {
    assert((r[0]+r[1]+r[2])%2==0);
    return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};
}
bool lattice_member(V r) {
    const int H[3][3]={{1,1,2},{0,3,0},{0,0,3}};
    for(int i=0;i<3;++i) {
        if(r[i]%H[i][i]) return false;
        int a=r[i]/H[i][i];
        for(int j=i;j<3;++j) r[j]-=a*H[i][j];
    }
    return r==V{0,0,0};
}
Octs geometry(bool cation) {
    Octs a{},c{};
    const V directions[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(int i=0;i<N;++i) {
        V r=cart(V{0,i/3,i%3}); --r[0];
        for(int k=0;k<6;++k) {
            V v=r; for(int j=0;j<3;++j) v[j]+=directions[k][j];
            v=prim(v); int hits=0;
            for(int p=0;p<N;++p) {
                V diff=v; diff[1]-=p/3; diff[2]-=p%3;
                if(lattice_member(diff)) {a[i][k]=p; ++hits;}
            }
            assert(hits==1);
        }
    }
    std::array<int,N> counts{};
    for(int i=0;i<N;++i) for(int j:a[i]) c[j][counts[j]++]=i;
    for(int k:counts) assert(k==6);
    return cation?c:a;
}
X sorted(X q) {std::sort(q.begin(),q.end());return q;}
template<class F> void all(int classes,F f) {
    X x{};
    int count=1;for(int i=0;i<N;++i)count*=classes;
    for(int i=0;i<count;++i) {
        int k=i;for(auto& v:x){v=k%classes;k/=classes;} f(x);
    }
}
int total(const X& q){return std::accumulate(q.begin(),q.end(),0);}
Stoichiometry hist(const X& n,const X& c,bool cat) {
    Stoichiometry out;
    if(cat){for(int q:c)++out.cation[q];for(int q:n)++out.anion[q];}
    else{for(int q:n)++out.cation[q];for(int q:c)++out.anion[q];}
    return out;
}
void gen(int i,int low,int classes,X& x,std::vector<X>& out) {
    if(i==N){out.push_back(x);return;}
    for(int q=low;q<classes;++q){x[i]=q;gen(i+1,q,classes,x,out);}
}
std::vector<X> histograms(int classes) {X x{};std::vector<X> out;gen(0,0,classes,x,out);return out;}
void check(bool cat) {
    const int nc=cat?4:8, cc=cat?8:4;
    const auto octs=geometry(cat);
    // Grid coordinates (i,j) -> quotient (u,v)=(i+j,2*j) mod 3.
    // Center shift differs for the two directions (M and M^T).
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        int u=(i+j+(cat?2:1))%3, v=2*j%3;
        std::array<int,N> observed{};
        for(int n:octs[3*u+v]) ++observed[n];
        for(int k=0;k<3;++k) for(int l=0;l<3;++l) {
            int p=3*((k+l)%3)+(2*l)%3;
            assert(observed[p]==int(i==k)+int(j==l));
        }
    }
    const auto nh=histograms(nc),ch=histograms(cc);
    const auto& solver=cat?HNF_40_c:HNF_40_a;
    assert(solver.cell==40 && solver.sites==9 && solver.row_hnf==(std::array<std::array<int,3>,3>{{{1,1,2},{0,3,0},{0,0,3}}}));
    std::vector<std::unique_ptr<RunContext>> contexts;
    for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(40,9,d,solver.center));
    RunContext huge(40,9,100000000,solver.center);
    std::array<int,43> accepted{},neutral_accepted{};
    int neutral=0,cases=0; std::uint64_t permutations=0;
    for(std::size_t ni=0;ni<nh.size();++ni) {
        const X& n=nh[ni]; const int qtotal=total(n);
        std::vector<std::size_t> selected;
        for(std::size_t j=0;j<ch.size();++j)
            if(total(ch[j])==qtotal) selected.push_back(j);
        // Deterministic nonneutral sample in addition to ALL neutral pairs.
        if(ni%(cat?7:211)==0) {
            for(int k=0;k<4;++k) {
                std::size_t j=(ni*137+std::size_t(k)*73+17)%ch.size();
                if(total(ch[j])!=qtotal && std::find(selected.begin(),selected.end(),j)==selected.end())selected.push_back(j);
            }
        }
        if(selected.empty())continue;
        X q=n;std::vector<X> patterns;
        do {
            X sums{};for(int i=0;i<N;++i)for(int j:octs[i])sums[i]+=q[j];
            patterns.push_back(sorted(sums));++permutations;
        } while(std::next_permutation(q.begin(),q.end()));
        std::sort(patterns.begin(),patterns.end());patterns.erase(std::unique(patterns.begin(),patterns.end()),patterns.end());
        for(auto j:selected) {
            const X& c=ch[j];
            int first=0;while(first<N && c[first]==0)++first;
            int best=42;
            for(const auto& sums:patterns) {
                // Independent fixed-D interval matching: process occupied centers
                // in increasing charge order and take the first available sum.
                auto feasible=[&](int d) {
                    int i=0;
                    for(int k=first;k<N;++k) {
                        while(i<N && sums[i]<6*c[k]-d)++i;
                        if(i==N || sums[i]>6*c[k]+d) return false;
                        ++i;
                    }
                    return true;
                };
                if(best==0)break;
                if(!feasible(best-1))continue;
                int lo=0,hi=best-1;
                while(lo<hi){int d=(lo+hi)/2;if(feasible(d))hi=d;else lo=d+1;}
                best=lo;
            }
            const bool en=qtotal==total(c); const auto st=hist(n,c,cat);
            ++cases;neutral+=en;
            for(int d=0;d<=42;++d) {
                bool expected=d>=best;
                if(solver.solve(st,*contexts[d])!=expected){std::cerr<<"Mismatch "<<(cat?'c':'a')<<" D="<<d<<" threshold="<<best<<" neighbor=";for(int z:n)std::cerr<<z<<",";std::cerr<<" center=";for(int z:c)std::cerr<<z<<",";std::cerr<<"\n";std::exit(1);}
                accepted[d]+=expected;neutral_accepted[d]+=expected&&en;
            }
            if(!solver.solve(st,huge)){std::cerr<<"Large D mismatch\n";std::exit(1);}
        }
    }
    std::cout<<"CELL 40 "<<(cat?'c':'a')<<": "<<cases<<" histogram pairs; neutral="<<neutral<<"; nonneutral sample="<<cases-neutral<<"; neighbor permutations="<<permutations<<"\n";
    std::cout<<"D all neutral\n";
    for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<' '<<neutral_accepted[d]<<'\n';
    std::cout<<"Checks (D=0..42 and 100000000): "<<static_cast<long long>(cases)*44<<"; mismatches=0\n"<<std::flush;
}
int main(){check(false);check(true);}
