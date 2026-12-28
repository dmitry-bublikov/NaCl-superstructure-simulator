// Independent exhaustive oracle: no symmetry reduction, dense ranks or ordered DP.
// g++ tests/test_hnf24.cpp HNF_common.cpp HNF/HNF_24_a.cpp HNF/HNF_24_c.cpp -I. -O3 -std=c++17 -pthread -o test-hnf24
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
using X=std::array<int,7>;
using Octs=std::array<std::array<int,6>,7>;
constexpr int N=7;
V cart(V n) {return {n[1]+n[2],n[0]+n[2],n[0]+n[1]};}
V prim(V r) {
    assert((r[0]+r[1]+r[2])%2==0);
    return {(r[1]+r[2]-r[0])/2,(r[0]+r[2]-r[1])/2,(r[0]+r[1]-r[2])/2};
}
bool lattice_member(V r) {
    const int H[3][3]={{1,0,0},{0,1,2},{0,0,7}};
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
        V r=cart({0,0,i}); --r[0];
        for(int k=0;k<6;++k) {
            V v=r; for(int j=0;j<3;++j) v[j]+=directions[k][j];
            v=prim(v); int hits=0;
            for(int p=0;p<N;++p) {
                V diff=v; diff[2]-=p;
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
void check(bool cat) {
    const int nc=cat?4:8, cc=cat?8:4;
    const auto octs=geometry(cat);
    std::map<X,std::set<X>> sums_by_neighbor;
    std::set<X> center_assignments;
    all(nc,[&](X q){
        X s{};for(int i=0;i<N;++i)for(int j:octs[i])s[i]+=q[j];
        sums_by_neighbor[sorted(q)].insert(sorted(s));
    });
    all(cc,[&](X q){center_assignments.insert(sorted(q));});
    // Sorted sum vectors suffice; explicit subset enumeration plus uncrossing gives the exact threshold.
    std::array<std::vector<unsigned>,N+1> masks;
    for(unsigned mask=0;mask<(1u<<N);++mask) {
        int pop=0;for(unsigned t=mask;t;t&=t-1)++pop;
        masks[pop].push_back(mask);
    }
    std::map<X,std::vector<unsigned char>> oracle;
    std::uint64_t patterns=0;
    for(const auto& entry:sums_by_neighbor) for(const X& s:entry.second) {
        ++patterns;
        if(oracle.find(s)!=oracle.end())continue;
        auto& row=oracle[s];
        row.reserve(center_assignments.size());
        for(const X& c:center_assignments) {
            int first=0; while(first<N && c[first]==0) ++first;
            // Every possible choice of occupied-center positions among the
            // sorted sums is tried. For a fixed subset, sorted pairing is
            // optimal by the elementary bottleneck uncrossing inequality.
            // This oracle uses explicit subsets, not the solver's DP.
            int best=42;
            for(unsigned mask:masks[N-first]) {
                int j=first,d=0;
                for(int i=0;i<N && d<best;++i)if(mask&(1u<<i))
                    d=std::max(d,std::abs(s[i]-6*c[j++]));
                best=std::min(best,d);if(!best)break;
            }
            row.push_back(static_cast<unsigned char>(best));
        }
    }
    const auto& solver=cat?HNF_24_c:HNF_24_a;
    std::vector<std::unique_ptr<RunContext>> contexts;
    for(int d=0;d<=42;++d)contexts.emplace_back(new RunContext(24,7,d,solver.center));
    RunContext huge(24,7,100000000,solver.center);
    std::array<int,43> accepted{},neutral_accepted{};
    int neutral=0, cases=0;
    for(const auto& entry:sums_by_neighbor) {
        const auto& n=entry.first;
        std::vector<unsigned char> best(center_assignments.size(),42);
        for(const auto& s:entry.second) {
            const auto& row=oracle.at(s);
            for(std::size_t j=0;j<row.size();++j)best[j]=std::min(best[j],row[j]);
        }
        std::size_t k=0;
        for(const auto& group:center_assignments) {
            const auto& c=group; int threshold=best[k++];
            const auto st=hist(n,c,cat);
            const bool en=total(n)==total(c);
            ++cases;neutral+=en;
            for(int d=0;d<=42;++d) {
                const bool expected=d>=threshold;
                if(solver.solve(st,*contexts[d])!=expected) {
                    std::cerr<<"Mismatch direction="<<(cat?'c':'a')<<" D="<<d<<" threshold="<<threshold<<"\n";std::exit(1);
                }
                accepted[d]+=expected;neutral_accepted[d]+=expected&&en;
            }
            if(!solver.solve(st,huge)){std::cerr<<"Large D mismatch\n";std::exit(1);}
        }
    }
    assert(cases==411840);
    std::cout<<"CELL 24 "<<(cat?'c':'a')<<": "<<cases<<" histograms; neutral="<<neutral
             <<"; distinct (neighbor histogram, sorted sums)="<<patterns
             <<"; distinct sorted sums="<<oracle.size()<<"\n";
    std::cout<<"D all neutral\n";
    for(int d=0;d<=42;++d)std::cout<<d<<' '<<accepted[d]<<' '<<neutral_accepted[d]<<'\n';
    std::cout<<"Checks (D=0..42 and 100000000): "<<static_cast<long long>(cases)*44<<"; mismatches=0\n";
}
int main(){check(false);check(true);}
