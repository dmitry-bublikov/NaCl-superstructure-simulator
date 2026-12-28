// Standalone regression test; not part of the production solver build.
#include "HNF_filter.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

using namespace hnf_filter;
using Mask = std::uint32_t;
static Mask bit(int i) { return Mask{1}<<i; }
static int pop(Mask m) { int n=0; for(;m;m&=m-1) ++n; return n; }
static Site reduce(Site v, const Hnf& h) {
    for(int i=0;i<3;++i) {
        int q=v[i]/h[i][i]; if(v[i]%h[i][i]<0)--q;
        for(int j=i;j<3;++j) v[j]-=q*h[i][j];
    }
    return v;
}
static int mod(int a,int b) { return (a%b+b)%b; }
int main() {
    const std::vector<int> expected_parents={53,52,49,48,47,43,44,45,46,42,38,39,40,27,29,30,31,35,24,25,18,19,21,14,7};
    assert(parents()==expected_parents);
    std::set<int> seen;
    int tested=0;
    for(int p:parents()) {
        Filter f(p), all(p,Mode::All), exact(p,Mode::Exact);
        const auto s=canonical_sites(p); int n=f.size();
        const auto& h=class_info(p).hnf;
        std::map<Site,int> site_index;
        for(int i=0;i<n;++i) site_index[s[i]]=i;
        auto plus=[&](int i,int j){
            Site v{}; for(int k=0;k<3;++k)v[k]=s[i][k]+s[j][k];
            return site_index.at(reduce(v,h));
        };
        // Independent closure algorithm: add a generator and all pair sums.
        std::set<Mask> groups{1u}; std::vector<Mask> queue{1u};
        for(std::size_t k=0;k<queue.size();++k) for(int g=1;g<n;++g) {
            Mask m=queue[k]|bit(g), old=0;
            while(m!=old) {
                old=m;
                for(int i=0;i<n;++i)if(old&bit(i))for(int j=0;j<n;++j)if(old&bit(j))m|=bit(plus(i,j));
            }
            if(groups.insert(m).second)queue.push_back(m);
        }
        std::set<int> recovered;
        for(Mask m:groups) {
            // Indicator of a subgroup has exactly that translation stabilizer.
            std::vector<int> c(n), a(n,2), unique(n);
            std::iota(unique.begin(),unique.end(),0);
            for(int i=0;i<n;++i)c[i]=(m&bit(i))?1:3;
            const int id=f.minimum_hnf(c,a);
            assert(class_info(id).n==n/pop(m));
            assert(f.accepts(c,a)==(owner(id)==p));
            assert(all.accepts(c,a)==(id<=53));
            Filter manual_scope(p,Mode::Manual,{});
            assert(manual_scope.accepts(c,a)==(id<=53));
            assert(exact.accepts(c,a)==(id==p));
            // Periodicity must preserve BOTH sublattices.
            assert(f.minimum_hnf(c,unique)==p);
            assert(f.minimum_hnf(unique,c)==p);
            // Arbitrary reversed cation site order must yield identical class.
            auto rev_s=s; std::reverse(rev_s.begin(),rev_s.end());
            auto rev_c=c; std::reverse(rev_c.begin(),rev_c.end());
            Filter reversed(p,Mode::Assigned,{},rev_s,s);
            assert(reversed.minimum_hnf(rev_c,a)==id);
            recovered.insert(id); ++tested;
        }
        assert(std::vector<int>(recovered.begin(),recovered.end())==covered_classes(p));
        for(int id:assigned_classes(p)) {assert(seen.insert(id).second);assert(owner(id)==p);}
        for(int id:excluded_classes(p))assert(owner(id)!=p);
    }
    assert(seen.size()==53);
    assert(owner(54)==0 && owner(55)==0);
    assert((excluded_classes(53)==std::vector<int>{54}));
    assert(std::find(excluded_classes(49).begin(),excluded_classes(49).end(),55)!=excluded_classes(49).end());
    assert((assigned_classes(43)==std::vector<int>{5,9,20,43}));
    assert((excluded_classes(43)==std::vector<int>{1,2}));
    // HNF 43 solver order: r=-2*n1+3*n2+2*n3 modulo 12.
    std::vector<Site> cyclic(12);
    for(const auto& v:canonical_sites(43))cyclic[mod(-2*v[0]+3*v[1]+2*v[2],12)]=v;
    Filter f43(43,Mode::Assigned,{},cyclic,cyclic);
    Filter manual(43,Mode::Manual,{20},cyclic,cyclic);
    std::array<int,12> c{},a{}; a.fill(2); c.fill(1); std::fill(c.begin()+6,c.end(),3);
    int raw=0, balanced=0, retained=0, manually_retained=0; std::map<int,int> counts;
    do {
        ++raw; bool ok=true;
        // Anion at (1/2,0,0) in conventional cubic coordinates.
        // Its six nearest cation offsets in cyclic r coordinates:
        for(int r=0;r<12;++r){
            int sum=0;for(int d:{0,2,3,4,5,7})sum+=c[(r+d)%12];
            if(sum!=12){ok=false;break;}
        }
        if(!ok)continue;
        ++balanced; ++counts[f43.minimum_hnf(c,a)];
        retained+=f43.accepts(c,a); manually_retained+=manual.accepts(c,a);
    }while(std::next_permutation(c.begin(),c.end()));
    assert(raw==924 && balanced==20 && retained==18 && manually_retained==2);
    assert(counts.size()==2 && counts[2]==2 && counts[20]==18);
    bool caught=false;try {Filter bad(43,Mode::Manual,{53});}catch(const std::invalid_argument&){caught=true;}assert(caught);
    caught=false;try {f43.accepts(std::vector<int>(11),std::vector<int>(12));}catch(const std::invalid_argument&){caught=true;}assert(caught);
    auto bad_order=cyclic;bad_order[1]=bad_order[0];caught=false;try {Filter bad(43,Mode::All,{},bad_order);}catch(const std::invalid_argument&){caught=true;}assert(caught);
    std::cout<<"PASS: 25 parents; 53 assigned periods; diagnostic 54/55 rejected in all modes; "<<tested<<" translation subgroups tested.\n";
    std::cout<<"HNF 43: "<<raw<<" assignments, "<<balanced<<" balanced, "<<retained<<" retained; HNF 2: "<<counts[2]<<", HNF 20: "<<counts[20]<<".\n";
}
