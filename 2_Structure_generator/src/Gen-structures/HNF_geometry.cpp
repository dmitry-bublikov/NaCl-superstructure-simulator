#include "HNF_geometry.h"
#include <algorithm>
#include <stdexcept>
namespace gen {
Geometry::Geometry(int p):parent(p),n(hnf_filter::class_info(p).n),hnf(hnf_filter::class_info(p).hnf),sites(hnf_filter::canonical_sites(p)),anion_to_cation(n,std::vector<int>(n)),cation_to_anion(n,std::vector<int>(n)) {
    const auto& parents=hnf_filter::parents();
    if(std::find(parents.begin(),parents.end(),p)==parents.end()) throw std::invalid_argument("Not a maximal CF32 parent");
    // Primitive FCC basis (0,1,1),(1,0,1),(1,1,0) in a0/2 units.
    // Anion offset (+1,0,0) in the same Cartesian units.
    constexpr int offsets[6][3]={{0,0,0},{-1,1,1},{0,0,1},{-1,1,0},{0,1,0},{-1,0,1}};
    for(int i=0;i<n;++i) for(const auto& d:offsets){
        auto v=sites[i]; for(int k=0;k<3;++k)v[k]+=d[k];
        for(int k=0;k<3;++k){int q=v[k]/hnf[k][k]; if(v[k]%hnf[k][k]<0)--q;for(int j=k;j<3;++j)v[j]-=q*hnf[k][j];}
        int j=(v[0]*hnf[1][1]+v[1])*hnf[2][2]+v[2];
        ++anion_to_cation[i][j]; ++cation_to_anion[j][i];
    }
}
const std::vector<int>& legacy_cation_order(){
    // Graph isomorphism: old p1..p32 -> canonical site index, verified against all 32 old octahedra.
    static const std::vector<int> order{0,1,4,27,30,31,16,23,26,29,2,15,8,5,12,3,28,19,7,17,18,11,13,14,24,20,9,25,6,22,10,21};return order;
}
}
