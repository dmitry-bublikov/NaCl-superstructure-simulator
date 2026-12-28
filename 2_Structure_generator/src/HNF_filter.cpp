#include "HNF_filter.h"

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace hnf_filter {
namespace {
using Mask = std::uint32_t;
using MaskMap = std::unordered_map<Mask, int>;

// Generated from the full sorted catalogue of Parent_cells_CF32.cpp.
// Representative matrices (not necessarily cubic-orbit keys).
constexpr ClassInfo catalogue[] = {
    {1, 1, {{{1,0,0},{0,1,0},{0,0,1}}}},
    {2, 2, {{{1,0,0},{0,1,0},{0,0,2}}}},
    {3, 2, {{{1,0,0},{0,1,1},{0,0,2}}}},
    {4, 3, {{{1,0,0},{0,1,0},{0,0,3}}}},
    {5, 3, {{{1,0,1},{0,1,1},{0,0,3}}}},
    {6, 3, {{{1,0,2},{0,1,0},{0,0,3}}}},
    {7, 4, {{{1,0,0},{0,1,0},{0,0,4}}}},
    {8, 4, {{{1,0,0},{0,1,1},{0,0,4}}}},
    {9, 4, {{{1,0,0},{0,1,2},{0,0,4}}}},
    {10, 4, {{{1,0,2},{0,1,1},{0,0,4}}}},
    {11, 4, {{{1,1,0},{0,2,0},{0,0,2}}}},
    {12, 4, {{{1,1,1},{0,2,0},{0,0,2}}}},
    {13, 4, {{{1,3,0},{0,4,0},{0,0,1}}}},
    {14, 5, {{{1,0,0},{0,1,1},{0,0,5}}}},
    {15, 5, {{{1,0,1},{0,1,3},{0,0,5}}}},
    {16, 5, {{{1,0,2},{0,1,0},{0,0,5}}}},
    {17, 6, {{{1,0,0},{0,1,1},{0,0,6}}}},
    {18, 6, {{{1,0,0},{0,1,3},{0,0,6}}}},
    {19, 6, {{{1,0,0},{0,1,4},{0,0,6}}}},
    {20, 6, {{{1,0,1},{0,2,0},{0,0,3}}}},
    {21, 6, {{{1,0,2},{0,1,0},{0,0,6}}}},
    {22, 6, {{{1,0,2},{0,1,3},{0,0,6}}}},
    {23, 6, {{{1,1,0},{0,2,2},{0,0,3}}}},
    {24, 7, {{{1,0,0},{0,1,2},{0,0,7}}}},
    {25, 7, {{{1,0,2},{0,1,1},{0,0,7}}}},
    {26, 7, {{{1,0,3},{0,1,1},{0,0,7}}}},
    {27, 8, {{{1,0,0},{0,1,2},{0,0,8}}}},
    {28, 8, {{{1,0,2},{0,1,3},{0,0,8}}}},
    {29, 8, {{{1,0,2},{0,1,5},{0,0,8}}}},
    {30, 8, {{{1,0,3},{0,1,0},{0,0,8}}}},
    {31, 8, {{{1,1,0},{0,2,2},{0,0,4}}}},
    {32, 8, {{{1,1,0},{0,4,0},{0,0,2}}}},
    {33, 8, {{{1,1,1},{0,2,2},{0,0,4}}}},
    {34, 8, {{{1,3,0},{0,4,0},{0,0,2}}}},
    {35, 8, {{{1,3,0},{0,4,1},{0,0,2}}}},
    {36, 8, {{{1,3,1},{0,4,0},{0,0,2}}}},
    {37, 8, {{{2,0,0},{0,2,0},{0,0,2}}}},
    {38, 9, {{{1,0,1},{0,1,3},{0,0,9}}}},
    {39, 9, {{{1,0,3},{0,1,2},{0,0,9}}}},
    {40, 9, {{{1,1,2},{0,3,0},{0,0,3}}}},
    {41, 10, {{{1,0,2},{0,1,3},{0,0,10}}}},
    {42, 10, {{{1,1,0},{0,2,2},{0,0,5}}}},
    {43, 12, {{{1,0,1},{0,2,3},{0,0,6}}}},
    {44, 12, {{{1,0,7},{0,1,4},{0,0,12}}}},
    {45, 12, {{{1,3,0},{0,4,2},{0,0,3}}}},
    {46, 12, {{{1,3,1},{0,4,1},{0,0,3}}}},
    {47, 13, {{{1,0,3},{0,1,5},{0,0,13}}}},
    {48, 14, {{{1,0,3},{0,1,5},{0,0,14}}}},
    {49, 16, {{{1,0,3},{0,2,4},{0,0,8}}}},
    {50, 16, {{{1,3,3},{0,4,0},{0,0,4}}}},
    {51, 16, {{{2,0,0},{0,2,2},{0,0,4}}}},
    {52, 20, {{{1,0,3},{0,1,12},{0,0,20}}}},
    {53, 32, {{{2,2,2},{0,4,0},{0,0,4}}}},
    // Additional minimal periods of periodic colourings; absent from the
    // geometric-envelope catalogue. IDs are local to this filter.
    {54, 16, {{{1,1,1},{0,4,0},{0,0,4}}}},
    {55, 8, {{{1,0,3},{0,1,6},{0,0,8}}}},
};
static_assert(sizeof(catalogue)/sizeof(catalogue[0]) == 55, "CF32 extended catalogue size");

const ClassInfo& info(int id) {
    if (id < 1 || id > 55) throw std::invalid_argument("Invalid CF32 HNF ID");
    return catalogue[id-1];
}

// Reduce a row vector modulo an upper-triangular row-HNF lattice.
// Wide intermediates also support negative/noncanonical input coordinates.
Site reduce(const Hnf& h, const Site& v) {
    std::array<long long,3> w{v[0],v[1],v[2]};
    for (int i=0;i<3;++i) {
        const long long d=h[i][i];
        long long q=w[i]/d;
        if (w[i]%d<0) --q;
        for (int j=i;j<3;++j) w[j]-=q*h[i][j];
    }
    return {static_cast<int>(w[0]),static_cast<int>(w[1]),static_cast<int>(w[2])};
}
bool contains(const Hnf& h, const Site& v) { return reduce(h,v)==Site{0,0,0}; }
Site add(const Site& a,const Site& b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
Site transform(const Site& v,const Hnf& p) {
    Site r{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) r[j]+=v[i]*p[i][j];
    return r;
}
std::vector<Hnf> symmetry() {
    // Identical primitive FCC basis and signed Cartesian permutations
    // to makeCubicSymmetryActionsPrimitive() in the catalogue generator.
    const Hnf f{{{0,1,1},{1,0,1},{1,1,0}}};
    std::array<int,3> perm{0,1,2};
    std::vector<Hnf> out;
    do {
        for(int sx:{-1,1}) for(int sy:{-1,1}) for(int sz:{-1,1}) {
            const Site s{sx,sy,sz}; Hnf p{};
            for(int i=0;i<3;++i) {
                Site d{};
                for(int j=0;j<3;++j) d[j]=s[j]*f[i][perm[j]];
                p[i]={(d[1]+d[2]-d[0])/2,(d[0]+d[2]-d[1])/2,(d[0]+d[1]-d[2])/2};
            }
            out.push_back(p);
        }
    } while(std::next_permutation(perm.begin(),perm.end()));
    return out;
}
std::vector<Site> sites(const Hnf& h) {
    std::vector<Site> out;
    for(int x=0;x<h[0][0];++x)
        for(int y=0;y<h[1][1];++y)
            for(int z=0;z<h[2][2];++z) out.push_back({x,y,z});
    return out;
}
int index_of(const Hnf& h,const Site& v) {
    const Site r=reduce(h,v);
    return (r[0]*h[1][1]+r[1])*h[2][2]+r[2];
}
bool contained_after_rotation(const Hnf& b,const Hnf& a,const Hnf& p) {
    for(const Site& row:b) if(!contains(a,transform(row,p))) return false;
    return true;
}
Mask bit(int i) { return Mask{1}<<i; }
int count_bits(Mask m) {
    int n=0; while(m) { m&=m-1; ++n; } return n;
}

// Each embedding of a smaller lattice A in the parent B is represented
// by the subgroup of translations in Z^3/L_B that belong to L_A P^-1.
// All orientations are included, even if they give different subgroups.
MaskMap make_masks(const ClassInfo& b,const std::vector<Hnf>& sym) {
    MaskMap out;
    const auto t=sites(b.hnf);
    for(const auto& a:catalogue) {
        if(b.n%a.n) continue;
        for(const auto& p:sym) {
            if(!contained_after_rotation(b.hnf,a.hnf,p)) continue;
            Mask mask=0;
            for(int i=0;i<b.n;++i)
                if(contains(a.hnf,transform(t[i],p))) mask|=bit(i);
            if(!(mask&1u)||count_bits(mask)!=b.n/a.n)
                throw std::logic_error("Invalid CF32 subgroup size");
            const auto r=out.emplace(mask,a.id);
            if(!r.second && r.first->second!=a.id)
                throw std::logic_error("Ambiguous CF32 subgroup class");
        }
    }
    return out;
}

// Independently enumerate every subgroup of the finite translation group
// by adding one generator at a time. This guards against unclassified
// minimal periodicities: a missing catalogue class is a hard error.
void audit_masks(const ClassInfo& b,const MaskMap& masks) {
    const auto t=sites(b.hnf);
    std::array<std::array<int,32>,32> plus{};
    for(int i=0;i<b.n;++i) for(int j=0;j<b.n;++j)
        plus[i][j]=index_of(b.hnf,add(t[i],t[j]));
    std::vector<Mask> subgroups{1u};
    for(std::size_t k=0;k<subgroups.size();++k) {
        const Mask h=subgroups[k];
        for(int g=1;g<b.n;++g) {
            if(h&bit(g)) continue;
            Mask extended=h;
            int x=g;
            while(!(h&bit(x))) {
                for(int j=0;j<b.n;++j) if(h&bit(j)) extended|=bit(plus[x][j]);
                x=plus[x][g];
            }
            if(std::find(subgroups.begin(),subgroups.end(),extended)==subgroups.end())
                subgroups.push_back(extended);
        }
    }
    if(subgroups.size()!=masks.size()) throw std::logic_error("Incomplete CF32 subgroup catalogue");
    for(Mask h:subgroups) if(!masks.count(h)) throw std::logic_error("Missing CF32 subgroup");
}

struct Registry {
    std::vector<int> parent_ids;
    std::array<MaskMap,56> masks;
    std::array<std::vector<int>,56> covered, assigned, excluded;
    std::array<int,56> owners{};
    Registry() {
        const auto sym=symmetry();
        std::array<bool,56> nonmax{};
        for(const auto& b:catalogue) {
            masks[b.id]=make_masks(b,sym);
            auto& c=covered[b.id];
            for(const auto& kv:masks[b.id]) c.push_back(kv.second);
            std::sort(c.begin(),c.end());
            c.erase(std::unique(c.begin(),c.end()),c.end());
            for(int id:c) if(id!=b.id) nonmax[id]=true;
        }
        for(const auto& b:catalogue) if(b.id<=53 && !nonmax[b.id]) parent_ids.push_back(b.id);
        std::sort(parent_ids.begin(),parent_ids.end(),[](int a,int b){
            if(info(a).n!=info(b).n) return info(a).n>info(b).n;
            return a<b;
        });
        if(parent_ids.size()!=25 || parent_ids.front()!=53)
            throw std::logic_error("Unexpected CF32 maximal catalogue");
        for(int p:parent_ids) {
            audit_masks(info(p),masks[p]);
            for(int id:covered[p]) {
                if(id>53) { excluded[p].push_back(id); }
                else if(!owners[id]) { owners[id]=p; assigned[p].push_back(id); }
                else excluded[p].push_back(id);
            }
        }
        for(int id=1;id<=53;++id) if(!owners[id]) throw std::logic_error("Unassigned CF32 class");
    }
};
const Registry& registry() { static const Registry r; return r; }
void require_parent(int p) {
    info(p);
    const auto& ids=registry().parent_ids;
    if(std::find(ids.begin(),ids.end(),p)==ids.end())
        throw std::invalid_argument("HNF is not a maximal CF32 parent");
}

using Perm = std::array<unsigned char,32>;
std::vector<Perm> make_perms(const ClassInfo& b,const std::vector<Site>& order) {
    const auto t=sites(b.hnf);
    const auto& input=order.empty()?t:order;
    if(input.size()!=t.size()) throw std::invalid_argument("Wrong CF32 site order size");
    std::array<int,32> reverse{}; reverse.fill(-1);
    std::vector<Site> normalized;
    for(int i=0;i<b.n;++i) {
        const Site r=reduce(b.hnf,input[i]);
        const int j=index_of(b.hnf,r);
        if(reverse[j]!=-1) throw std::invalid_argument("Duplicate site coset in CF32 site order");
        reverse[j]=i; normalized.push_back(r);
    }
    std::vector<Perm> perms(b.n);
    for(int k=0;k<b.n;++k) for(int i=0;i<b.n;++i)
        perms[k][i]=static_cast<unsigned char>(reverse[index_of(b.hnf,add(normalized[i],t[k]))]);
    return perms;
}
} // namespace

const ClassInfo& class_info(int id) { return info(id); }
const std::vector<int>& parents() { return registry().parent_ids; }
const std::vector<int>& covered_classes(int p) { require_parent(p); return registry().covered[p]; }
const std::vector<int>& assigned_classes(int p) { require_parent(p); return registry().assigned[p]; }
const std::vector<int>& excluded_classes(int p) { require_parent(p); return registry().excluded[p]; }
int owner(int id) { info(id); return registry().owners[id]; }
std::vector<Site> canonical_sites(int p) { require_parent(p); return sites(info(p).hnf); }

Filter::Filter(int p,Mode mode,const std::vector<int>& manual,
               const std::vector<Site>& cation_order,const std::vector<Site>& anion_order)
    :parent_(p),n_(info(p).n) {
    require_parent(p);
    if(mode!=Mode::Manual && !manual.empty()) throw std::invalid_argument("Manual exclusions require Manual mode");
    switch(mode) {
        case Mode::All: break;
        case Mode::Assigned: excluded_=excluded_classes(p); break;
        case Mode::Manual: excluded_=manual; break;
        case Mode::Exact:
            for(int id:covered_classes(p)) if(id!=p) excluded_.push_back(id);
            break;
        default: throw std::invalid_argument("Invalid HNF filter mode");
    }
    // Geometric CF32 scope is mandatory in every mode. Keep 54/55
    // in the stabilizer classifier, but never export them as CF32 results.
    for(int id:covered_classes(p)) if(id>53) excluded_.push_back(id);
    std::sort(excluded_.begin(),excluded_.end());
    excluded_.erase(std::unique(excluded_.begin(),excluded_.end()),excluded_.end());
    const auto& c=covered_classes(p);
    for(int id:excluded_) {
        if(!std::binary_search(c.begin(),c.end(),id))
            throw std::invalid_argument("Excluded HNF not covered by this parent");
        reject_[id]=true;
    }
    cation_perm_=make_perms(info(p),cation_order);
    anion_perm_=make_perms(info(p),anion_order);
    mask_to_class_=registry().masks[p];
}
void Filter::check(const int* c,const int* a,std::size_t n) const {
    if(!c||!a||n!=static_cast<std::size_t>(n_)) throw std::invalid_argument("Invalid CF32 configuration size/pointer");
}
int Filter::classify(const int* c,const int* a) const {
    Mask mask=1u;
    for(int k=1;k<n_;++k) {
        bool ok=true;
        for(int i=0;i<n_;++i)
            if(c[i]!=c[cation_perm_[k][i]] || a[i]!=a[anion_perm_[k][i]]) { ok=false; break; }
        if(ok) mask|=bit(k);
    }
    const auto it=mask_to_class_.find(mask);
    if(it==mask_to_class_.end()) throw std::logic_error("Unclassified CF32 translation stabilizer");
    return it->second;
}
int Filter::minimum_hnf(const int* c,const int* a,std::size_t n) const { check(c,a,n); return classify(c,a); }
bool Filter::accepts(const int* c,const int* a,std::size_t n) const {
    check(c,a,n);
    return excluded_.empty() || !reject_[classify(c,a)];
}
int Filter::minimum_hnf(const std::vector<int>& c,const std::vector<int>& a) const {
    if(c.size()!=a.size()) throw std::invalid_argument("Unequal sublattice sizes");
    return minimum_hnf(c.data(),a.data(),c.size());
}
bool Filter::accepts(const std::vector<int>& c,const std::vector<int>& a) const {
    if(c.size()!=a.size()) throw std::invalid_argument("Unequal sublattice sizes");
    return accepts(c.data(),a.data(),c.size());
}
} // namespace hnf_filter
