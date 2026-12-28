// CELL 49 (16+16), cation-centered local valence balance.
// Row HNF [1 0 3; 0 2 4; 0 0 8]. Quotient Z2 x Z8.
// Exact decomposition into two groups of four opposite-layer pairs.
#include "HNF.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <unordered_map>
#include <vector>
namespace {
constexpr int N=16, MAXQ=3, MAXC=7;
using Charges=std::array<int,N>;
using Counts=std::array<int,MAXQ+1>;
using Four=std::array<int,4>;
using Key=std::uint64_t;
template<std::size_t K> bool expand(const std::array<int,K>& h,Charges& q){
    int i=0;for(int z=0;z<int(K);++z){if(h[z]<0||h[z]>N-i)return false;for(int j=0;j<h[z];++j)q[i++]=z;}return i==N;
}
int total(const Charges& q){return std::accumulate(q.begin(),q.end(),0);}
Key key(const Charges& q,const Charges& c){
    Key k=0;for(int z:q)k+=Key(1)<<(5*z);for(int z:c)k+=Key(1)<<(5*(MAXQ+1+z));return k;
}
// Histograms of 8 charges fit in 4 bits per charge class; full histograms
// need 5 bits (16 is representable). No carries between histogram fields.
std::uint32_t small_key(const Counts& h){std::uint32_t k=0;for(int z=0;z<=MAXQ;++z)k|=std::uint32_t(h[z])<<(4*z);return k;}
struct Pattern {Four sums{};std::uint32_t mask=0;};
struct Group {Counts h{};Pattern p{};int Q=0;};
struct Tables {
    std::unordered_map<std::uint32_t,std::vector<Pattern>> groups;
    std::vector<Group> strict;
    Tables(){
        std::vector<std::array<int,2>> pairs;
        for(int a=0;a<=MAXQ;++a)for(int b=a;b<=MAXQ;++b)pairs.push_back({a,b});
        Four sums{},diff{};Counts h{};
        auto rec=[&](auto&& self,int k,int first)->void{
            if(k==4){
                Pattern p;p.sums=sums;std::sort(p.sums.begin(),p.sums.end());
                // For any placement, the alternating signs may independently
                // be reversed by swapping the two charges of each pair.
                for(unsigned bits=0;bits<16;++bits){int t=0;for(int i=0;i<4;++i)t+=(bits&(1u<<i))?diff[i]:-diff[i];p.mask|=1u<<std::abs(t);}
                groups[small_key(h)].push_back(p);
                if(std::all_of(p.sums.begin(),p.sums.end(),[&](int x){return x%6==p.sums[0]%6;})){
                    std::uint32_t mask=0;for(int t=0;t<=4*MAXQ;t+=6)mask|=p.mask&(1u<<t);
                    if(mask){p.mask=mask;strict.push_back({h,p,std::accumulate(sums.begin(),sums.end(),0)});}
                }
                return;
            }
            for(int j=first;j<int(pairs.size());++j){auto a=pairs[j][0],b=pairs[j][1];++h[a];++h[b];sums[k]=a+b;diff[k]=b-a;self(self,k+1,j);--h[a];--h[b];}
        };rec(rec,0,0);
        for(auto& entry:groups){auto& v=entry.second;std::sort(v.begin(),v.end(),[](const Pattern& a,const Pattern& b){return a.sums<b.sums;});
            std::size_t k=0;for(auto p:v){if(k&&v[k-1].sums==p.sums)v[k-1].mask|=p.mask;else v[k++]=p;}v.resize(k);
        }
    }
};
const Tables& tables(){static const Tables t;return t;}
// r even: s=(E +/- T_E)/2 + x_odd. r odd: s=(O +/- T_O)/2 + x_even.
// x is the sum of an opposite-layer pair; E/O are their group totals.
Charges local(const Pattern& e,const Pattern& o,int E,int O,int t,int u){
    Charges s{};for(int i=0;i<4;++i){s[2*i]=(E-t)/2+o.sums[i];s[2*i+1]=(E+t)/2+o.sums[i];s[8+2*i]=(O-u)/2+e.sums[i];s[9+2*i]=(O+u)/2+e.sums[i];}return s;
}
std::vector<Key> build_strict(){
    std::vector<Key> keys;const auto& g=tables().strict;
    for(std::size_t i=0;i<g.size();++i)for(std::size_t j=i;j<g.size();++j){const auto& e=g[i];const auto& o=g[j];if(e.Q+o.Q>3*N)continue;
        for(int t=0;t<=4*MAXQ;t+=6)if(e.p.mask&(1u<<t))for(int u=0;u<=4*MAXQ;u+=6)if(o.p.mask&(1u<<u)){
            auto c=local(e.p,o.p,e.Q,o.Q,t,u);bool ok=true;for(int& z:c){if(z<0||z%6||z/6>MAXC){ok=false;break;}z/=6;}if(!ok)continue;
            Charges q{};int k=0;for(int z=0;z<=MAXQ;++z)for(int n=0;n<e.h[z]+o.h[z];++n)q[k++]=z;keys.push_back(key(q,c));
        }
    }
    std::sort(keys.begin(),keys.end());keys.erase(std::unique(keys.begin(),keys.end()),keys.end());return keys;
}
bool strict_neutral(const Charges& q,const Charges& c){static const auto keys=build_strict();return std::binary_search(keys.begin(),keys.end(),key(q,c));}
bool matches(Charges s,const Charges& c,int D){
    std::sort(s.begin(),s.end());int i=0;for(int z:c)if(z){int t=6*z;while(i<N&&s[i]<t-D)++i;if(i==N||s[i]>t+D)return false;++i;}return true;
}
bool general(const Charges& q,const Charges& c,int D,int Q){
    const auto& g=tables().groups;Counts all{},e{},o{};for(int z:q)++all[z];
    auto split=[&](auto&& self,int z,int left,int E)->bool{
        if(z>MAXQ){if(left||e>o)return false;const auto& ev=g.at(small_key(e));const auto& ov=g.at(small_key(o));int O=Q-E;
            for(const auto& p:ev)for(const auto& r:ov){
                for(int t=E%2;t<=4*MAXQ;t+=2)if(p.mask&(1u<<t))for(int u=O%2;u<=4*MAXQ;u+=2)if(r.mask&(1u<<u)){
                    if(matches(local(p,r,E,O,t,u),c,D))return true;
                }
            }return false;
        }
        int remain=0;for(int k=z+1;k<=MAXQ;++k)remain+=all[k];
        for(int n=std::max(0,left-remain);n<=std::min(left,all[z]);++n){e[z]=n;o[z]=all[z]-n;if(self(self,z+1,left-n,E+n*z))return true;}return false;
    };return split(split,0,8,0);
}
bool solve(const Stoichiometry& st,RunContext& ctx){
    Charges q{},c{};if(!expand(st.anion,q)||!expand(st.cation,c)||ctx.delta<0)return false;
    if(c.back()==0){++ctx.path_all_center_vacancy;return true;}
    int Q=total(q),D=ctx.delta;
    if(c.front()==c.back()){
        if(D==0){++ctx.path_uniform_d0;return Q==N*c.front()&&strict_neutral(q,c);}++ctx.path_uniform_dpos;
    }else if(D>0&&std::all_of(c.begin(),c.end(),[&](int z){return z==0||z==c.back();}))++ctx.path_single_center_vacancy;
    else ++ctx.path_general_mixed;
    if(D>=42)return true;
    if(D==0&&Q==total(c))return strict_neutral(q,c);
    int lo=std::accumulate(q.begin(),q.begin()+6,0),hi=std::accumulate(q.end()-6,q.end(),0),occupied=0,ts=0;
    for(int z:c)if(z){int t=6*z;++occupied;ts+=t;if(t-D>hi||t+D<lo)return false;}
    if(ts-occupied*D>6*Q||ts+occupied*D+(N-occupied)*hi<6*Q)return false;
    bool result=false;if(ctx.lookup(st,result))return result;++ctx.solver_calls;
    result=general(q,c,D,Q);ctx.store(st,result);return result;
}
} // namespace
const SolverDescriptor HNF_49_c{49,N,{{{1,0,3},{0,2,4},{0,0,8}}},solve,BalanceCenter::Cation};
