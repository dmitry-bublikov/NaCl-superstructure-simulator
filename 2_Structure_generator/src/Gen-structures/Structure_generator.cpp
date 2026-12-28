#include "Structure_generator.h"
#include <algorithm>
#include <atomic>
#include <exception>
#include <limits>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
namespace gen { namespace {
using I=long long;
void add(std::uint64_t& a,std::uint64_t b=1){if(b>std::numeric_limits<std::uint64_t>::max()-a)throw std::overflow_error("Configuration count exceeds uint64_t");a+=b;}
struct Linear {
    bool active=false, inconsistent=false;
    std::vector<std::vector<I>> rows;
    std::vector<int> pivots,free;
};
// Exact integer row elimination, with gcd normalization. If the conservative
// coefficient cap is exceeded, use the general enumerator instead.
Linear make_linear(const Matrix& w,const std::vector<Component>& centers,int D){
    Linear p;int n=int(w.size());
    if(D!=0||centers[0].charge==0||!std::all_of(centers.begin(),centers.end(),[&](auto c){return c.charge==centers[0].charge;}))return p;
    p.rows.resize(n,std::vector<I>(n+1));
    for(int i=0;i<n;++i){for(int j=0;j<n;++j)p.rows[i][j]=w[i][j];p.rows[i][n]=6*centers[0].charge;}
    auto norm=[](std::vector<I>& a){I g=0;for(I x:a)g=std::gcd(g,x);if(g)for(I& x:a)x/=g;for(I x:a)if(x){if(x<0)for(I& y:a)y=-y;break;}};
    int r=0;
    for(int c=0;c<n;++c){int j=r;while(j<n&&!p.rows[j][c])++j;if(j==n){p.free.push_back(c);continue;}std::swap(p.rows[r],p.rows[j]);norm(p.rows[r]);
        for(int i=0;i<n;++i)if(i!=r&&p.rows[i][c]){
            I a=p.rows[r][c],b=p.rows[i][c],g=std::gcd(a,b);a/=g;b/=g;
            for(int k=0;k<=n;++k)p.rows[i][k]=a*p.rows[i][k]-b*p.rows[r][k];
            norm(p.rows[i]);
            for(I x:p.rows[i])if(x>1000000||x< -1000000)return Linear{};
        }p.pivots.push_back(c);++r;
    }
    for(int i=r;i<n;++i)if(p.rows[i][n])p.inconsistent=true;
    p.rows.resize(r);p.active=true;return p;
}
std::vector<int> make_order(const Matrix& w){int n=int(w.size());std::vector<int> order,missing(n,6);std::vector<bool> used(n);
    for(int k=0;k<n;++k){int best=-1,score=-1;for(int j=0;j<n;++j)if(!used[j]){int s=0;for(int i=0;i<n;++i)s+=w[i][j]*(1+(6-missing[i])*(6-missing[i]));if(s>score){best=j;score=s;}}order.push_back(best);used[best]=true;for(int i=0;i<n;++i)missing[i]-=w[i][best];}return order;
}
// Hall's condition for a bipartite graph with integral component capacities.
// A subset S of labels must have capacity >= number of sites whose entire
// domain lies in S. Empty domains are rejected by the same test.
bool hall(const std::vector<unsigned>& masks,const std::vector<int>& cap){
    const unsigned lim=1u<<cap.size();std::array<int,256> sites{},capacity{};
    unsigned available=0;int total=0;for(unsigned i=0;i<cap.size();++i)if(cap[i]){available|=1u<<i;total+=cap[i];}
    if(total!=int(masks.size()))return false;
    for(unsigned m:masks){m&=available;if(!m)return false;++sites[m];}
    for(unsigned b=0;b<cap.size();++b)for(unsigned s=0;s<lim;++s)if(s&(1u<<b)){sites[s]+=sites[s^(1u<<b)];}
    for(unsigned s=1;s<lim;++s){unsigned bit=s&(~s+1u);unsigned j=0;while((1u<<j)!=bit)++j;capacity[s]=capacity[s^bit]+cap[j];if(sites[s]>capacity[s])return false;}return true;
}
int bits(unsigned m){int n=0;while(m){m&=m-1;++n;}return n;}
struct Search {
    const Matrix& w;const std::vector<Component>& nc;const std::vector<Component>& cc;const Linear& lin;const std::vector<int>& order;const hnf_filter::Filter& filter;const Emit& emit;std::mutex& output;const std::atomic<bool>& stop;
    int n,D;bool ac;std::vector<int> a,b,remain,cap,sums,missing;std::vector<unsigned> masks;Statistics stats;
    Search(const Matrix& w_,const std::vector<Component>& nc_,const std::vector<Component>& cc_,const Linear& l,const std::vector<int>& o,const hnf_filter::Filter& f,const Emit& e,std::mutex& m,const std::atomic<bool>& st,int d,bool is_a):w(w_),nc(nc_),cc(cc_),lin(l),order(o),filter(f),emit(e),output(m),stop(st),n(int(w.size())),D(d),ac(is_a),a(n,-1),b(n,-1),sums(n),missing(n,6),masks(n){for(auto x:nc)remain.push_back(x.count);for(auto x:cc)cap.push_back(x.count);stats.linear=lin.active;}
    void finish(){
        const auto& c=ac?a:b;const auto& an=ac?b:a;
        int id=filter.minimum_hnf(c,an);add(stats.balanced);add(stats.by_hnf[id]);
        const auto& ex=filter.exclusions();if(std::find(ex.begin(),ex.end(),id)!=ex.end())return;
        add(stats.retained);add(stats.kept_hnf[id]);if(emit){std::lock_guard<std::mutex> l(output);emit(c,an,id);}
    }
    bool feasible(){
        int lo=7,hi=0;for(unsigned j=0;j<remain.size();++j)if(remain[j]){lo=std::min(lo,nc[j].charge);hi=std::max(hi,nc[j].charge);}
        for(int i=0;i<n;++i){int l=sums[i]+missing[i]*lo,h=sums[i]+missing[i]*hi;unsigned m=0;for(unsigned j=0;j<cc.size();++j)if(cc[j].charge==0||(l<=6*cc[j].charge+D&&h>=6*cc[j].charge-D))m|=1u<<j;masks[i]=m;if(!m)return false;}
        return hall(masks,cap);
    }
    void centers(int k,const std::vector<int>& ord){if(stop.load(std::memory_order_relaxed))return;if(k==n){finish();return;}
        // Static minimum-domain order; exact residual Hall at each depth.
        const int i=ord[k];for(unsigned j=0;j<cap.size();++j)if(cap[j]&&(masks[i]&(1u<<j))){--cap[j];b[i]=int(j);std::vector<unsigned> rest;rest.reserve(n-k-1);for(int t=k+1;t<n;++t)rest.push_back(masks[ord[t]]);if(hall(rest,cap))centers(k+1,ord);++cap[j];}
    }
    void complete_neighbors(){
        // Recompute exact sums independently of the search path.
        for(int i=0;i<n;++i){int sum=0;for(int j=0;j<n;++j)sum+=w[i][j]*nc[a[j]].charge;unsigned m=0;for(unsigned j=0;j<cc.size();++j)if(cc[j].charge==0||std::abs(sum-6*cc[j].charge)<=D)m|=1u<<j;masks[i]=m;}
        if(!hall(masks,cap))return;
        if(cc.size()==1){std::fill(b.begin(),b.end(),0);finish();return;}
        std::vector<int> ord(n);std::iota(ord.begin(),ord.end(),0);std::stable_sort(ord.begin(),ord.end(),[&](int i,int j){return bits(masks[i])<bits(masks[j]);});centers(0,ord);
    }
    void put(int pos,int label,int sign){remain[label]-=sign;if(sign==1)a[pos]=label;else a[pos]=-1;for(int i=0;i<n;++i){sums[i]+=sign*w[i][pos]*nc[label].charge;missing[i]-=sign*w[i][pos];}}
    void dfs(int k,const std::vector<int>& prefix){if(stop.load(std::memory_order_relaxed))return;if(k==n){complete_neighbors();return;}int pos=order[k];for(int j=0;j<int(nc.size());++j)if(remain[j]&&(k>=int(prefix.size())||prefix[k]==j)){put(pos,j,1);if(feasible())dfs(k+1,prefix);put(pos,j,-1);}}
    // Strict uniform-center case: enumerate labels only at independent
    // sites, derive required charges of pivot sites, then enumerate all
    // equal-charge labels with their original multiplicities.
    void pivot(int k,const std::vector<int>& required){if(stop.load(std::memory_order_relaxed))return;if(k==int(lin.pivots.size())){complete_neighbors();return;}int p=lin.pivots[k];for(int j=0;j<int(nc.size());++j)if(remain[j]&&nc[j].charge==required[k]){--remain[j];a[p]=j;pivot(k+1,required);++remain[j];a[p]=-1;}}
    bool linear_bounds(int k){int lo=7,hi=0;for(unsigned j=0;j<remain.size();++j)if(remain[j]){lo=std::min(lo,nc[j].charge);hi=std::max(hi,nc[j].charge);}
        for(unsigned r=0;r<lin.rows.size();++r){const auto& row=lin.rows[r];I l=row[n],h=l;for(int t=0;t<int(lin.free.size());++t){I v=row[lin.free[t]];if(t<k){l-=v*nc[a[lin.free[t]]].charge;h-=v*nc[a[lin.free[t]]].charge;}else{l-=std::max(v*lo,v*hi);h-=std::min(v*lo,v*hi);}}
            I p=row[lin.pivots[r]];bool possible=false;for(unsigned j=0;j<remain.size();++j)if(remain[j]&&p*nc[j].charge>=l&&p*nc[j].charge<=h){possible=true;break;}if(!possible)return false;
        }return true;
    }
    void free_dfs(int k,const std::vector<int>& prefix){if(stop.load(std::memory_order_relaxed))return;if(k==int(lin.free.size())){
        std::vector<int> required;std::array<int,8> need{},have{};for(unsigned j=0;j<nc.size();++j)have[nc[j].charge]+=remain[j];
        for(unsigned r=0;r<lin.rows.size();++r){const auto& row=lin.rows[r];I x=row[n];for(int p:lin.free)x-=row[p]*nc[a[p]].charge;I d=row[lin.pivots[r]];if(x%d||x/d<0||x/d>7)return;int q=int(x/d);required.push_back(q);++need[q];}if(need!=have)return;pivot(0,required);return;}
        int p=lin.free[k];for(int j=0;j<int(nc.size());++j)if(remain[j]&&(k>=int(prefix.size())||prefix[k]==j)){--remain[j];a[p]=j;if(linear_bounds(k+1))free_dfs(k+1,prefix);++remain[j];a[p]=-1;}
    }
};
} // namespace
Statistics enumerate(const Geometry& g,const Stoichiometry& s,char center,int D,const hnf_filter::Filter& f,unsigned threads,const Emit& emit){
    if((center!='a'&&center!='c')||D<0||D>100000000||!threads||f.parent()!=g.parent)throw std::invalid_argument("Invalid generation settings");
    bool ac=center=='a';const auto& w=ac?g.anion_to_cation:g.cation_to_anion;const auto& nc=ac?s.cation:s.anion;const auto& cc=ac?s.anion:s.cation;
    auto lin=make_linear(w,cc,D);auto order=make_order(w);Statistics total;total.linear=lin.active;if(lin.inconsistent)return total;
    // Partition labelled search by independent prefixes; no symmetry anchor.
    int depth=std::min(int(lin.active?lin.free.size():order.size()),threads>1?2:0);
    std::vector<std::vector<int>> jobs;std::vector<int> prefix,rem;for(auto x:nc)rem.push_back(x.count);
    auto split=[&](auto&& self,int k)->void{if(k==depth){jobs.push_back(prefix);return;}for(int j=0;j<int(rem.size());++j)if(rem[j]){--rem[j];prefix.push_back(j);self(self,k+1);prefix.pop_back();++rem[j];}};split(split,0);
    std::atomic<std::size_t> next{0};std::atomic<bool> stop{false};std::mutex output,merge;std::exception_ptr failure;
    auto worker=[&](){try{while(!stop.load()){auto i=next.fetch_add(1);if(i>=jobs.size())break;Search q(w,nc,cc,lin,order,f,emit,output,stop,D,ac);if(lin.active)q.free_dfs(0,jobs[i]);else q.dfs(0,jobs[i]);std::lock_guard<std::mutex> l(merge);add(total.balanced,q.stats.balanced);add(total.retained,q.stats.retained);for(int id=1;id<=55;++id){add(total.by_hnf[id],q.stats.by_hnf[id]);add(total.kept_hnf[id],q.stats.kept_hnf[id]);}}}catch(...){stop.store(true);std::lock_guard<std::mutex> l(merge);if(!failure)failure=std::current_exception();}};
    unsigned t=std::min<unsigned>(threads,unsigned(jobs.size()));std::vector<std::thread> pool;try{for(unsigned i=1;i<t;++i)pool.emplace_back(worker);}catch(...){stop.store(true);for(auto& x:pool)x.join();throw;}worker();for(auto& x:pool)x.join();if(failure)std::rethrow_exception(failure);return total;
}
}
