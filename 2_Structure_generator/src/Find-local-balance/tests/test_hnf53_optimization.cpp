// Independent CF32 geometry, parity-trie catalogue, direct permutation oracle.
#include "HNF.h"
#include "HNF/HNF_53_a_strict_catalog.h"
#include "HNF/HNF_53_period_catalog.h"
#include "HNF_filter.h"
#include <atomic>
#include <thread>
#include <unordered_set>
#include <iterator>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
extern const SolverDescriptor HNF_53_a_baseline, HNF_53_c_baseline;
using Vec=std::array<int,32>; using Mat=std::array<Vec,32>;
using Oct=std::array<std::array<int,6>,32>; using H4=std::array<int,4>; using Key=std::array<int,8>;
using Clock=std::chrono::steady_clock;
void req(bool v,const char* m){if(!v)throw std::runtime_error(m);}
double secs(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
struct Geometry{
 Mat M{},Mt{}; Oct a{},c{}; std::vector<hnf_filter::Site> prim_sites;
 Geometry(){
  std::array<std::array<int,3>,32> sites{};int lookup[4][4][4];for(auto& x:lookup)for(auto& y:x)for(int& z:y)z=-1;
  int n=0;for(int x=0;x<4;++x)for(int y=0;y<4;++y)for(int z=0;z<4;++z)if((x+y+z)%2==0){sites[n]={x,y,z};lookup[x][y][z]=n++;}
  req(n==32,"FCC sites");for(auto s:sites)prim_sites.push_back({(s[1]+s[2]-s[0])/2,(s[0]+s[2]-s[1])/2,(s[0]+s[1]-s[2])/2});auto site=[&](int x,int y,int z){return lookup[(x+8)%4][(y+8)%4][(z+8)%4];};int col[32]={},partner[32],inv[32];
  for(int i=0;i<32;++i){auto p=sites[i];partner[i]=site(p[0]+2,p[1]+2,p[2]+2);inv[i]=site(-p[0],-p[1],-p[2]);--p[0];int k=0;
   for(int axis=0;axis<3;++axis)for(int d:{-1,1}){auto r=p;r[axis]+=d;int j=site(r[0],r[1],r[2]);req(j>=0&&!M[i][j],"six neighbors");M[i][j]=Mt[j][i]=1;a[i][k++]=j;c[j][col[j]++]=i;}}
  for(int i=0;i<32;++i){req(col[i]==6,"degree");for(int j=0;j<32;++j){req(M[i][j]==Mt[inv[i]][inv[j]],"transpose inversion");req(M[i][j]==M[partner[i]][partner[j]],"pair translation");}}
  std::vector<int> rep;for(int i=0;i<32;++i)if(i<partner[i])rep.push_back(i);req(rep.size()==16,"16 pairs");int P[16][16]={};
  for(int i=0;i<16;++i)for(int j=0;j<16;++j)P[i][j]=M[rep[i]][rep[j]]+M[rep[i]][partner[rep[j]]];
  for(int i=0;i<16;++i)for(int j=0;j<16;++j){int x=0;for(int k=0;k<16;++k)x+=P[k][i]*P[k][j];req(x==2+4*(i==j),"P^TP identity");}
 }
};
std::vector<Vec> basis(Mat a,int p){int rank=0;std::vector<int> piv;for(int j=0;j<32;++j){int k=rank;while(k<32&&!a[k][j])++k;if(k==32)continue;std::swap(a[k],a[rank]);int f=a[rank][j]==1?1:2;for(int& x:a[rank])x=x*f%p;for(int i=0;i<32;++i)if(i!=rank){int t=a[i][j];for(int c=0;c<32;++c)a[i][c]=(a[i][c]+p*p-t*a[rank][c])%p;}piv.push_back(j);++rank;}
 std::vector<Vec> out;for(int j=0;j<32;++j)if(std::find(piv.begin(),piv.end(),j)==piv.end()){Vec x{};x[j]=1;for(int k=0;k<rank;++k)x[piv[k]]=(p-a[k][j])%p;out.push_back(x);}return out;}
struct Node{int child[2]={-1,-1};};
std::set<Key> regenerate(const Geometry& g){auto b2=basis(g.Mt,2),b3=basis(g.Mt,3);req(b2.size()==16&&b3.size()==11,"nullity");std::vector<uint32_t> masks{0};for(auto& v:b2){uint32_t m=0;for(int i=0;i<32;++i)if(v[i])m|=uint32_t(1)<<i;size_t n=masks.size();for(size_t i=0;i<n;++i)masks.push_back(masks[i]^m);}
 std::vector<Node> trie(1);trie.reserve(1u<<20);for(auto m:masks){int n=0;for(int i=0;i<32;++i){int bit=(m>>i)&1u,t=trie[n].child[bit];if(t<0){t=int(trie.size());trie[n].child[bit]=t;trie.emplace_back();}n=t;}}
 std::set<Key> out;std::map<Key,uint64_t> period_masks;hnf_filter::Filter f(53,hnf_filter::Mode::All,{},g.prim_sites,g.prim_sites);Vec r{},q{};int coeff[11]={};uint64_t raw=0,compatible=0;
 auto walk=[&](auto&& self,int n,int i)->void{if(i==32){Key k{};Vec centers{};for(int x:q)++k[x];for(int i=0;i<32;++i){int s=0;for(int j:g.c[i])s+=q[j];req(s%6==0&&s<=18,"strict geometry witness");centers[i]=s/6;++k[4+s/6];}out.insert(k);period_masks[k]|=uint64_t(1)<<f.minimum_hnf(centers,q);++raw;return;}for(int bit=0;bit<2;++bit){if(r[i]&&bit!=(r[i]==1))continue;int t=trie[n].child[bit];if(t<0)continue;q[i]=r[i]?r[i]:(bit?3:0);self(self,t,i+1);}};
 for(int k=0;k<177147;++k){auto before=raw;walk(walk,0,0);if(raw!=before)++compatible;for(int j=0;j<11;++j){for(int i=0;i<32;++i)r[i]=(r[i]+b3[j][i])%3;if(++coeff[j]<3)break;coeff[j]=0;}}
 req(out.size()==110&&raw==271346&&compatible==48127,"catalogue totals");
 for(auto& kv:period_masks){auto k=kv.first;uint64_t packed=0;for(int i=0;i<4;++i)packed|=uint64_t(k[i])<<(6*i);for(int i=0;i<3;++i)packed|=uint64_t(k[4+i])<<(42+6*i);uint64_t expected=uint64_t(1)<<53;if(std::all_of(k.begin(),k.end(),[](int n){return n%2==0;})){auto first=std::begin(hnf53_catalog::period_keys),last=std::end(hnf53_catalog::period_keys);auto it=std::lower_bound(first,last,packed,[](const auto& entry,uint64_t v){return entry.key<v;});req(it!=last&&it->key==packed,"missing c period entry");expected=it->classes;}req(expected==kv.second,"independent cation period masks mismatch");}
 std::cout<<"PASS independent cation period masks: "<<period_masks.size()<<" pairs, "<<raw<<" raw arrangements\n";
 std::cout<<"Independent parity trie: 177147 ternary patterns, "<<compatible<<" compatible, "<<raw<<" assignments, "<<out.size()<<" pairs\n"<<std::flush;return out;
}
Stoichiometry from_key(const Key& k,bool a,int b=0,int g=1){Stoichiometry s;for(int i=0;i<4;++i){int c=a?k[i]:k[4+i],z=a?k[4+i]:k[i],q=b+g*i;if(c){req(q<=7,"cation range");s.cation[q]=c;}if(z){req(q<=3,"anion range");s.anion[q]=z;}}return s;}
std::vector<H4> hist4(){std::vector<H4> h;for(int a=0;a<=32;++a)for(int b=0;b<=32-a;++b)for(int c=0;c<=32-a-b;++c)h.push_back({a,b,c,32-a-b-c});return h;}
int q4(H4 h){return h[1]+2*h[2]+3*h[3];} Key key(H4 n,H4 t){Key k{};std::copy(n.begin(),n.end(),k.begin());std::copy(t.begin(),t.end(),k.begin()+4);return k;}
bool legal(const Key& k,int b,int g){for(int i=0;i<4;++i)if((k[i]&&b+g*i>7)||(k[4+i]&&b+g*i>3))return false;return true;}
int charge(const Stoichiometry& s,bool cat){int q=0;if(cat){for(int i=0;i<8;++i)q+=i*s.cation[i];}else for(int i=0;i<4;++i)q+=i*s.anion[i];return q;}
void check(const SolverDescriptor& s,const Stoichiometry& x,RunContext& c,bool expected){if(s.solve(x,c)!=expected){std::cerr<<"mismatch "<<(s.center==BalanceCenter::Anion?'a':'c')<<" D="<<c.delta<<" expected="<<expected<<" c=";for(int n:x.cation)std::cerr<<n<<",";std::cerr<<" a=";for(int n:x.anion)std::cerr<<n<<",";std::cerr<<"\n";throw std::runtime_error("solver mismatch");}}
Stoichiometry from_vec(Vec q,Vec t,bool a){Stoichiometry s;for(int i=0;i<32;++i)if(a){++s.cation[q[i]];++s.anion[t[i]];}else{++s.anion[q[i]];++s.cation[t[i]];}return s;}
Vec expand(H4 h){Vec v{};int n=0;for(int i=0;i<4;++i)for(int j=0;j<h[i];++j)v[n++]=i;return v;}
int dmin(Vec q,const Stoichiometry& s,bool a,const Oct& oct){std::vector<int> t;for(int z=1;z<(a?4:8);++z)for(int k=0;k<(a?s.anion[z]:s.cation[z]);++k)t.push_back(6*z);if(t.empty())return 0;std::sort(q.begin(),q.end());int best=42;
 do{Vec v{};for(int i=0;i<32;++i)for(int j:oct[i])v[i]+=q[j];std::sort(v.begin(),v.end());int d=0;if(t.size()==32){for(int i=0;i<32;++i)d=std::max(d,std::abs(v[i]-t[i]));}else{int dp[33];std::fill(dp,dp+33,43);dp[0]=0;int seen=0;for(int x:v){++seen;for(int j=std::min(seen,int(t.size()));j>0;--j)dp[j]=std::min(dp[j],std::max(dp[j-1],std::abs(x-t[j-1])));}d=dp[t.size()];}best=std::min(best,d);if(!best)break;}while(std::next_permutation(q.begin(),q.end()));return best;}
struct Case{Stoichiometry s;int d;bool a;};
// Verify actual dispatcher, packing and lookup over the complete histogram
// domain. The full a table has independently been regenerated in two orders
// by generate_hnf53_a_catalog.cpp; c oracle is independently rebuilt here.
void exhaustive_full_histograms(const std::array<std::vector<H4>,97>& groups,
                                const std::set<Key>& c_oracle){
    const std::unordered_set<uint64_t> a_oracle(std::begin(hnf53_catalog::a_keys),std::end(hnf53_catalog::a_keys));
    req(a_oracle.size()==223701,"strict a key count");
    req(std::is_sorted(std::begin(hnf53_catalog::a_keys),std::end(hnf53_catalog::a_keys)),"strict a table order");
    // The pair is injectively packed in 60 bits; +7 and -3 counts follow
    // from the two fixed 32-site totals. Check every catalogue entry.
    for(uint64_t k:a_oracle){Stoichiometry s;int nc=0,na=0;for(int q=0;q<7;++q){s.cation[q]=(k>>(6*q))&63u;nc+=s.cation[q];}for(int a=0;a<3;++a){s.anion[a]=(k>>(42+6*a))&63u;na+=s.anion[a];}s.cation[7]=32-nc;s.anion[3]=32-na;req(nc<=32&&na<=32&&charge(s,true)==charge(s,false),"packed catalogue entry");}
    std::vector<std::pair<int,int>> jobs;for(int n0=0;n0<=32;++n0)for(int n1=0;n1<=32-n0;++n1)if(n1+2*(32-n0-n1)<=96)jobs.emplace_back(n0,n1);
    std::atomic<size_t> next{0};std::atomic<bool> failed{false};
    std::array<uint64_t,4> count{},accepted_a{},accepted_c{};
    auto t0=Clock::now();std::vector<std::thread> threads;
    for(int id=0;id<4;++id)threads.emplace_back([&,id]{
        RunContext ctxa(53,32,0,BalanceCenter::Anion),ctxc(53,32,0,BalanceCenter::Cation);
        Stoichiometry s;
        auto visit=[&](auto&& self,int q,int left,int Q,uint64_t packed)->void{
            if(failed.load(std::memory_order_relaxed))return;
            if(Q+q*left>96)return;
            if(q==7){s.cation[7]=left;Q+=7*left;
                const bool small=s.cation[4]+s.cation[5]+s.cation[6]+s.cation[7]==0;
                H4 c4{};for(int i=0;i<4;++i)c4[i]=s.cation[i];
                for(const H4& a:groups[Q]){s.anion=a;uint64_t k=packed;for(int z=0;z<3;++z)k|=uint64_t(a[z])<<(42+6*z);
                    bool ea=a_oracle.count(k)!=0,ec=small&&c_oracle.count(key(a,c4))!=0;
                    if(HNF_53_a.solve(s,ctxa)!=ea||HNF_53_c.solve(s,ctxc)!=ec){failed.store(true);return;}
                    ++count[id];accepted_a[id]+=ea;accepted_c[id]+=ec;
                }return;
            }
            for(int n=0;n<=left;++n){s.cation[q]=n;self(self,q+1,left-n,Q+q*n,packed|(uint64_t(n)<<(6*q)));}
        };
        while(!failed.load()){size_t j=next.fetch_add(1);if(j>=jobs.size())break;int n0=jobs[j].first,n1=jobs[j].second;s.cation[0]=n0;s.cation[1]=n1;visit(visit,2,32-n0-n1,n1,uint64_t(n0)|(uint64_t(n1)<<6));}
    });
    for(auto& t:threads)t.join();req(!failed.load(),"full histogram dispatcher mismatch");
    uint64_t n=std::accumulate(count.begin(),count.end(),uint64_t(0));uint64_t a=std::accumulate(accepted_a.begin(),accepted_a.end(),uint64_t(0));uint64_t c=std::accumulate(accepted_c.begin(),accepted_c.end(),uint64_t(0));
    req(n==177477160&&a==223701&&c==110,"full histogram totals");
    std::cout<<"Full strict neutral histogram domain: "<<n<<" pairs per direction, a="<<a<<", c="<<c<<", 4 threads, seconds="<<secs(t0)<<"\n"<<std::flush;
}
int main(int argc,char** argv){try{
 Geometry g;auto start=Clock::now();auto cat=regenerate(g);std::cout<<"Trie seconds="<<secs(start)<<"\n";
 auto hs=hist4();std::array<std::vector<H4>,97> groups;for(auto h:hs)groups[q4(h)].push_back(h);
 RunContext ca(53,32,0,BalanceCenter::Anion),cc(53,32,0,BalanceCenter::Cation);uint64_t n=0,aff=0;start=Clock::now();
 for(auto& bucket:groups)for(auto h:bucket)for(auto t:bucket){auto k=key(h,t);bool ex=cat.count(k);check(HNF_53_a,from_key(k,true),ca,ex);check(HNF_53_c,from_key(k,false),cc,ex);++n;for(auto bg:{std::pair<int,int>{1,1},{2,1},{0,2},{1,2},{0,3}})if(legal(k,bg.first,bg.second)){check(HNF_53_a,from_key(k,true,bg.first,bg.second),ca,ex);++aff;}}
 std::cout<<"Complete 0..3 neutral pairs="<<n<<" per direction, extra affine checks="<<aff<<", seconds="<<secs(start)<<"\n"<<std::flush;
 std::mt19937 rng(53053);std::vector<Stoichiometry> cs;for(auto k:cat)cs.push_back(from_key(k,false));while(cs.size()<310){auto& b=groups[rng()%97];auto k=key(b[rng()%b.size()],b[rng()%b.size()]);if(!cat.count(k))cs.push_back(from_key(k,false));}
 RunContext oc(53,32,0,BalanceCenter::Cation),nc(53,32,0,BalanceCenter::Cation);std::vector<bool> answers;start=Clock::now();for(auto& s:cs)answers.push_back(HNF_53_c_baseline.solve(s,oc));double ot=secs(start);for(size_t i=0;i<cs.size();++i)check(HNF_53_c,cs[i],nc,answers[i]);start=Clock::now();for(int rep=0;rep<1000;++rep)for(size_t i=0;i<cs.size();++i)check(HNF_53_c,cs[i],nc,answers[i]);double nt=secs(start)/1000;std::cout<<"Baseline c 310: old="<<ot<<" s new average of 1000 repetitions="<<nt<<" s\n"<<std::flush;
 // Same narrow-range set in direction a. Exact transpose equivalence was
 // checked directly on the independent Cartesian matrix above.
 std::vector<Stoichiometry> as;for(const auto& x:cs){Stoichiometry y;for(int z=0;z<4;++z){y.cation[z]=x.anion[z];y.anion[z]=x.cation[z];}as.push_back(y);}
 RunContext oa(53,32,0,BalanceCenter::Anion),na(53,32,0,BalanceCenter::Anion);start=Clock::now();for(size_t i=0;i<as.size();++i)check(HNF_53_a_baseline,as[i],oa,answers[i]);double aot=secs(start);
 start=Clock::now();for(int rep=0;rep<1000;++rep)for(size_t i=0;i<as.size();++i)check(HNF_53_a,as[i],na,answers[i]);double ant=secs(start)/1000;
 std::cout<<"Baseline a 310 narrow-range: old="<<aot<<" s new average of 1000 repetitions="<<ant<<" s\n"<<std::flush;
 std::vector<Case> cases;
 for(bool a:{true,false})for(int i=0;i<60;++i){Vec q{},t{};const Oct& oct=a?g.a:g.c;int maxn=a?7:3,maxt=a?3:7;
  if(a&&i<12){q.fill(i%2);int changes=1+(i/2)%2;for(int j=0;j<changes;++j)q[(i+j*13)%32]+=6;for(int k=0;k<32;++k){int sum=0;for(int j:oct[k])sum+=q[j];t[k]=sum/6;}}
  else{int base=rng()%4;if(a&&i%13==0)base=4+rng()%4;q.fill(base);for(int j=0;j<i%3;++j)q[(i+j*11)%32]=rng()%(maxn+1);if(i%4==0){for(int& z:t)z=rng()%(maxt+1);}else if(i%4==1){for(int k=0;k<32;++k){int sum=0;for(int j:oct[k])sum+=q[j];t[k]=rng()%8?std::min(maxt,(sum+3)/6):0;}}else if(i%4==2){int Q=std::accumulate(q.begin(),q.end(),0);if(Q<=96){auto& b=groups[Q];t=expand(b[rng()%b.size()]);}else t.fill(maxt);}else{t.fill(std::min(maxt,base));t[(i+7)%32]=0;t[(i+15)%32]=rng()%(maxt+1);}}
  auto s=from_vec(q,t,a);cases.push_back({s,dmin(q,s,a,oct),a});}
 // 3 or 4 identical outliers: up to C(32,4)=35960 distinct permutations.
 for(bool a:{true,false})for(int i=0;i<8;++i){Vec q{},t{};const Oct& oct=a?g.a:g.c;int base=i%3,other=a?(i%2?6:4):3;if(other==base)other=0;q.fill(base);for(int j=0;j<3+(i%2);++j)q[(i+j*7)%32]=other;
  for(int k=0;k<32;++k){int sum=0;for(int j:oct[k])sum+=q[j];t[k]=std::min(a?3:7,(sum+3)/6);if(i%3==0&&k%7==0)t[k]=0;}
  if(i%3==1)t[0]=std::min(a?3:7,t[0]+1);auto x=from_vec(q,t,a);cases.push_back({x,dmin(q,x,a,oct),a});}
 std::cout<<"Direct permutation cases="<<cases.size()<<"\n"<<std::flush;
 std::vector<int> ds;for(int d=0;d<=42;++d)ds.push_back(d);ds.push_back(100000000);uint64_t comparisons=0;int neutral=0,nonneutral=0,wide=0;start=Clock::now();
 for(bool a:{true,false}){auto& solver=a?HNF_53_a:HNF_53_c;for(auto& x:cases)if(x.a==a){if(charge(x.s,true)==charge(x.s,false))++neutral;else ++nonneutral;if(a&&!x.d&&(x.s.cation[6]||x.s.cation[7]))++wide;}
  for(int d:ds){RunContext ctx(53,32,d,solver.center);for(auto& x:cases)if(x.a==a){check(solver,x.s,ctx,d>=x.d);++comparisons;}}}
 std::cout<<"Direct D checks="<<comparisons<<", neutral="<<neutral<<" nonneutral="<<nonneutral<<", strict high-charge witnesses="<<wide<<", seconds="<<secs(start)<<"\n"<<std::flush;
 for(bool a:{true,false}){auto& old=a?HNF_53_a_baseline:HNF_53_c_baseline;auto& now=a?HNF_53_a:HNF_53_c;double oldtime=0,newtime=0;int count=0;
  for(int d:{0,1,2,3,6,42}){RunContext co(53,32,d,old.center),cn(53,32,d,now.center);std::vector<bool> ex;start=Clock::now();for(auto& x:cases)if(x.a==a){ex.push_back(old.solve(x.s,co));req(ex.back()==(d>=x.d),"old vs oracle");}oldtime+=secs(start);int i=0;start=Clock::now();for(auto& x:cases)if(x.a==a){check(now,x.s,cn,ex[i++]);++count;}newtime+=secs(start);}
  std::cout<<"Baseline sparse "<<(a?'a':'c')<<": "<<count<<" cases old="<<oldtime<<" s new="<<newtime<<" s\n"<<std::flush;}
 exhaustive_full_histograms(groups,cat);
 if(argc>1){std::ofstream f(argv[1]);req(bool(f),"oracle output");for(auto k:cat){f<<"strict";for(int x:k)f<<' '<<x;f<<'\n';}for(auto x:cases){f<<(x.a?'a':'c')<<' '<<x.d;for(int n:x.s.cation)f<<' '<<n;for(int n:x.s.anion)f<<' '<<n;f<<'\n';}}
 std::cout<<"PASS: no mismatches\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
