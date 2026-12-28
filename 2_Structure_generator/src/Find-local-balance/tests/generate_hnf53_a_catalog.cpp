// Reproducible, exact offline generator for HNF 53 strict-neutral anion balance.
// Independent Cartesian 2x2x2 rocksalt geometry; no production solver needed.
// Usage: generate-hnf53-a <output-header> [--verify]
// Optional --period-header <file> writes exact minimal HNF masks for even histograms.
// Link the root HNF_filter.cpp (used only to name translation subgroups).
// --verify repeats the exhaustive enumeration with parity-first instead of
// ternary-first orbits and descending lift order, requiring identical keys.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include "../../HNF_filter.h"
#include <vector>
using U32=std::uint32_t;using U64=std::uint64_t;
using Vec=std::array<int,32>;using Mat=std::array<Vec,32>;
using Perm=std::array<unsigned char,32>;using Clock=std::chrono::steady_clock;
void req(bool ok,const char* s){if(!ok)throw std::runtime_error(s);}
double secs(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
// Portable bit operations (no compiler-specific intrinsics required).
int popcount(U32 x){x-=((x>>1)&0x55555555u);x=(x&0x33333333u)+((x>>2)&0x33333333u);x=(x+(x>>4))&0x0f0f0f0fu;return int((x*0x01010101u)>>24);}
int first(U32 x){int n=0;if(!(x&0xffffu)){x>>=16;n+=16;}if(!(x&255u)){x>>=8;n+=8;}if(!(x&15u)){x>>=4;n+=4;}if(!(x&3u)){x>>=2;n+=2;}return n+int(!(x&1u));}
int last(U32 x){int n=0;if(x>>16){x>>=16;n+=16;}if(x>>8){x>>=8;n+=8;}if(x>>4){x>>=4;n+=4;}if(x>>2){x>>=2;n+=2;}return n+int(bool(x>>1));}
U32 permute2(U32 a,const Perm& p){U32 b=0;while(a){int i=first(a);a&=a-1;b|=U32(1)<<p[i];}return b;}
U64 permute3(U64 a,const Perm& p){U64 b=0;for(int i=0;i<32;++i)b|=((a>>(2*i))&3u)<<(2*p[i]);return b;}
struct Geometry{
 Mat M{};std::array<std::array<int,6>,32> oct{},adj{};std::array<U32,32> octmask{};std::vector<Perm> group;
 std::array<std::array<std::array<U32,256>,4>,32> trans_bytes{};
 std::vector<hnf_filter::Site> prim_sites;
 U32 shift(U32 m,int t) const {const auto& a=trans_bytes[t];return a[0][m&255u]|a[1][(m>>8)&255u]|a[2][(m>>16)&255u]|a[3][m>>24];}
 Geometry(){
  std::array<std::array<int,3>,32> sites{};int lookup[4][4][4];for(auto& x:lookup)for(auto& y:x)for(int& z:y)z=-1;
  int n=0;for(int x=0;x<4;++x)for(int y=0;y<4;++y)for(int z=0;z<4;++z)if((x+y+z)%2==0){sites[n]={x,y,z};lookup[x][y][z]=n++;}req(n==32,"FCC sites");
  auto site=[&](int x,int y,int z){return lookup[(x+8)%4][(y+8)%4][(z+8)%4];};int col[32]={};
  for(int i=0;i<32;++i){auto p=sites[i];--p[0];int k=0;for(int axis=0;axis<3;++axis)for(int d:{-1,1}){auto r=p;r[axis]+=d;int j=site(r[0],r[1],r[2]);req(j>=0&&!M[i][j],"six distinct neighbors");M[i][j]=1;oct[i][k++]=j;adj[j][col[j]++]=i;octmask[i]|=U32(1)<<j;}}
  for(int i=0;i<32;++i)req(col[i]==6,"degree");
  int axes[3]={0,1,2};do{for(int signs=0;signs<8;++signs)for(auto t:sites){Perm p{};for(int i=0;i<32;++i){int u[3];for(int j=0;j<3;++j)u[j]=t[j]+(signs&(1<<j)?-1:1)*sites[i][axes[j]];int v=site(u[0],u[1],u[2]);req(v>=0,"symmetry image");p[i]=static_cast<unsigned char>(v);}group.push_back(p);}}while(std::next_permutation(axes,axes+3));
  for(auto s:sites)prim_sites.push_back({(s[1]+s[2]-s[0])/2,(s[0]+s[2]-s[1])/2,(s[0]+s[1]-s[2])/2});
  // The first 32 group elements are pure translations (identity axes/signs).
  for(int t=0;t<32;++t){req(group[t][0]==t,"translation ordering");for(int b=0;b<4;++b)for(int v=0;v<256;++v)for(int k=0;k<8;++k)if(v&(1<<k))trans_bytes[t][b][v]|=U32(1)<<group[t][8*b+k];}
  req(group.size()==1536&&std::set<Perm>(group.begin(),group.end()).size()==1536,"symmetry group size");
  std::set<U32> rows(octmask.begin(),octmask.end());req(rows.size()==32,"distinct octahedra");
  for(const auto& p:group){auto sorted=p;std::sort(sorted.begin(),sorted.end());for(int i=0;i<32;++i)req(sorted[i]==i,"permutation bijective");for(U32 row:octmask)req(rows.count(permute2(row,p))!=0,"graph automorphism");}
 }
};
std::vector<Vec> basis(Mat a,int p){int rank=0;std::vector<int> piv;for(int j=0;j<32;++j){int k=rank;while(k<32&&!a[k][j])++k;if(k==32)continue;std::swap(a[k],a[rank]);int f=a[rank][j]==1?1:2;for(int& x:a[rank])x=x*f%p;for(int i=0;i<32;++i)if(i!=rank){int t=a[i][j];for(int c=0;c<32;++c)a[i][c]=(a[i][c]+p*p-t*a[rank][c])%p;}piv.push_back(j);++rank;}
 std::vector<Vec> out;for(int j=0;j<32;++j)if(std::find(piv.begin(),piv.end(),j)==piv.end()){Vec x{};x[j]=1;for(int k=0;k<rank;++k)x[piv[k]]=(p-a[k][j])%p;out.push_back(x);}return out;}
struct Ternary{U64 key=0;U32 odd=0,low=0;std::array<unsigned char,32> base{};};
struct Kernels{
 std::vector<U32> binary;std::vector<Ternary> ternary;
 explicit Kernels(const Geometry& g){auto b2=basis(g.M,2),b3=basis(g.M,3);req(b2.size()==16&&b3.size()==11,"kernel dimensions");binary.push_back(0);for(auto& v:b2){U32 m=0;for(int i=0;i<32;++i)if(v[i])m|=U32(1)<<i;size_t n=binary.size();for(size_t i=0;i<n;++i)binary.push_back(binary[i]^m);}req(binary.size()==65536,"binary size");for(U32 b:binary)for(U32 o:g.octmask)req(popcount(b&o)%2==0,"binary witness");
  Vec r{};int coeff[11]={};ternary.reserve(177147);for(int k=0;k<177147;++k){Ternary t;for(int i=0;i<32;++i){t.key|=U64(r[i])<<(2*i);if(r[i]&1)t.odd|=U32(1)<<i;if(r[i]<2)t.low|=U32(1)<<i;}for(int i=0;i<32;++i){int s=0;for(int j:g.oct[i])s+=r[j];req(s%3==0,"ternary witness");t.base[i]=static_cast<unsigned char>(s/3);}ternary.push_back(t);for(int j=0;j<11;++j){for(int i=0;i<32;++i)r[i]=(r[i]+b3[j][i])%3;if(++coeff[j]<3)break;coeff[j]=0;}}
  req(std::unordered_set<U32>(binary.begin(),binary.end()).size()==65536,"binary unique");std::unordered_set<U64> ts;for(auto& t:ternary)ts.insert(t.key);req(ts.size()==177147,"ternary unique");
 }
};
// 6 bits/count. The cation count at +7 and the anion count at -3 are inferred
// from the 32-site totals, leaving exactly 60 bits. No collisions.
U64 cbit(int q){return q==7?0:U64(1)<<(6*q);}U64 abit(int a){return a==3?0:U64(1)<<(42+6*a);}
constexpr U64 odd_bits(){U64 x=0;for(int k=0;k<10;++k)x|=U64(1)<<(6*k);return x;}
constexpr U64 ODD_BITS=odd_bits();
struct Periods {
 const Geometry& g; hnf_filter::Filter f; std::unordered_map<U32,int> ids;
 explicit Periods(const Geometry& g_):g(g_),f(53,hnf_filter::Mode::All,{},g.prim_sites,g.prim_sites){ids.emplace(1u,53);}
 int id(U32 stab){auto it=ids.find(stab);if(it!=ids.end())return it->second;Vec indicator{};for(int i=0;i<32;++i)indicator[i]=int((stab>>i)&1u);int k=f.minimum_hnf(indicator,indicator);req(32/hnf_filter::class_info(k).n==popcount(stab),"subgroup class size");ids.emplace(stab,k);return k;}
 U32 residual_stabilizer(const int* res) const {std::array<U32,6> masks{};for(int i=0;i<32;++i)masks[res[i]]|=U32(1)<<i;U32 stab=1;for(int t=1;t<32;++t){bool ok=true;for(U32 m:masks)if(m&&g.shift(m,t)!=m){ok=false;break;}if(ok)stab|=U32(1)<<t;}return stab;}
 U32 lift_stabilizer(U32 stab,U32 selected) const {if(!selected||stab==1)return stab;int a=first(selected);U32 out=1;for(U32 m=stab&~U32(1);m;m&=m-1){int t=first(m);if((selected&(U32(1)<<g.group[t][a]))&&g.shift(selected,t)==selected)out|=U32(1)<<t;}return out;}
};
struct Result{std::unordered_set<U64> keys;std::unordered_map<U64,U64> periods;U64 nodes=0,residuals=0;size_t first_orbits=0;};
struct Lifter{
 const Geometry& g;Result result;int res[32]{},center[32]{};bool reverse, collect_periods;Periods periods;U32 residual_stab=0;
 Lifter(const Geometry& g_,bool rev,bool collect):g(g_),reverse(rev),collect_periods(collect),periods(g_){result.keys.reserve(300000);if(collect)result.periods.reserve(100000);}
 // CRT gives the unique representative in 0..5. If any sum exceeds 18,
 // nonnegative +6 lifts cannot make it a valid 0..3 center configuration.
 bool prepare(const Ternary& t,U32 parity,U32& eligible){U32 b=parity^t.odd;eligible=t.low&~b;for(int i=0;i<32;++i){int s=t.base[i]+popcount(b&g.octmask[i]);if(s>6)return false;req(s%2==0,"CRT consistency");center[i]=s/2;if(s==6)eligible&=~g.octmask[i];}for(int i=0;i<32;++i)res[i]=int((t.key>>(2*i))&3u)+3*int((b>>i)&1u);return true;}
 void record(U64 key,U32 selected){++result.nodes;
  if(collect_periods&&!(key&ODD_BITS)){
   if(!residual_stab)residual_stab=periods.residual_stabilizer(res);
   int id=periods.id(periods.lift_stabilizer(residual_stab,selected));U64 bit=U64(1)<<id;auto& flags=result.periods[key];
   if(!(flags&bit)){Vec q{},a{};for(int i=0;i<32;++i){q[i]=res[i]+6*int((selected>>i)&1u);a[i]=center[i];}req(periods.f.minimum_hnf(q,a)==id,"period witness disagrees with direct classification");flags|=bit;}
  }
  if(result.keys.insert(key).second){
  // Every unique accepted histogram pair gets an explicit independently
  // recomputed witness, without relying on incremental histogram updates.
  Vec q{};U64 actual=0;int Q=0,A=0;for(int i=0;i<32;++i){q[i]=res[i]+6*int((selected>>i)&1u);req(q[i]>=0&&q[i]<=7,"charge bound");Q+=q[i];actual+=cbit(q[i]);}for(auto& o:g.oct){int s=0;for(int j:o)s+=q[j];req(s%6==0&&s<=18,"lift witness");actual+=abit(s/6);A+=s/6;}req(Q==A&&actual==key,"histogram encoding witness");
 }}
 void dfs(U32 avail,U32 selected,U64 key){record(key,selected);while(avail){int j=reverse?last(avail):first(avail);U32 bit=U32(1)<<j;avail&=~bit;U32 next=avail;U64 k=key+cbit(res[j]+6)-cbit(res[j]);for(int o:g.adj[j]){int z=center[o]++;req(z<3,"capacity invariant");k+=abit(z+1)-abit(z);if(z==2)next&=~g.octmask[o];}dfs(next,selected|bit,k);for(int o:g.adj[j])--center[o];}}
 void run(U32 eligible){residual_stab=0;++result.residuals;U64 key=0;for(int i=0;i<32;++i){key+=cbit(res[i]);key+=abit(center[i]);}
  // Uniform residual, all sites liftable: by translations, any nonempty
  // lift subset has an image containing the chosen anchor. Include empty.
  if(eligible==0xffffffffu&&std::all_of(res+1,res+32,[&](int v){return v==res[0];})){record(key,0);int j=reverse?31:0;U32 bit=U32(1)<<j,next=eligible&~bit;U64 k=key+cbit(res[j]+6)-cbit(res[j]);for(int o:g.adj[j]){int z=center[o]++;k+=abit(z+1)-abit(z);if(z==2)next&=~g.octmask[o];}dfs(next,bit,k);for(int o:g.adj[j])--center[o];}
  else dfs(eligible,0,key);
 }
};
Result enumerate(const Geometry& g,const Kernels& ks,bool parity_first,bool collect_periods){Lifter lift(g,parity_first,collect_periods);auto start=Clock::now();
 if(!parity_first){std::unordered_set<U64> seen;seen.reserve(180000);for(auto& t:ks.ternary){if(seen.count(t.key))continue;++lift.result.first_orbits;std::vector<const Perm*> stab;for(auto& p:g.group){U64 v=permute3(t.key,p);seen.insert(v);if(v==t.key)stab.push_back(&p);}std::unordered_set<U32> done;for(U32 m:ks.binary){if(done.count(m))continue;U32 eligible;if(!lift.prepare(t,m,eligible))continue;for(auto p:stab)done.insert(permute2(m,*p));lift.run(eligible);}}
  req(seen.size()==ks.ternary.size(),"complete ternary orbit partition");
 }else{std::unordered_set<U32> seen;seen.reserve(66000);for(U32 m:ks.binary){if(seen.count(m))continue;++lift.result.first_orbits;std::vector<const Perm*> stab;for(auto& p:g.group){U32 v=permute2(m,p);seen.insert(v);if(v==m)stab.push_back(&p);}std::unordered_set<U64> done;for(auto& t:ks.ternary){if(done.count(t.key))continue;U32 eligible;if(!lift.prepare(t,m,eligible))continue;for(auto p:stab)done.insert(permute3(t.key,*p));lift.run(eligible);}}
  req(seen.size()==ks.binary.size(),"complete binary orbit partition");
 }
 std::cout<<(parity_first?"parity-first":"ternary-first")<<": first orbits="<<lift.result.first_orbits<<" residual orbits="<<lift.result.residuals<<" feasible representative lift subsets="<<lift.result.nodes<<" unique pairs="<<lift.result.keys.size()<<" even period pairs="<<lift.result.periods.size()<<" seconds="<<secs(start)<<"\n"<<std::flush;
 return std::move(lift.result);
}
void write_header(const std::string& path,const Result& r){std::vector<U64> sorted(r.keys.begin(),r.keys.end());std::sort(sorted.begin(),sorted.end());std::ofstream f(path,std::ios::binary);req(bool(f),"cannot open header");f<<"// Generated by tests/generate_hnf53_a_catalog.cpp. Do not edit by hand.\n// Exact strict-neutral HNF 53 anion-centered histogram pairs.\n// 7 cation counts (0..6), then 3 anion counts (0..2), 6 bits per count.\n// Omitted +7 and -3 counts follow from totals of 32.\n#pragma once\n#include <cstdint>\nnamespace hnf53_catalog {\ninline constexpr std::uint64_t a_keys[] = {\n";
 for(size_t i=0;i<sorted.size();++i){if(i%4==0)f<<"    ";f<<"0x"<<std::hex<<std::uppercase<<std::setw(15)<<std::setfill('0')<<sorted[i]<<"ULL,";f<<(i%4==3||i+1==sorted.size()?"\n":" ");}f<<"};\n} // namespace hnf53_catalog\n";req(bool(f),"header write failed");}
void write_period_header(const std::string& path,const Result& r){
 std::vector<std::pair<U64,U64>> sorted(r.periods.begin(),r.periods.end());std::sort(sorted.begin(),sorted.end());size_t expected=0;for(U64 k:r.keys)if(!(k&ODD_BITS))++expected;req(sorted.size()==expected,"missing even histogram period mask");
 std::ofstream f(path,std::ios::binary);req(bool(f),"cannot open period header");f<<"// Generated by tests/generate_hnf53_a_catalog.cpp --period-header. Do not edit.\n// Exact translation classes for strict-neutral HNF53, even charge counts.\n// Bit i denotes existence of a configuration with minimum class i.\n// Bit 54 is an out-of-CF32 diagnostic, never an allowed result.\n#pragma once\n#include <cstdint>\nnamespace hnf53_catalog {\nstruct PeriodEntry { std::uint64_t key, classes; };\ninline constexpr PeriodEntry period_keys[] = {\n";
 for(auto [key,mask]:sorted){req(mask!=0,"empty class mask");f<<"    {0x"<<std::hex<<std::uppercase<<std::setw(15)<<std::setfill('0')<<key<<"ULL, 0x"<<std::setw(14)<<mask<<"ULL},\n";}f<<"};\n} // namespace hnf53_catalog\n";req(bool(f),"period header write failed");std::cout<<"Wrote "<<sorted.size()<<" exact even-histogram period masks.\n";
}
int main(int argc,char** argv){try{
 if(argc<2){std::cerr<<"Usage: generate-hnf53-a <header> [--verify] [--period-header <header>]\n";return 2;}bool verify=false;std::string period_path;for(int i=2;i<argc;++i){std::string a=argv[i];if(a=="--verify"&&!verify)verify=true;else if(a=="--period-header"&&period_path.empty()&&i+1<argc)period_path=argv[++i];else throw std::invalid_argument("Invalid argument: "+a);}
 Geometry g;Kernels ks(g);std::cout<<"Verified 1536 graph automorphisms, 65536 binary and 177147 ternary kernel vectors\n"<<std::flush;auto a=enumerate(g,ks,false,!period_path.empty());if(verify){auto b=enumerate(g,ks,true,!period_path.empty());req(a.keys==b.keys&&a.residuals==b.residuals&&a.nodes==b.nodes&&a.periods==b.periods,"independent ordering disagreement");std::cout<<"Both complete enumerations agree exactly.\n";}write_header(argv[1],a);std::cout<<"Wrote "<<a.keys.size()<<" sorted 60-bit keys.\n";if(!period_path.empty())write_period_header(period_path,a);return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
