#define _CRT_SECURE_NO_WARNINGS
// Common parser, bounded sharded cache and streaming worker engine.
// Adapted from Dmitry Bublikov's original CF32 solver.
#include "HNF.h"
#include "HNF_filter.h"
#include "HNF/HNF_53_period_catalog.h"
#include "HNF/HNF_49_period_catalog.h"
#include <numeric>
#include <stdexcept>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <iostream>
#include <iterator>
#include <mutex>
#include <sstream>
#include <thread>
#include <unordered_map>
#include <vector>
using namespace std;
namespace {
constexpr uint64_t PROGRESS_INTERVAL = 1000000ULL;
constexpr size_t MAX_PROBLEM_CACHE_ENTRIES = 250000ULL;
constexpr size_t PROBLEM_CACHE_SHARDS = 64ULL;
constexpr size_t MAX_CACHE_ENTRIES_PER_SHARD = (MAX_PROBLEM_CACHE_ENTRIES + PROBLEM_CACHE_SHARDS - 1) / PROBLEM_CACHE_SHARDS;

bool valid_component_symbol(char symbol, bool cation_side)
{
    if (cation_side)
        return (symbol >= 'A' && symbol <= 'G') || symbol == 'V';

    return symbol == 'X' || symbol == 'Y' || symbol == 'Z' || symbol == 'V';
}

bool parse_components(const string& side,
                      bool cation_side,
                      int charge[MAX_COMPONENTS + 1],
                      int stoich[MAX_COMPONENTS + 1],
                      int& num_components)
{
    for (int i = 0; i <= MAX_COMPONENTS; ++i)
    {
        charge[i] = 0;
        stoich[i] = 0;
    }
    num_components = 0;

    istringstream input(side);
    string token;

    while (input >> token)
    {
        if (token.empty())
            continue;

        char symbol = token[0];
        if (symbol >= 'a' && symbol <= 'z')
            symbol = static_cast<char>(symbol - 'a' + 'A');

        // Ignore metadata such as ch=90 and the line/variant number.
        if (!valid_component_symbol(symbol, cation_side))
            continue;

        size_t first_digit = string::npos;
        for (size_t i = 1; i < token.size(); ++i)
        {
            if (isdigit(static_cast<unsigned char>(token[i])))
            {
                first_digit = i;
                break;
            }
        }
        if (first_digit == string::npos)
            return false;

        size_t after_stoich = first_digit;
        while (after_stoich < token.size() &&
               isdigit(static_cast<unsigned char>(token[after_stoich])))
        {
            ++after_stoich;
        }

        if (num_components >= MAX_COMPONENTS)
            return false;

        const int st = atoi(token.substr(first_digit,
                                         after_stoich - first_digit).c_str());
        if (st < 0 || st > 127) return false;
        int z = 0;

        if (after_stoich < token.size() &&
            (token[after_stoich] == '+' || token[after_stoich] == '-'))
        {
            z = atoi(token.substr(after_stoich).c_str());
        }
        else
        {
            // Vacancy format: Vn 0
            string charge_token;
            if (!(input >> charge_token))
                return false;
            z = atoi(charge_token.c_str());
        }

        if (cation_side)
        {
            if (z < 0 || z > 7)
                return false;
        }
        else
        {
            if (z > 0 || z < -3)
                return false;
        }

        ++num_components;
        stoich[num_components] = st;
        charge[num_components] = z;
    }

    return num_components > 0;
}

int stoichiometry_sum(const int stoich[MAX_COMPONENTS + 1],
                      int num_components)
{
    int sum = 0;
    for (int i = 1; i <= num_components; ++i)
        sum += stoich[i];
    return sum;
}


struct ProblemCacheKey
{
    uint64_t cation_counts = 0; // 8 classes x 7 bits = 56 bits
    uint32_t anion_counts = 0;  // 4 classes x 7 bits = 28 bits
    int delta = 0;

    bool operator==(const ProblemCacheKey& other) const
    {
        return cation_counts == other.cation_counts &&
               anion_counts == other.anion_counts &&
               delta == other.delta;
    }
};

struct ProblemCacheKeyHash
{
    size_t operator()(const ProblemCacheKey& key) const
    {
        uint64_t x = key.cation_counts;
        x ^= static_cast<uint64_t>(key.anion_counts) * 0x9E3779B185EBCA87ULL;
        x ^= static_cast<uint64_t>(static_cast<uint32_t>(key.delta)) * 0xC2B2AE3D27D4EB4FULL;

        // MurmurHash3-style 64-bit finalizer.
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ULL;
        x ^= x >> 33;
        return static_cast<size_t>(x);
    }
};

static ProblemCacheKey make_problem_cache_key(
    const int cation_count[CATION_CHARGE_CLASSES],
    const int anion_count[ANION_CHARGE_CLASSES],
    int delta)
{
    ProblemCacheKey key;
    for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        key.cation_counts |= (static_cast<uint64_t>(cation_count[q]) << (7 * q));
    for (int a = 0; a < ANION_CHARGE_CLASSES; ++a)
        key.anion_counts |= (static_cast<uint32_t>(anion_count[a]) << (7 * a));
    key.delta = delta;
    return key;
}

struct ProblemCacheShard
{
    mutex guard;
    unordered_map<ProblemCacheKey, bool, ProblemCacheKeyHash> values;

    ProblemCacheShard()
    {
        values.reserve(MAX_CACHE_ENTRIES_PER_SHARD);
        values.max_load_factor(0.80f);
    }
};

struct ProblemCacheState
{
    array<ProblemCacheShard, PROBLEM_CACHE_SHARDS> shards;
    atomic<uint64_t> hits{0};
    atomic<uint64_t> insertions_skipped{0};
    atomic<size_t> entries{0};

    bool lookup(const ProblemCacheKey& key, bool& value)
    {
        const size_t hash_value = ProblemCacheKeyHash{}(key);
        ProblemCacheShard& shard =
            shards[hash_value % PROBLEM_CACHE_SHARDS];

        lock_guard<mutex> lock(shard.guard);
        const auto it = shard.values.find(key);
        if (it == shard.values.end())
            return false;

        value = it->second;
        hits.fetch_add(1, memory_order_relaxed);
        return true;
    }

    void store(const ProblemCacheKey& key, bool value)
    {
        const size_t hash_value = ProblemCacheKeyHash{}(key);
        ProblemCacheShard& shard =
            shards[hash_value % PROBLEM_CACHE_SHARDS];

        lock_guard<mutex> lock(shard.guard);

        // Another worker may have solved and inserted the same problem while
        // this worker was computing it.
        if (shard.values.find(key) != shard.values.end())
            return;

        if (shard.values.size() < MAX_CACHE_ENTRIES_PER_SHARD)
        {
            shard.values.emplace(key, value);
            entries.fetch_add(1, memory_order_relaxed);
        }
        else
        {
            insertions_skipped.fetch_add(1, memory_order_relaxed);
        }
    }

    size_t size() const
    {
        return entries.load(memory_order_relaxed);
    }
};

struct WorkItem
{
    uint64_t input_line = 0;
    string original_line;
    array<int, MAX_COMPONENTS + 1> cation_charge{};
    array<int, MAX_COMPONENTS + 1> cation_stoich{};
    array<int, MAX_COMPONENTS + 1> anion_charge{};
    array<int, MAX_COMPONENTS + 1> anion_stoich{};
    int col_c = 0;
    int col_a = 0;
};

// Original specialized solver is a prefilter; filtered results do not enter its cache.
static bool exclusion_possible(const WorkItem& job, const hnf_filter::Filter& f) {
    int g=0;
    for (int i=1;i<=job.col_c;++i) g=std::gcd(g,job.cation_stoich[i]);
    for (int i=1;i<=job.col_a;++i) g=std::gcd(g,job.anion_stoich[i]);
    for (int id:f.exclusions()) {
        const int n=hnf_filter::class_info(id).n;
        if (f.size()%n==0 && g%(f.size()/n)==0) return true;
    }
    return false;
}

// Strict-neutral CF32 catalogue lookup, valid only for distinguishable
// charge classes (one active component per charge on each sublattice).
// The specialist has already established existence. For D=0 neutrality
// forces every vacant center sum to zero too, so the center charge pattern
// is uniquely determined by the neighbor pattern. Its translations cannot
// further reduce the common stabilizer. Swapping the two sublattices is
// an isomorphism by inversion and a fixed rocksalt offset.
// Return false only to request the existing exact labelled witness search.
static bool strict_period_filter(const WorkItem& job, const Stoichiometry& st,
                                const hnf_filter::Filter& f, BalanceCenter center,
                                int delta, bool& accepted) {
    if ((f.parent()!=53 && f.parent()!=49) || delta!=0) return false;
    int Qc=0,Qa=0;
    for (int q=1;q<8;++q) Qc+=q*st.cation[q];
    for (int q=1;q<4;++q) Qa+=q*st.anion[q];
    if (Qc!=Qa) return false;
    // Histogram keys cannot distinguish isovalent components. Preserve the
    // old search for them; the HNF period is a property of labelled sites.
    unsigned seen=0;
    for(int i=1;i<=job.col_c;++i) if(job.cation_stoich[i]) {
        unsigned bit=1u<<job.cation_charge[i]; if(seen&bit)return false; seen|=bit;
    }
    seen=0;
    for(int i=1;i<=job.col_a;++i) if(job.anion_stoich[i]) {
        unsigned bit=1u<<(-job.anion_charge[i]); if(seen&bit)return false; seen|=bit;
    }
    uint64_t key=0;
    if(center==BalanceCenter::Anion) {
        for(int q=0;q<7;++q)key|=uint64_t(st.cation[q])<<(6*q);
        for(int q=0;q<3;++q)key|=uint64_t(st.anion[q])<<(42+6*q);
    } else {
        for(int q=4;q<8;++q)if(st.cation[q])return false;
        for(int q=0;q<4;++q)key|=uint64_t(st.anion[q])<<(6*q);
        for(int q=0;q<3;++q)key|=uint64_t(st.cation[q])<<(42+6*q);
    }
    constexpr uint64_t odd_bits=0x41041041041041ULL;
    uint64_t classes=uint64_t(1)<<f.parent();
    // An odd charge count precludes every smaller period for N=16 or 32.
    if(!(key&odd_bits)) {
        auto lookup=[&](const auto& table){
            const auto* begin=std::begin(table);const auto* end=std::end(table);
            auto it=std::lower_bound(begin,end,key,[](const auto& entry,uint64_t k){return entry.key<k;});
            return it==end||it->key!=key?uint64_t(0):it->classes;
        };
        classes=f.parent()==53?lookup(hnf53_catalog::period_keys):lookup(hnf49_catalog::period_keys);
        if(!classes)return false; // fail safe: never guess a class
    }
    for(int id:f.exclusions())classes&=~(uint64_t(1)<<id);
    // IDs outside the original 53 CF32 classes are never accepted.
    classes&=(uint64_t(1)<<54)-1;
    accepted=classes!=0;
    return true;
}

// Exact labelled witness search for every CF32 quotient lattice.
// Neighbours of anion (1/2,0,0), in the catalogue primitive FCC basis.
// Reverse offsets for cation centres. Repeated cosets retain bond multiplicity.
struct WitnessTopology {
    int n;
    std::array<std::array<int,32>,32> w{};
    std::array<int,32> order{};
    WitnessTopology(int parent, BalanceCenter center): n(hnf_filter::class_info(parent).n) {
        const auto h=hnf_filter::class_info(parent).hnf;
        const auto sites=hnf_filter::canonical_sites(parent);
        constexpr int offsets[6][3]={{0,0,0},{-1,1,1},{0,0,1},{-1,1,0},{0,1,0},{-1,0,1}};
        const int sign=center==BalanceCenter::Anion?1:-1;
        for(int i=0;i<n;++i) for(const auto& d:offsets) {
            auto v=sites[i]; for(int k=0;k<3;++k) v[k]+=sign*d[k];
            for(int k=0;k<3;++k) {
                int q=v[k]/h[k][k]; if(v[k]%h[k][k]<0) --q;
                for(int j=k;j<3;++j) v[j]-=q*h[k][j];
            }
            ++w[i][(v[0]*h[1][1]+v[1])*h[2][2]+v[2]];
        }
        // Anchor at zero; visit nearby sites first to constrain sums early.
        std::array<bool,32> used{}; std::array<int,32> missing{}; missing.fill(6);
        for(int k=0;k<n;++k) {
            int best=-1,score=-1;
            for(int j=0;j<n;++j) if(!used[j]) {
                int t=0; for(int i=0;i<n;++i) if(w[i][j])
                    t+=w[i][j]*(1+(6-missing[i])*(6-missing[i]));
                if(t>score){best=j;score=t;}
            }
            if(k==0) best=0;
            order[k]=best; used[best]=true;
            for(int i=0;i<n;++i) missing[i]-=w[i][best];
        }
    }
};
static bool allowed_witness(const WorkItem& job, const hnf_filter::Filter& f,
                            const WitnessTopology& topo, BalanceCenter center, int D) {
    const int N=topo.n;
    const bool ac=center==BalanceCenter::Anion;
    const auto& nc=ac?job.cation_charge:job.anion_charge;
    const auto& cc=ac?job.anion_charge:job.cation_charge;
    const auto& nh=ac?job.cation_stoich:job.anion_stoich;
    const auto& ch=ac?job.anion_stoich:job.cation_stoich;
    const int nn=ac?job.col_c:job.col_a, cn=ac?job.col_a:job.col_c;
    int distinct_n=0,distinct_c=0;
    for(int j=1;j<=nn;++j) distinct_n+=nh[j]>0;
    for(int j=1;j<=cn;++j) distinct_c+=ch[j]>0;
    if(distinct_n==1&&distinct_c==1)
        return std::find(f.exclusions().begin(),f.exclusions().end(),1)==f.exclusions().end();
    int g=0; for(int j=1;j<=nn;++j)g=std::gcd(g,nh[j]);
    for(int j=1;j<=cn;++j)g=std::gcd(g,ch[j]);
    bool allowed_size=false;
    for(int id:hnf_filter::covered_classes(f.parent())) {
        if(std::find(f.exclusions().begin(),f.exclusions().end(),id)!=f.exclusions().end())continue;
        if(g%(N/hnf_filter::class_info(id).n)==0){allowed_size=true;break;}
    }
    if(!allowed_size)return false;
    std::array<int,32> neighbors{},centers{},sums{},missing{}; missing.fill(6);
    auto nr=nh; auto cr=ch;
    std::array<int,MAX_COMPONENTS+1> nq{},cq{};
    for(int j=1;j<=nn;++j)nq[j]=std::abs(nc[j]);
    for(int j=1;j<=cn;++j)cq[j]=std::abs(cc[j]);
    // Every translation orbit has this anchor, including equal-charge labels.
    int anchor=0; for(int j=1;j<=nn;++j)if(nh[j]>0&&(!anchor||nh[j]<nh[anchor]))anchor=j;
    if(!anchor)return false;
    std::array<unsigned,32> masks{};
    auto feasible=[&]()->bool {
        int lo=7,hi=0;
        for(int j=1;j<=nn;++j)if(nr[j]){lo=std::min(lo,nq[j]);hi=std::max(hi,nq[j]);}
        std::array<int,MAX_COMPONENTS+1> avail{};
        for(int i=0;i<N;++i) {
            const int l=sums[i]+missing[i]*lo,h=sums[i]+missing[i]*hi;
            unsigned m=0;
            for(int j=1;j<=cn;++j)if(ch[j]&&(cq[j]==0||(l<=6*cq[j]+D&&h>=6*cq[j]-D))){m|=1u<<j;++avail[j];}
            if(!m)return false;
            masks[i]=m;
        }
        for(int j=1;j<=cn;++j)if(avail[j]<ch[j])return false;
        return true;
    };
    auto assign_centers=[&]()->bool {
        std::array<int,32> order{};std::iota(order.begin(),order.begin()+N,0);
        auto count=[](unsigned x){int n=0;while(x){x&=x-1;++n;}return n;};
        std::sort(order.begin(),order.begin()+N,[&](int i,int j){return count(masks[i])<count(masks[j]);});
        std::array<std::array<int,MAX_COMPONENTS+1>,33> avail{};
        for(int k=N-1;k>=0;--k){avail[k]=avail[k+1];for(int j=1;j<=cn;++j)if(masks[order[k]]&(1u<<j))++avail[k][j];}
        cr=ch;
        auto dfs=[&](auto&& self,int k)->bool {
            if(k==N)return ac?f.accepts(neighbors.data(),centers.data(),N):f.accepts(centers.data(),neighbors.data(),N);
            for(int j=1;j<=cn;++j)if(cr[j]>avail[k][j])return false;
            const int i=order[k];
            for(int j=1;j<=cn;++j)if(cr[j]&&(masks[i]&(1u<<j))){--cr[j];centers[i]=j;if(self(self,k+1))return true;++cr[j];}
            return false;
        };
        return dfs(dfs,0);
    };
    auto dfs=[&](auto&& self,int k)->bool {
        if(k==N)return assign_centers();
        const int j=topo.order[k];
        for(int label=1;label<=nn;++label)if(nr[label]&&(k!=0||label==anchor)){
            --nr[label];neighbors[j]=label;
            for(int i=0;i<N;++i){const int w=topo.w[i][j];sums[i]+=w*nq[label];missing[i]-=w;}
            if(feasible()&&self(self,k+1))return true;
            for(int i=0;i<N;++i){const int w=topo.w[i][j];sums[i]-=w*nq[label];missing[i]+=w;}
            ++nr[label];
        }
        return false;
    };
    return dfs(dfs,0);
}
} // namespace
struct RunContext::Impl { ProblemCacheState cache; };
RunContext::RunContext(int id, int n, int d, BalanceCenter bc): cell(id), sites(n), delta(d), center(bc), impl_(new Impl) {}
RunContext::~RunContext() = default;
bool RunContext::lookup(const Stoichiometry& c, bool& v) {
    return impl_->cache.lookup(make_problem_cache_key(c.cation.data(), c.anion.data(), delta), v);
}
void RunContext::store(const Stoichiometry& c, bool v) {
    impl_->cache.store(make_problem_cache_key(c.cation.data(), c.anion.data(), delta), v);
}
uint64_t RunContext::hits() const { return impl_->cache.hits.load(memory_order_relaxed); }
uint64_t RunContext::insertions_skipped() const { return impl_->cache.insertions_skipped.load(memory_order_relaxed); }
size_t RunContext::cache_size() const { return impl_->cache.size(); }

int run_calculation(const SolverDescriptor& solver, int delta,
                    unsigned int thread_count, const string& filename,
                    const string& output_filename, const hnf_filter::Filter* filter)
{
    if (filter && (filter->parent()!=solver.cell || filter->size()!=solver.sites)) {
        cerr << "Error: incompatible HNF filter." << endl; return 2;
    }
    FILE* Fpdat = fopen(filename.c_str(), "r");
    if (Fpdat == NULL)
    {
        cout << "Error: Cannot open file " << filename << endl;
        return 1;
    }

    FILE* Fout = fopen(output_filename.c_str(), "w");
    if (Fout == NULL)
    {
        cout << "Error: Cannot create file " << output_filename << endl;
        fclose(Fpdat);
        return 1;
    }

    RunContext context(solver.cell, solver.sites, delta, solver.center);
    const WitnessTopology topology(solver.cell, solver.center);
    vector<char> input_io_buffer(1u << 20);
    vector<char> output_io_buffer(1u << 20);
    setvbuf(Fpdat, input_io_buffer.data(), _IOFBF, input_io_buffer.size());
    setvbuf(Fout, output_io_buffer.data(), _IOFBF, output_io_buffer.size());


    // Keep the queue deliberately small.  The producer blocks when workers fall
    // behind, therefore RAM usage is bounded independently of input-file size.
    const size_t max_pending_jobs =
        max<size_t>(256, static_cast<size_t>(thread_count) * 32ULL);

    deque<WorkItem> work_queue;
    mutex queue_mutex;
    condition_variable queue_not_empty;
    condition_variable queue_not_full;
    bool producer_done = false;

    mutex output_mutex;
    mutex console_mutex;

    atomic<uint64_t> jobs_completed{0};
    atomic<uint64_t> found{0};
    atomic<uint64_t> filter_searches{0}, filter_rejections{0}, filter_catalogue_lookups{0};
    atomic<bool> output_failed{false};

    const auto start_time = chrono::steady_clock::now();
    uint64_t lines_read = 0;
    uint64_t lines_valid = 0;
    uint64_t lines_invalid = 0;
    uint64_t parse_warnings = 0;

    cout << "======================================================" << endl;
    cout << "Specialized " << (solver.center == BalanceCenter::Anion ? "anion" : "cation") << "-centered local balance" << endl;
    cout << "CELL: " << solver.cell << "; N: " << solver.sites << "; D: " << delta << endl;
    cout << "HNF: [";
    for (int i = 0; i < 3; ++i) {
        if (i) cout << "; ";
        cout << solver.row_hnf[i][0] << " " << solver.row_hnf[i][1] << " " << solver.row_hnf[i][2];
    }
    cout << "]" << endl;
    cout << "Worker threads: " << thread_count << endl;
    if (filter) {
        cout << "Excluded minimum HNF classes:";
        for (int id:filter->exclusions()) cout << ' ' << id;
        if (filter->exclusions().empty()) cout << " none";
        cout << endl;
    }
    cout << "Max pending jobs: " << max_pending_jobs << endl;
    cout << "Input file is streamed; it is NOT stored in RAM" << endl;
    cout << "Accepted lines are written + fflush() immediately" << endl;
    cout << "With >1 worker, output-line order may differ from input order" << endl;
    cout << "General mixed-path cache cap: about " << MAX_PROBLEM_CACHE_ENTRIES << endl;
    cout << "Problem-cache shards: " << PROBLEM_CACHE_SHARDS << endl;
    cout << "Progress interval: " << PROGRESS_INTERVAL << " input records" << endl;
    cout << "======================================================" << endl;

    auto worker = [&]()
    {
        for (;;)
        {
            WorkItem job;

            {
                unique_lock<mutex> lock(queue_mutex);
                queue_not_empty.wait(lock, [&]() {
                    return producer_done || !work_queue.empty();
                });

                if (work_queue.empty())
                {
                    if (producer_done)
                        break;
                    continue;
                }

                job = std::move(work_queue.front());
                work_queue.pop_front();
                queue_not_full.notify_one();
            }

            Stoichiometry composition;
            for (int i = 1; i <= job.col_c; ++i)
                composition.cation[job.cation_charge[i]] += job.cation_stoich[i];
            for (int i = 1; i <= job.col_a; ++i)
                composition.anion[-job.anion_charge[i]] += job.anion_stoich[i];
            bool ok = solver.solve(composition, context);
            if (ok && filter && !filter->exclusions().empty() && exclusion_possible(job,*filter)) {
                if (strict_period_filter(job,composition,*filter,solver.center,delta,ok)) {
                    ++filter_catalogue_lookups;
                } else {
                    ++filter_searches;
                    ok = allowed_witness(job,*filter,topology,solver.center,delta);
                }
                if (!ok) ++filter_rejections;
            }

            if (ok)
            {
                // Serialize only the very short physical output operation.
                // Flush BEFORE printing "Found", preserving the safety property
                // of the reviewed single-thread streaming version.
                lock_guard<mutex> out_lock(output_mutex);

                fputs(job.original_line.c_str(), Fout);
                if (!job.original_line.empty() &&
                    job.original_line[job.original_line.size() - 1] != '\n')
                {
                    fputc('\n', Fout);
                }
                if (fflush(Fout) != 0 || ferror(Fout)) output_failed.store(true);

                const uint64_t found_now =
                    found.fetch_add(1, memory_order_relaxed) + 1;

                lock_guard<mutex> console_lock(console_mutex);
                cout << "Found variant for input line " << job.input_line
                     << " (total found " << found_now << ")" << endl;
                cout.flush();
            }

            jobs_completed.fetch_add(1, memory_order_relaxed);
        }
    };

    vector<thread> workers;
    workers.reserve(thread_count);
    try {
        for (unsigned int i = 0; i < thread_count; ++i) workers.emplace_back(worker);
    } catch (const std::exception& e) {
        { lock_guard<mutex> lock(queue_mutex); producer_done = true; }
        queue_not_empty.notify_all();
        for (thread& t : workers) t.join();
        fclose(Fpdat); fclose(Fout);
        cerr << "Error: cannot create worker threads: " << e.what() << endl;
        return 1;
    }

    char line_buffer[4096];

    while (fgets(line_buffer, sizeof(line_buffer), Fpdat) != NULL)
    {
        ++lines_read;
        const string original_line(line_buffer);

        bool only_space = true;
        for (size_t i = 0; i < original_line.size(); ++i)
        {
            if (!isspace(static_cast<unsigned char>(original_line[i])))
            {
                only_space = false;
                break;
            }
        }
        if (only_space)
            continue;

        const size_t separator = original_line.find('|');
        if (separator == string::npos)
        {
            ++lines_invalid;
            ++parse_warnings;
            if (parse_warnings <= 20)
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: line " << lines_read
                     << " has no | separator; skipped." << endl;
            }
            else if (parse_warnings == 21)
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: further parse warnings are suppressed." << endl;
            }
            continue;
        }

        const string cation_side = original_line.substr(0, separator);
        const string anion_side = original_line.substr(separator + 1);

        WorkItem job;
        job.input_line = lines_read;
        job.original_line = original_line;

        if (!parse_components(cation_side,
                              true,
                              job.cation_charge.data(),
                              job.cation_stoich.data(),
                              job.col_c))
        {
            ++lines_invalid;
            ++parse_warnings;
            if (parse_warnings <= 20)
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: cannot parse cations in line "
                     << lines_read << "; skipped." << endl;
            }
            else if (parse_warnings == 21)
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: further parse warnings are suppressed." << endl;
            }
            continue;
        }

        if (!parse_components(anion_side,
                              false,
                              job.anion_charge.data(),
                              job.anion_stoich.data(),
                              job.col_a))
        {
            ++lines_invalid;
            ++parse_warnings;
            if (parse_warnings <= 20)
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: cannot parse anions in line "
                     << lines_read << "; skipped." << endl;
            }
            else if (parse_warnings == 21)
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: further parse warnings are suppressed." << endl;
            }
            continue;
        }

        if (job.col_a < 1 || job.col_a > 4)
        {
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: line " << lines_read
                     << " has " << job.col_a
                     << " anion components; expected 1..4; skipped." << endl;
            }
            ++lines_invalid;
            continue;
        }

        if (stoichiometry_sum(job.cation_stoich.data(), job.col_c) != solver.sites)
        {
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: cation stoichiometry in line " << lines_read
                     << " does not sum to " << solver.sites << "; skipped." << endl;
            }
            ++lines_invalid;
            continue;
        }

        if (stoichiometry_sum(job.anion_stoich.data(), job.col_a) != solver.sites)
        {
            {
                lock_guard<mutex> console_lock(console_mutex);
                cout << "Warning: anion stoichiometry in line " << lines_read
                     << " does not sum to " << solver.sites << "; skipped." << endl;
            }
            ++lines_invalid;
            continue;
        }

        ++lines_valid;

        {
            unique_lock<mutex> lock(queue_mutex);
            queue_not_full.wait(lock, [&]() {
                return work_queue.size() < max_pending_jobs;
            });
            work_queue.push_back(std::move(job));
        }
        queue_not_empty.notify_one();

        if ((lines_read % PROGRESS_INTERVAL) == 0)
        {
            const auto now_tp = chrono::steady_clock::now();
            const double elapsed =
                chrono::duration<double>(now_tp - start_time).count();

            size_t queued_now = 0;
            {
                lock_guard<mutex> lock(queue_mutex);
                queued_now = work_queue.size();
            }

            lock_guard<mutex> console_lock(console_mutex);
            cout << "[progress] read=" << lines_read
                 << " valid=" << lines_valid
                 << " completed=" << jobs_completed.load(memory_order_relaxed)
                 << " queued=" << queued_now
                 << " found=" << found.load(memory_order_relaxed)
                 << " solver_calls=" << context.solver_calls.load(memory_order_relaxed)
                 << " cache_hits=" << context.hits()
                 << " cache_size=" << context.cache_size()
                 << " elapsed=" << elapsed << " s" << endl;
            cout.flush();
        }
    }

    const bool input_failed = ferror(Fpdat) != 0;
    fclose(Fpdat);

    {
        lock_guard<mutex> lock(queue_mutex);
        producer_done = true;
    }
    queue_not_empty.notify_all();

    for (thread& t : workers)
        t.join();

    // Every accepted record was already fflush()'ed by its worker.  This final
    // flush/close is still performed for a clean normal shutdown.
    if (fflush(Fout) != 0 || ferror(Fout)) output_failed.store(true);
    if (fclose(Fout) != 0) output_failed.store(true);

    const auto finish_time = chrono::steady_clock::now();
    const double elapsed =
        chrono::duration<double>(finish_time - start_time).count();


    cout << "======================================================" << endl;
    cout << "Time: " << elapsed << " seconds" << endl;
    cout << "Worker threads: " << thread_count << endl;
    cout << "Input lines read: " << lines_read << endl;
    cout << "Valid stoichiometry lines: " << lines_valid << endl;
    cout << "Invalid/skipped lines: " << lines_invalid << endl;
    cout << "Jobs completed: " << jobs_completed.load(memory_order_relaxed) << endl;
    cout << "Total found: " << found.load(memory_order_relaxed) << endl;
    if (filter) {
        cout << "HNF witness searches: " << filter_searches.load() << endl;
        cout << "HNF period catalogue lookups: " << filter_catalogue_lookups.load() << endl;
        cout << "Rejected by HNF filter: " << filter_rejections.load() << endl;
    }
    cout << "General Hall solver calls: "
         << context.solver_calls.load(memory_order_relaxed) << endl;
    cout << "Cache hits: "
         << context.hits() << endl;
    cout << "Cached problems: " << context.cache_size() << endl;
    cout << "Cache insertions skipped after shard caps: "
         << context.insertions_skipped() << endl;
    cout << "Path uniform D=0: "
         << context.path_uniform_d0.load(memory_order_relaxed) << endl;
    cout << "Path uniform D>0: "
         << context.path_uniform_dpos.load(memory_order_relaxed) << endl;
    cout << "Path one occupied center type + V, D>0: "
         << context.path_single_center_vacancy.load(memory_order_relaxed) << endl;
    cout << "Path all-center vacancies: "
         << context.path_all_center_vacancy.load(memory_order_relaxed) << endl;
    cout << "Path general mixed: "
         << context.path_general_mixed.load(memory_order_relaxed) << endl;
    cout << "Parse warnings: " << parse_warnings << endl;
    cout << "Output: " << output_filename << endl;
    cout << "NOTE: multicore output order may differ from input order." << endl;

    if (input_failed || output_failed.load()) {
        cerr << "Error: file I/O failed; output may be incomplete." << endl;
        return 1;
    }
    return 0;
}
