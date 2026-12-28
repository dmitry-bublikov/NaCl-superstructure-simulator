// Dispatch specialized HNF solvers from a stoichiometry file or legacy job.
#include "HNF.h"
#include "HNF_filter.h"
#include <algorithm>
#include <vector>
#include <stdexcept>
#include <charconv>
#include <filesystem>
#include <iostream>
#include <thread>
#include <memory>
#include <utility>
namespace fs = std::filesystem;
namespace {
// Add the descriptor of each newly implemented module to this registry.
const SolverDescriptor* const registry[] = { &HNF_7_a, &HNF_7_c, &HNF_14_a, &HNF_14_c, &HNF_18_a, &HNF_18_c, &HNF_19_a, &HNF_19_c, &HNF_21_a, &HNF_21_c, &HNF_24_a, &HNF_24_c, &HNF_25_a, &HNF_25_c, &HNF_27_a, &HNF_27_c, &HNF_29_a, &HNF_29_c, &HNF_30_a, &HNF_30_c, &HNF_31_a, &HNF_31_c, &HNF_35_a, &HNF_35_c, &HNF_38_a, &HNF_38_c, &HNF_39_a, &HNF_39_c, &HNF_40_a, &HNF_40_c, &HNF_42_a, &HNF_42_c, &HNF_43_a, &HNF_43_c, &HNF_44_a, &HNF_44_c, &HNF_45_a, &HNF_45_c, &HNF_46_a, &HNF_46_c, &HNF_47_a, &HNF_47_c, &HNF_48_a, &HNF_48_c, &HNF_49_a, &HNF_49_c, &HNF_52_a, &HNF_52_c, &HNF_53_a, &HNF_53_c };
bool parse_int(const std::string& s, int& v) {
    if (s.empty()) return false;
    auto r = std::from_chars(s.data(), s.data()+s.size(), v);
    return r.ec == std::errc{} && r.ptr == s.data()+s.size() && v >= 0;
}
bool parse_job(std::string s, int& cell, int& n, int& d, BalanceCenter& center) {
    // Direction is mandatory: never infer a balance center from an old name.
    if (s.size() < 2 || s[s.size()-2] != '_' ||
        (s.back() != 'a' && s.back() != 'c')) return false;
    center = s.back() == 'a' ? BalanceCenter::Anion : BalanceCenter::Cation;
    s.resize(s.size()-2);
    const std::string prefix = "local_balance_";
    if (s.compare(0, prefix.size(), prefix) != 0) return false;
    auto a = s.find('_', prefix.size());
    if (a == std::string::npos) return false;
    auto b = s.find('_', a+1);
    if (b == std::string::npos) return false;
    return parse_int(s.substr(prefix.size(),a-prefix.size()),cell) &&
           parse_int(s.substr(a+1,b-a-1),n) && parse_int(s.substr(b+1),d) && cell>0 && n>0;
}
bool parse_stoichiometry(const std::string& s, std::string& code, int& cf, int& n) {
    const std::string prefix="stoichiometry_";
    if (s.compare(0,prefix.size(),prefix)!=0) return false;
    auto a=s.find('_',prefix.size());
    if (a==std::string::npos) return false;
    auto b=s.find('_',a+1);
    if (b==std::string::npos) return false;
    code=s.substr(prefix.size(),a-prefix.size());
    // Preserve component code; do not assume how the generator counts vacancies.
    return code.size()==2 && code[0]>='0' && code[0]<='9' && code[1]>='0' && code[1]<='9' &&
           parse_int(s.substr(a+1,b-a-1),cf) && cf>0 && parse_int(s.substr(b+1),n) && n>0;
}
void usage() {
    std::cout << "Usage: find-local-balance stoichiometry_KcKa_CF_N.txt --cell ID|all --delta D --center a|c\n"
              << "       [--threads T] [--hnf-mode all|assigned|exact | --exclude-hnf IDs]\n"
              << "Example: find-local-balance stoichiometry_21_32_12.txt --cell all --delta 0 --center a\n"
              << "Output: local_balance_KcKa_CF_N_CELL_D_a|c_MODE.txt beside the input.\n"
              << "--cell all selects all CF32 parents of input N, sequentially.\n"
              << "Default HNF mode: assigned; all includes all geometric CF32 classes; exact requires minimum HNF = parent.\n"
              << "Legacy: find-local-balance local_balance_CELL_N_D_a|c[.in] [same mode/thread options]\n"
              << "Legacy output: result_CELL_N_D_a|c[_assigned|_exact|_exclude_IDS].txt.\n"
              << "       find-local-balance --list\n";
}
}
int main(int argc, char** argv) {
    std::string job;
    hnf_filter::Mode mode = hnf_filter::Mode::Assigned;
    bool mode_seen = false;
    bool cell_seen=false, delta_seen=false, center_seen=false, every_cell=false;
    int requested_cell=0, requested_delta=0;
    BalanceCenter requested_center=BalanceCenter::Anion;
    std::vector<int> manual;
    unsigned int threads = std::thread::hardware_concurrency();
    if (!threads) threads = 1;
    for (int i=1;i<argc;++i) {
        std::string arg=argv[i];
        if (arg=="--help" || arg=="-h") { usage(); return 0; }
        if (arg=="--list") {
            for (auto s:registry) std::cout << "CELL " << s->cell << ", N=" << s->sites << ", center=" << (s->center==BalanceCenter::Anion ? 'a' : 'c') << '\n';
            return 0;
        }
        if (arg=="--cell") {
            if (cell_seen || ++i>=argc) { std::cerr << "Error: specify --cell once (ID or all).\n"; return 2; }
            cell_seen=true;
            const std::string value=argv[i];
            if (value=="all") every_cell=true;
            else if (!parse_int(value,requested_cell) || requested_cell<1) {
                std::cerr << "Error: --cell must be a positive ID or all.\n"; return 2;
            }
        } else if (arg=="--delta") {
            if (delta_seen || ++i>=argc || !parse_int(argv[i],requested_delta) || requested_delta>100000000) {
                std::cerr << "Error: specify --delta once, 0 <= D <= 100000000.\n"; return 2;
            }
            delta_seen=true;
        } else if (arg=="--center") {
            if (center_seen || ++i>=argc) { std::cerr << "Error: specify --center once (a or c).\n"; return 2; }
            const std::string value=argv[i];
            if (value!="a" && value!="c") { std::cerr << "Error: --center must be a or c.\n"; return 2; }
            requested_center=value=="a"?BalanceCenter::Anion:BalanceCenter::Cation;
            center_seen=true;
        } else if (arg=="--hnf-mode") {
            if (mode_seen || ++i>=argc) { std::cerr << "Error: specify one HNF mode.\n"; return 2; }
            mode_seen=true;
            const std::string m=argv[i];
            if (m=="all") mode=hnf_filter::Mode::All;
            else if (m=="assigned") mode=hnf_filter::Mode::Assigned;
            else if (m=="exact") mode=hnf_filter::Mode::Exact;
            else { std::cerr << "Error: --hnf-mode must be all, assigned or exact.\n"; return 2; }
        } else if (arg=="--exclude-hnf") {
            if (mode_seen || ++i>=argc) { std::cerr << "Error: specify one HNF mode.\n"; return 2; }
            mode_seen=true; mode=hnf_filter::Mode::Manual;
            const std::string ids=argv[i];
            std::size_t start=0;
            for (;;) {
                auto end=ids.find(',',start); int id=0;
                if (!parse_int(ids.substr(start,end==std::string::npos?end:end-start),id) || id<1 || id>55) {
                    std::cerr << "Error: --exclude-hnf expects comma-separated IDs in 1..55.\n"; return 2;
                }
                manual.push_back(id);
                if (end==std::string::npos) break;
                start=end+1;
            }
            std::sort(manual.begin(),manual.end());
            manual.erase(std::unique(manual.begin(),manual.end()),manual.end());
        } else if (arg=="--threads") {
            int t=0;
            if (++i>=argc || !parse_int(argv[i],t) || t<1 || t>1024) {
                std::cerr << "Error: --threads must be an integer in 1..1024.\n"; return 2;
            }
            threads=static_cast<unsigned int>(t);
        } else if (job.empty() && !arg.empty() && arg[0]!='-') job=arg;
        else { usage(); return 2; }
    }
    if (job.empty()) {
        std::cout << "Enter calculation name (e.g. local_balance_53_32_0_a): ";
        if (!std::getline(std::cin,job) || job.empty()) return 2;
    }
    fs::path input(job);
    const bool direct=input.filename().string().compare(0,14,"stoichiometry_")==0;
    if (input.extension().empty()) input += direct ? ".txt" : ".in";
    int cell=0,n=0,delta=0,cf=32;
    std::string code;
    BalanceCenter center=BalanceCenter::Anion;
    if (direct) {
        if (input.extension()!=".txt" || !parse_stoichiometry(input.stem().string(),code,cf,n)) {
            std::cerr << "Error: expected stoichiometry_KcKa_CF_N.txt (two-digit component code).\n"; return 2;
        }
        if (cf!=32) { std::cerr << "Error: only the CF32 catalogue is implemented; input CF=" << cf << ".\n"; return 2; }
        if (!cell_seen || !delta_seen || !center_seen) {
            std::cerr << "Error: stoichiometry input requires --cell, --delta and --center.\n"; return 2;
        }
        cell=requested_cell; delta=requested_delta; center=requested_center;
    } else {
        if (cell_seen || delta_seen || center_seen) {
            std::cerr << "Error: legacy input already specifies CELL, N, D and center in its name.\n"; return 2;
        }
        if (input.extension()!=".in" || !parse_job(input.stem().string(),cell,n,delta,center) || delta>100000000) {
            std::cerr << "Error: expected local_balance_CELL_N_D_a or _c[.in], 0 <= D <= 100000000.\n"; return 2;
        }
    }
    std::vector<const SolverDescriptor*> selected;
    for (auto s:registry) if (s->center==center && (every_cell ? s->sites==n : s->cell==cell)) selected.push_back(s);
    if (selected.empty()) {
        if (every_cell) std::cerr << "Error: no CF32 parents with N=" << n << ".\n";
        else std::cerr << "Error: specialized module HNF_" << cell << " is not implemented.\n";
        return 2;
    }
    std::sort(selected.begin(),selected.end(),[](auto a,auto b){return a->cell<b->cell;});
    std::string mode_suffix;
    if (mode==hnf_filter::Mode::Assigned) mode_suffix="_assigned";
    else if (mode==hnf_filter::Mode::Exact) mode_suffix="_exact";
    else if (mode==hnf_filter::Mode::Manual) {
        mode_suffix="_exclude";
        for (int id:manual) mode_suffix+="_"+std::to_string(id);
    } else if (direct) mode_suffix="_all"; // legacy all retains historical name
    const char suffix=center==BalanceCenter::Anion?'a':'c';
    struct Task { const SolverDescriptor* solver; std::unique_ptr<hnf_filter::Filter> filter; fs::path output; };
    std::vector<Task> tasks;
    std::error_code ec;
    if (!fs::is_regular_file(input,ec) || ec) {
        std::cerr << "Error: cannot open input file " << input.string() << '\n'; return 1;
    }
    // Prevalidate the entire batch before opening any output. Manual IDs must
    // be valid for every selected parent; never silently ignore exclusions.
    for (auto s:selected) {
        if (s->sites!=n) {
            std::cerr << "Error: CELL " << s->cell << " requires N=" << s->sites << ".\n"; return 2;
        }
        const auto& h=s->row_hnf;
        const long long det=1LL*h[0][0]*(h[1][1]*h[2][2]-h[1][2]*h[2][1])
                           -1LL*h[0][1]*(h[1][0]*h[2][2]-h[1][2]*h[2][0])
                           +1LL*h[0][2]*(h[1][0]*h[2][1]-h[1][1]*h[2][0]);
        if (det!=n || n>127) { std::cerr << "Error: inconsistent module HNF.\n"; return 2; }
        std::unique_ptr<hnf_filter::Filter> filter;
        { // All also enforces the geometric CF32 scope.
            try {
                filter=std::make_unique<hnf_filter::Filter>(s->cell,mode,manual);
                if (hnf_filter::class_info(s->cell).hnf != s->row_hnf) {
                    std::cerr << "Error: filter and solver HNF matrices disagree.\n"; return 2;
                }
            } catch (const std::exception& e) { std::cerr << "Error: CELL " << s->cell << ": " << e.what() << '\n'; return 2; }
        }
        const std::string base=direct
            ? "local_balance_"+code+"_"+std::to_string(cf)+"_"+std::to_string(n)+"_"+std::to_string(s->cell)
            : "result_"+std::to_string(s->cell)+"_"+std::to_string(n);
        fs::path output=input.parent_path()/(base+"_"+std::to_string(delta)+"_"+suffix+mode_suffix+".txt");
        const bool output_exists=fs::exists(output,ec);
        if (ec) { std::cerr << "Error: cannot inspect output " << output.string() << '\n'; return 1; }
        if (output_exists) {
            if (!fs::is_regular_file(output,ec) || ec) { std::cerr << "Error: output is not a regular file.\n"; return 2; }
            if (fs::equivalent(input,output,ec) || ec) {
                std::cerr << "Error: input and output refer to the same file or cannot be compared.\n"; return 2;
            }
            for (const auto& task:tasks) {
                if (fs::exists(task.output,ec) && !ec && fs::equivalent(task.output,output,ec)) {
                    std::cerr << "Error: two outputs refer to the same file.\n"; return 2;
                }
                if (ec) { std::cerr << "Error: cannot compare outputs.\n"; return 2; }
            }
        } else {
            const auto st=fs::symlink_status(output,ec);
            if (fs::is_symlink(st)) { std::cerr << "Error: dangling output symlink.\n"; return 2; }
        }
        tasks.push_back({s,std::move(filter),std::move(output)});
    }
    if (every_cell) {
        std::cout << "Batch CF" << cf << ", N=" << n << ", center=" << suffix << ":";
        for (const auto& t:tasks) std::cout << ' ' << t.solver->cell;
        std::cout << " (sequential parents; " << threads << " workers per parent)\n";
    }
    for (std::size_t i=0;i<tasks.size();++i) {
        const auto& t=tasks[i];
        if (every_cell) std::cout << "Batch " << i+1 << '/' << tasks.size() << ": CELL " << t.solver->cell << std::endl;
        const int status=run_calculation(*t.solver,delta,threads,input.string(),t.output.string(),t.filter.get());
        if (status!=0) {
            if (every_cell) std::cerr << "Batch stopped at CELL " << t.solver->cell << "; " << i << " completed.\n";
            return status;
        }
    }
    if (every_cell) std::cout << "Batch completed: " << tasks.size() << " parent calculations.\n";
    return 0;
}
