#include "Structure_generator.h"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <sstream>
#include <thread>
#include <stdexcept>
#include <unordered_set>
namespace fs=std::filesystem;
using namespace gen;
struct Job {int n,parent,D;char center;hnf_filter::Mode mode;std::vector<int> excluded;std::string suffix;};
int number(const std::string& x,int lo,int hi){int v=0;auto r=std::from_chars(x.data(),x.data()+x.size(),v);if(r.ec!=std::errc{}||r.ptr!=x.data()+x.size()||v<lo||v>hi)throw std::invalid_argument("Invalid integer: "+x);return v;}
Job parse_name(const fs::path& input){
    std::smatch m;std::string name=input.filename().string();const std::regex pat(R"(^local_balance_([0-9]{2})_([0-9]+)_([0-9]+)_([0-9]+)_([0-9]+)_([ac])_(assigned|all|exact|exclude(?:_[0-9]+)+)\.txt$)");
    if(!std::regex_match(name,m,pat))throw std::invalid_argument("Expected local_balance_KcKa_CF_N_CELL_D_a|c_MODE.txt");
    if(number(m[2].str(),1,100000000)!=32)throw std::invalid_argument("Only CF32 implemented");
    Job j{number(m[3].str(),1,32),number(m[4].str(),1,55),number(m[5].str(),0,100000000),m[6].str()[0],hnf_filter::Mode::Assigned,{},name.substr(14,name.size()-18)};
    std::string mode=m[7].str();if(mode=="all")j.mode=hnf_filter::Mode::All;else if(mode=="exact")j.mode=hnf_filter::Mode::Exact;else if(mode!="assigned"){j.mode=hnf_filter::Mode::Manual;std::istringstream in(mode.substr(8));std::string id;while(std::getline(in,id,'_'))j.excluded.push_back(number(id,1,55));if(j.excluded.empty())throw std::invalid_argument("Empty exclusion list");}
    return j;
}
void usage(){std::cout<<"Usage: gen-structures local_balance_KcKa_32_N_CELL_D_a|c_MODE.txt\n"
    "       [--line L | --all] [--count-only] [--threads T] [--legacy-output] [--overwrite]\n"
    "Default: process every nonblank stoichiometry; mode is inherited from filename (assigned/all/exact/exclude_IDS).\n"
    "Output: KcKa_32_N_CELL_D_a|c_MODE__CATIONS__ANIONS.txt beside input.\n"
    "Rows: N charge magnitudes | N charge magnitudes; no headers. Equal-charge labels use numeric component IDs (_ids.txt).\n"
    "--line L uses physical line number; --all is an explicit alias for the default.\n"
    "Identical labelled compositions are processed once; metadata and token order do not affect names.\n"
    "--legacy-output: HNF 53, uniform occupied anion component, distinct cation charges.\n";}
bool blank(const std::string& s){return s.find_first_not_of(" \t\r\n")==std::string::npos;}
std::string composition_key(const Stoichiometry& st){
    auto side=[](std::vector<Component> v,char sign){
        std::sort(v.begin(),v.end(),[](const Component& a,const Component& b){return a.label<b.label;});
        std::string key;
        for(const auto& c:v){if(!key.empty())key+='_';key+=c.label;key+=std::to_string(c.count);if(c.charge){key+=sign;key+=std::to_string(c.charge);}else key+="q0";}
        return key;
    };
    return side(st.cation,'+')+"__"+side(st.anion,'-');
}
bool requires_ids(const Stoichiometry& st){
    auto repeated=[](const std::vector<Component>& side){std::array<bool,8> seen{};for(const auto& c:side){if(seen[c.charge])return true;seen[c.charge]=true;}return false;};
    return repeated(st.cation)||repeated(st.anion);
}
int output_value(const Component& c,bool cat,bool ids){
    if(!ids)return c.charge;
    if(c.label=='V')return 0;
    return c.label-(cat?'A':'X')+1;
}
fs::path result_path(const fs::path& input,const Job& j,const std::string& key,bool legacy,bool ids){
    return input.parent_path()/(j.suffix+"__"+key+(legacy?"_legacy":ids?"_ids":"")+".txt");
}
void check_output(const fs::path& input,const fs::path& out,const fs::path& part,bool overwrite){
    if(fs::is_symlink(out))throw std::runtime_error("Output is a symbolic link: "+out.string());
    if(fs::exists(out)){
        if(!fs::is_regular_file(out)||fs::equivalent(input,out))throw std::runtime_error("Unsafe output target: "+out.string());
        if(!overwrite)throw std::runtime_error("Output exists: "+out.string()+" (use --overwrite)");
    }
    if(fs::exists(part)||fs::is_symlink(part))throw std::runtime_error("Partial output exists; remove or rename it first: "+part.string());
}
int main(int argc,char** argv){try{
    fs::path input;int line=0;bool all=false,count=false,legacy=false,overwrite=false;unsigned threads=std::thread::hardware_concurrency();if(!threads)threads=1;
    for(int i=1;i<argc;++i){std::string a=argv[i];if(a=="--help"||a=="-h"){usage();return 0;}else if(a=="--line"){if(line||all||++i>=argc)throw std::invalid_argument("Specify one selection mode");line=number(argv[i],1,1000000000);}else if(a=="--all"){if(line||all)throw std::invalid_argument("Specify one selection mode");all=true;}else if(a=="--count-only")count=true;else if(a=="--legacy-output")legacy=true;else if(a=="--overwrite")overwrite=true;else if(a=="--threads"){if(++i>=argc)throw std::invalid_argument("Missing threads");threads=number(argv[i],1,1024);}else if(input.empty()&&!a.empty()&&a[0]!='-')input=a;else throw std::invalid_argument("Unknown argument: "+a);}
    if(input.empty()){usage();return 2;}auto j=parse_name(input);Geometry g(j.parent);if(g.n!=j.n)throw std::invalid_argument("N does not match HNF");hnf_filter::Filter f(j.parent,j.mode,j.excluded);
    if(legacy&&(g.parent!=53||count))throw std::invalid_argument("Legacy output requires HNF53 and file output");
    // Validate all selected rows and output paths before starting enumeration.
    std::ifstream in(input);if(!in)throw std::runtime_error("Cannot open input: "+input.string());
    std::string s;int l=0;std::unordered_set<std::string> seen;
    while(std::getline(in,s)){
        ++l;if(blank(s)||(line&&l!=line))continue;
        auto st=parse_stoichiometry(s,g.n);auto key=composition_key(st);
        if(!seen.insert(key).second)continue;
        if(legacy){if(st.anion.size()!=1||st.anion[0].charge==0)throw std::invalid_argument("Legacy output requires uniform occupied anion sublattice");std::array<bool,8> q{};for(auto c:st.cation){if(q[c.charge])throw std::invalid_argument("Legacy output cannot distinguish equal-charge components");q[c.charge]=true;}}
        if(!count){auto out=result_path(input,j,key,legacy,requires_ids(st));auto part=out;part+=".partial";check_output(input,out,part,overwrite);}
    }
    if(in.bad())throw std::runtime_error("Input read error");
    if(seen.empty())throw std::invalid_argument("No selected stoichiometry");
    in.clear();in.seekg(0);if(!in)throw std::runtime_error("Cannot rewind input");seen.clear();
    std::cout<<"CELL: "<<j.parent<<"; N: "<<j.n<<"; D: "<<j.D<<"; center: "<<j.center<<"\nExcluded minimum HNF classes:";for(int id:f.exclusions())std::cout<<' '<<id;std::cout<<"\nRequested worker threads: "<<threads<<"\n";
    auto start=std::chrono::steady_clock::now();l=0;std::size_t duplicates=0;
    while(std::getline(in,s)){
        ++l;if(blank(s)||(line&&l!=line))continue;auto st=parse_stoichiometry(s,g.n);auto key=composition_key(st);
        if(!seen.insert(key).second){++duplicates;continue;}
        std::cout<<"Stoichiometry line "<<l<<": "<<s<<'\n';
        auto out=result_path(input,j,key,legacy,requires_ids(st));auto part=out;part+=".partial";std::ofstream file;
        if(!count){check_output(input,out,part,overwrite);file.open(part);if(!file)throw std::runtime_error("Cannot open output: "+part.string());}
        const bool ids=requires_ids(st);
        if(ids&&!count)std::cout<<"Output encoding: numeric component IDs (equal-charge species); see _ids filename suffix\n";
        Emit emit;if(!count)emit=[&](const std::vector<int>& c,const std::vector<int>& a,int){
            if(legacy){for(int k:legacy_cation_order())file<<st.cation[c[k]].charge<<' ';file<<'\n';}
            else{
                for(std::size_t k=0;k<c.size();++k){if(k)file<<' ';file<<output_value(st.cation[c[k]],true,ids);}
                file<<" | ";
                for(std::size_t k=0;k<a.size();++k){if(k)file<<' ';file<<output_value(st.anion[a[k]],false,ids);}
                file<<'\n';
            }
            if(!file)throw std::runtime_error("Output write error");
        };
        auto r=enumerate(g,st,j.center,j.D,f,threads,emit);
        std::cout<<"Search: "<<(r.linear?"exact linear reduction":"incremental DFS + Hall")<<"\nLocally balanced: "<<r.balanced<<"\nRetained: "<<r.retained<<"\nRejected by HNF filter: "<<r.balanced-r.retained<<'\n';
        for(int id=1;id<=55;++id)if(r.by_hnf[id])std::cout<<"HNF "<<id<<": "<<r.by_hnf[id]<<" balanced, "<<r.kept_hnf[id]<<" retained\n";
        if(!count){
            file.close();if(!file)throw std::runtime_error("Output close error");
            if(fs::is_symlink(out))throw std::runtime_error("Output became a symbolic link");
            if(fs::exists(out)){if(!overwrite||!fs::is_regular_file(out)||fs::equivalent(input,out))throw std::runtime_error("Output appeared during calculation or is unsafe");fs::remove(out);}
            fs::rename(part,out);std::cout<<"Output: "<<out.string()<<'\n';
        }
    }
    if(in.bad())throw std::runtime_error("Input read error");
    std::cout<<"Compositions processed: "<<seen.size()<<"; duplicate rows skipped: "<<duplicates<<'\n';
    std::cout<<"Time: "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" seconds\n";return 0;
}catch(const std::exception& e){std::cerr<<"Error: "<<e.what()<<'\n';return 1;}}
