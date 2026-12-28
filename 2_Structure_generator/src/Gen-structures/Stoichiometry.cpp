#include "Stoichiometry.h"
#include <regex>
#include <sstream>
#include <stdexcept>
#include <set>
namespace gen {
static std::vector<Component> parse_side(const std::string& s,bool cat,int n){
    std::vector<Component> out;std::set<char> labels;std::istringstream in(s);std::string t;
    const std::regex pat("([A-Za-z])([0-9]+)([+-][0-9]+)?");int sum=0;
    while(in>>t){
        if(!cat && (t.rfind("ch=",0)==0 || t.rfind("CH=",0)==0)) break;
        // Historical trailing variant number (without ch=) is metadata.
        if(!cat && t.find_first_not_of("0123456789")==std::string::npos) break;
        std::smatch m;if(!std::regex_match(t,m,pat))throw std::invalid_argument("Invalid component: "+t);
        char c=m[1].str()[0];if(c>='a'&&c<='z')c-=32;
        if(!(c=='V'||(cat?(c>='A'&&c<='G'):(c>='X'&&c<='Z')))||!labels.insert(c).second)throw std::invalid_argument("Invalid or repeated component label: "+t);
        int count=std::stoi(m[2].str()),z=0;
        if(m[3].matched)z=std::stoi(m[3].str());else{std::string v;if(!(in>>v)||v!="0")throw std::invalid_argument("Expected separated vacancy charge 0");}
        if(count<0||count>n||(c=='V'?z!=0:(cat?(z<1||z>7):(z>-1||z< -3))))throw std::invalid_argument("Invalid count or charge: "+t);
        sum+=count;if(count)out.push_back({c,count,cat?z:-z});
    }
    if(sum!=n||out.empty())throw std::invalid_argument("Sublattice counts do not equal N");
    return out;
}
Stoichiometry parse_stoichiometry(const std::string& raw,int n){
    const std::string line=raw.rfind("\xEF\xBB\xBF",0)==0?raw.substr(3):raw;
    auto p=line.find('|');if(p==std::string::npos||line.find('|',p+1)!=std::string::npos)throw std::invalid_argument("Expected cation | anion");
    Stoichiometry s{parse_side(line.substr(0,p),true,n),parse_side(line.substr(p+1),false,n),line};
    int q=0;for(auto c:s.cation)q+=c.count*c.charge;for(auto a:s.anion)q-=a.count*a.charge;
    if(q)throw std::invalid_argument("Stoichiometry is not globally electroneutral");
    return s;
}
}
