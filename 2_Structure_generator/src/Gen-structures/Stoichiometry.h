#pragma once
#include <string>
#include <vector>
namespace gen {
struct Component { char label; int count, charge; }; // charge magnitude
struct Stoichiometry { std::vector<Component> cation,anion; std::string source; };
Stoichiometry parse_stoichiometry(const std::string& line,int n);
}
