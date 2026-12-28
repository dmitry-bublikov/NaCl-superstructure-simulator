#pragma once
#include "HNF_filter.h"
#include <vector>
namespace gen {
using Matrix=std::vector<std::vector<int>>;
struct Geometry {
    int parent,n;
    hnf_filter::Hnf hnf;
    std::vector<hnf_filter::Site> sites;
    Matrix anion_to_cation, cation_to_anion;
    explicit Geometry(int parent);
};
// Legacy p1..p32 ordering mapped to canonical cation site indices.
const std::vector<int>& legacy_cation_order();
}
