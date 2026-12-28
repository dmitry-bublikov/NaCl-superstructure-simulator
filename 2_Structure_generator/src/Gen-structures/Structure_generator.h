#pragma once
#include "HNF_geometry.h"
#include "Stoichiometry.h"
#include <functional>
#include <cstdint>
#include <array>
namespace gen {
struct Statistics {std::uint64_t balanced=0,retained=0;std::array<std::uint64_t,56> by_hnf{},kept_hnf{};bool linear=false;};
using Emit=std::function<void(const std::vector<int>&,const std::vector<int>&,int)>;
// Arrays contain zero-based component indices in canonical site order.
// Emit is called serially, even with multiple workers. No symmetry anchoring.
Statistics enumerate(const Geometry&,const Stoichiometry&,char center,int delta,const hnf_filter::Filter&,unsigned threads,const Emit& emit={});
}
