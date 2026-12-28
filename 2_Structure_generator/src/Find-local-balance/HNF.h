#pragma once
#include <array>
#include <atomic>
#include <cstdint>
#include <memory>
#include <string>

inline constexpr int MAX_COMPONENTS = 8;
inline constexpr int CATION_CHARGE_CLASSES = 8;
inline constexpr int ANION_CHARGE_CLASSES = 4;
struct Stoichiometry {
    std::array<int, 8> cation{};
    std::array<int, 4> anion{}; // charge magnitudes
};
enum class BalanceCenter { Anion, Cation };
// One context per calculation; cache isolated by CELL, N, D and direction.
class RunContext {
public:
    RunContext(int cell, int sites, int delta, BalanceCenter center);
    ~RunContext();
    RunContext(const RunContext&) = delete;
    RunContext& operator=(const RunContext&) = delete;
    const int cell, sites, delta;
    const BalanceCenter center;
    std::atomic<std::uint64_t> path_uniform_d0{0}, path_uniform_dpos{0};
    std::atomic<std::uint64_t> path_single_center_vacancy{0}, path_all_center_vacancy{0};
    std::atomic<std::uint64_t> path_general_mixed{0}, solver_calls{0};
    bool lookup(const Stoichiometry&, bool&);
    void store(const Stoichiometry&, bool);
    std::uint64_t hits() const;
    std::uint64_t insertions_skipped() const;
    std::size_t cache_size() const;
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
using HNFSolver = bool (*)(const Stoichiometry&, RunContext&);
struct SolverDescriptor {
    int cell, sites;
    std::array<std::array<int,3>,3> row_hnf;
    HNFSolver solve;
    BalanceCenter center;
};
extern const SolverDescriptor HNF_53_a;
extern const SolverDescriptor HNF_53_c;
extern const SolverDescriptor HNF_7_a;
extern const SolverDescriptor HNF_7_c;
extern const SolverDescriptor HNF_14_a;
extern const SolverDescriptor HNF_14_c;
extern const SolverDescriptor HNF_18_a;
extern const SolverDescriptor HNF_18_c;
extern const SolverDescriptor HNF_19_a;
extern const SolverDescriptor HNF_19_c;
extern const SolverDescriptor HNF_21_a;
extern const SolverDescriptor HNF_21_c;
extern const SolverDescriptor HNF_24_a;
extern const SolverDescriptor HNF_24_c;
extern const SolverDescriptor HNF_25_a;
extern const SolverDescriptor HNF_25_c;
extern const SolverDescriptor HNF_27_a;
extern const SolverDescriptor HNF_27_c;
extern const SolverDescriptor HNF_29_a;
extern const SolverDescriptor HNF_29_c;
extern const SolverDescriptor HNF_30_a;
extern const SolverDescriptor HNF_30_c;
extern const SolverDescriptor HNF_31_a;
extern const SolverDescriptor HNF_31_c;
extern const SolverDescriptor HNF_35_a;
extern const SolverDescriptor HNF_35_c;
extern const SolverDescriptor HNF_38_a;
extern const SolverDescriptor HNF_38_c;
namespace hnf_filter { class Filter; }
int run_calculation(const SolverDescriptor&, int delta, unsigned int threads,
                    const std::string& input, const std::string& output,
                    const hnf_filter::Filter* filter = nullptr);

extern const SolverDescriptor HNF_39_a;
extern const SolverDescriptor HNF_39_c;
extern const SolverDescriptor HNF_40_a;
extern const SolverDescriptor HNF_40_c;
extern const SolverDescriptor HNF_42_a;
extern const SolverDescriptor HNF_42_c;
extern const SolverDescriptor HNF_43_a;
extern const SolverDescriptor HNF_43_c;
extern const SolverDescriptor HNF_44_a;
extern const SolverDescriptor HNF_44_c;
extern const SolverDescriptor HNF_45_a;
extern const SolverDescriptor HNF_45_c;
extern const SolverDescriptor HNF_46_a;
extern const SolverDescriptor HNF_46_c;
extern const SolverDescriptor HNF_47_a;
extern const SolverDescriptor HNF_47_c;
extern const SolverDescriptor HNF_48_a;
extern const SolverDescriptor HNF_48_c;
extern const SolverDescriptor HNF_49_a;
extern const SolverDescriptor HNF_49_c;

extern const SolverDescriptor HNF_52_a;
extern const SolverDescriptor HNF_52_c;
