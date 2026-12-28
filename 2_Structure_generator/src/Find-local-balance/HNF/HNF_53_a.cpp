// HNF 53: specialized anion-centered CF32 solver.
// Mathematical core from Dmitry Bublikov's Find-local-balance-32-32-a.cpp.
// Geometry and all original pruning/fast paths retained.
#include "HNF.h"
#include "HNF_53_a_strict_catalog.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <iterator>
#include <mutex>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
using namespace std;
static constexpr int CF_SITES = 32;

namespace {

static const int OCT_SIZE = 6;
static const int N_OCT = 32;

// OCTAHEDRA[a-1] contains the six zero-based cation sites surrounding anion a.
// This is the same -0.2500 x-shift geometry as VERSION 1.
static const int OCTAHEDRA[N_OCT][OCT_SIZE] = {
    { 0,  1,  6,  9, 16, 22}, // anion 1
    { 1,  3, 22, 23, 24, 25}, // anion 2
    { 1,  2,  6, 13, 19, 25}, // anion 3
    { 0,  1,  2,  3,  4,  5}, // anion 4
    { 1,  4,  9, 10, 19, 23}, // anion 5
    { 1,  5, 10, 13, 16, 24}, // anion 6
    { 6,  7, 22, 25, 26, 30}, // anion 7
    { 0,  2,  6,  7, 17, 18}, // anion 8
    { 0,  4,  8,  9, 15, 18}, // anion 9
    { 8,  9, 22, 23, 27, 30}, // anion 10
    {10, 11, 23, 24, 27, 31}, // anion 11
    { 4,  5, 10, 11, 15, 20}, // anion 12
    { 2,  5, 12, 13, 17, 20}, // anion 13
    {12, 13, 24, 25, 26, 31}, // anion 14
    { 0,  5, 14, 15, 16, 17}, // anion 15
    { 9, 10, 15, 16, 27, 28}, // anion 16
    {14, 16, 22, 24, 26, 27}, // anion 17
    { 6, 13, 16, 17, 26, 28}, // anion 18
    { 6,  9, 18, 19, 28, 30}, // anion 19
    {19, 21, 23, 25, 30, 31}, // anion 20
    {10, 13, 19, 20, 28, 31}, // anion 21
    { 2,  4, 18, 19, 20, 21}, // anion 22
    { 0,  3,  7,  8, 14, 22}, // anion 23
    { 3,  4,  8, 11, 21, 23}, // anion 24
    { 3,  5, 11, 12, 14, 24}, // anion 25
    { 2,  3,  7, 12, 21, 25}, // anion 26
    { 7, 12, 14, 17, 26, 29}, // anion 27
    { 8, 11, 14, 15, 27, 29}, // anion 28
    {26, 27, 28, 29, 30, 31}, // anion 29
    {15, 17, 18, 20, 28, 29}, // anion 30
    { 7,  8, 18, 21, 29, 30}, // anion 31
    {11, 12, 20, 21, 29, 31}  // anion 32
};


// Cation-site order inherited from the original staged generator.  It was
// designed so that complete octahedra become available as early as possible.
static const int SITE_ORDER[CF_SITES] = {
     0,  1,  2,  3,  4,  5,
     6,  7, 17, 18,
     8,  9, 15,
    16, 22,
    14,
    12, 13, 20,
    10, 11,
    24,
    19, 25,
    21, 23,
    26, 27,
    28, 29, 30, 31
};


//=============================================================================
// SPECIALIZED FAST SOLVER FOR ONE OCCUPIED ANION CHARGE CLASS, D > 0
//
// This is the optimized successor path for Find-local-balance-32-32-a.cpp.
// It preserves the fast, low-overhead D>0 DFS: exact remaining stoichiometry,
// incremental octahedron sums, a safe CF32 symmetry break and the rigorous
// complementary-pair inequality.  The hybrid dispatcher keeps this path for
// uniform anions instead of paying the cost of general Hall-domain matching.
//=============================================================================

class FastUniformToleranceSolver
{
public:
    FastUniformToleranceSolver(
        const int cation_count[CATION_CHARGE_CLASSES],
        int anion_magnitude,
        int delta)
        : balance_(6 * anion_magnitude),
          low_(balance_ - delta),
          high_(balance_ + delta),
          delta_(delta),
          anchor_charge_(-1)
    {
        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        {
            remaining_[q] = cation_count[q];
            if (anchor_charge_ < 0 && cation_count[q] > 0)
                anchor_charge_ = q;
        }

        for (int s = 0; s < CF_SITES; ++s)
        {
            site_charge_[s] = -1;
            site_degree_[s] = 0;
        }

        for (int o = 0; o < N_OCT; ++o)
        {
            oct_sum_[o] = 0;
            oct_unassigned_[o] = OCT_SIZE;
            for (int k = 0; k < OCT_SIZE; ++k)
            {
                const int site = OCTAHEDRA[o][k];
                site_to_oct_[site][site_degree_[site]++] = o;
            }
        }

        pair_low_ = ceil_div3(balance_ - 11 * delta_);
        pair_high_ = floor_div3(balance_ + 11 * delta_);
        if (pair_low_ < 0) pair_low_ = 0;
        if (pair_high_ > 14) pair_high_ = 14;
    }

    bool solve()
    {
        if (delta_ <= 0)
            return false;

        int total_charge = 0;
        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
            total_charge += q * remaining_[q];

        const long long all_octa_sum =
            static_cast<long long>(OCT_SIZE) * total_charge;
        if (all_octa_sum < static_cast<long long>(N_OCT) * low_ ||
            all_octa_sum > static_cast<long long>(N_OCT) * high_)
            return false;

        return dfs(0);
    }

private:
    static constexpr int PARTNER[CF_SITES] = {
        31,29,27,28,26,30,11,10,13,12,7,6,9,8,19,25,
        21,23,24,14,22,16,20,17,18,15,4,2,3,1,5,0
    };

    int balance_;
    int low_;
    int high_;
    int delta_;
    int pair_low_ = 0;
    int pair_high_ = 14;
    int anchor_charge_;

    int remaining_[CATION_CHARGE_CLASSES]{};
    signed char site_charge_[CF_SITES]{};
    int oct_sum_[N_OCT]{};
    unsigned char oct_unassigned_[N_OCT]{};
    int site_to_oct_[CF_SITES][OCT_SIZE]{};
    unsigned char site_degree_[CF_SITES]{};

    static int floor_div3(int n)
    {
        return n >= 0 ? n / 3 : -((-n + 2) / 3);
    }

    static int ceil_div3(int n)
    {
        return -floor_div3(-n);
    }

    void make_bounds(int min_add[OCT_SIZE + 1],
                     int max_add[OCT_SIZE + 1]) const
    {
        for (int k = 0; k <= OCT_SIZE; ++k)
        {
            min_add[k] = 0;
            max_add[k] = 0;
        }

        int used = 0;
        int sum = 0;
        for (int q = 0; q < CATION_CHARGE_CLASSES && used < OCT_SIZE; ++q)
        {
            const int c = remaining_[q];
            for (int k = 0; k < c && used < OCT_SIZE; ++k)
            {
                sum += q;
                ++used;
                min_add[used] = sum;
            }
        }

        used = 0;
        sum = 0;
        for (int q = CATION_CHARGE_CLASSES - 1;
             q >= 0 && used < OCT_SIZE; --q)
        {
            const int c = remaining_[q];
            for (int k = 0; k < c && used < OCT_SIZE; ++k)
            {
                sum += q;
                ++used;
                max_add[used] = sum;
            }
        }
    }

    bool adjacent_feasible(int site) const
    {
        int min_add[OCT_SIZE + 1];
        int max_add[OCT_SIZE + 1];
        make_bounds(min_add, max_add);

        for (int k = 0; k < site_degree_[site]; ++k)
        {
            const int o = site_to_oct_[site][k];
            const int sum = oct_sum_[o];
            const int slots = static_cast<int>(oct_unassigned_[o]);

            if (slots == 0)
            {
                if (sum < low_ || sum > high_)
                    return false;
            }
            else
            {
                if (sum + min_add[slots] > high_)
                    return false;
                if (sum + max_add[slots] < low_)
                    return false;
            }
        }

        const int partner = PARTNER[site];
        const int qsite = static_cast<int>(site_charge_[site]);
        const int qpartner = static_cast<int>(site_charge_[partner]);

        if (qpartner >= 0)
        {
            const int pair_sum = qsite + qpartner;
            if (pair_sum < pair_low_ || pair_sum > pair_high_)
                return false;
        }
        else
        {
            int minq = -1;
            int maxq = -1;

            for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
            {
                if (remaining_[q] > 0)
                {
                    minq = q;
                    break;
                }
            }
            for (int q = CATION_CHARGE_CLASSES - 1; q >= 0; --q)
            {
                if (remaining_[q] > 0)
                {
                    maxq = q;
                    break;
                }
            }

            if (minq >= 0 &&
                (qsite + minq > pair_high_ ||
                 qsite + maxq < pair_low_))
                return false;
        }

        return true;
    }

    bool dfs(int depth)
    {
        if (depth == CF_SITES)
            return true;

        const int site = SITE_ORDER[depth];

        double desired = 0.0;
        for (int k = 0; k < site_degree_[site]; ++k)
        {
            const int o = site_to_oct_[site][k];
            desired +=
                static_cast<double>(balance_ - oct_sum_[o]) /
                static_cast<double>(oct_unassigned_[o]);
        }
        desired /= static_cast<double>(site_degree_[site]);

        pair<double, int> candidates[CATION_CHARGE_CLASSES];
        int nc = 0;

        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        {
            if (remaining_[q] <= 0)
                continue;
            if (depth == 0 && q != anchor_charge_)
                continue;
            if (depth >= 2 && depth <= 5)
            {
                const int previous = SITE_ORDER[depth - 1];
                if (q < site_charge_[previous])
                    continue;
            }

            candidates[nc++] =
                make_pair(abs(static_cast<double>(q) - desired), q);
        }

        for (int i = 1; i < nc; ++i)
        {
            const pair<double, int> key = candidates[i];
            int j = i - 1;
            while (j >= 0 &&
                   (candidates[j].first > key.first ||
                    (candidates[j].first == key.first &&
                     candidates[j].second > key.second)))
            {
                candidates[j + 1] = candidates[j];
                --j;
            }
            candidates[j + 1] = key;
        }

        for (int i = 0; i < nc; ++i)
        {
            const int q = candidates[i].second;

            --remaining_[q];
            site_charge_[site] = static_cast<signed char>(q);
            for (int k = 0; k < site_degree_[site]; ++k)
            {
                const int o = site_to_oct_[site][k];
                oct_sum_[o] += q;
                --oct_unassigned_[o];
            }

            if (adjacent_feasible(site) && dfs(depth + 1))
                return true;

            for (int k = 0; k < site_degree_[site]; ++k)
            {
                const int o = site_to_oct_[site][k];
                oct_sum_[o] -= q;
                ++oct_unassigned_[o];
            }
            site_charge_[site] = -1;
            ++remaining_[q];
        }

        return false;
    }
};

constexpr int FastUniformToleranceSolver::PARTNER[CF_SITES];


//=============================================================================
// SPECIALIZED D>0 SOLVER FOR ONE OCCUPIED ANION CHARGE + ANION VACANCIES
//
// With only one occupied anion class, Hall matching collapses to one simple
// capacity condition: at least N occupied-anion octahedra must still be able
// to reach the target interval; every other octahedron may be a vacancy.
// This avoids the 15-subset Hall loop of the general mixed-anion solver.
//=============================================================================

class FastSingleAnionVacancySolver
{
public:
    FastSingleAnionVacancySolver(
        const int cation_count[CATION_CHARGE_CLASSES],
        int anion_magnitude,
        int occupied_count,
        int delta)
        : target_(6 * anion_magnitude),
          occupied_needed_(occupied_count),
          delta_(delta),
          assigned_sites_(0),
          anchor_charge_(-1)
    {
        int rarest = CF_SITES + 1;
        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        {
            remaining_cation_[q] = cation_count[q];
            if (cation_count[q] > 0 && cation_count[q] < rarest)
            {
                rarest = cation_count[q];
                anchor_charge_ = q;
            }
        }

        for (int s = 0; s < CF_SITES; ++s)
        {
            site_charge_[s] = -1;
            site_degree_[s] = 0;
        }

        for (int o = 0; o < N_OCT; ++o)
        {
            oct_sum_[o] = 0;
            oct_unassigned_[o] = OCT_SIZE;
            for (int k = 0; k < OCT_SIZE; ++k)
            {
                const int site = OCTAHEDRA[o][k];
                site_to_oct_[site][site_degree_[site]++] = o;
            }
        }
    }

    bool solve()
    {
        if (occupied_needed_ <= 0)
            return true;
        if (occupied_needed_ > N_OCT)
            return false;
        return search();
    }

private:
    int target_;
    int occupied_needed_;
    int delta_;
    int assigned_sites_;
    int anchor_charge_;

    int remaining_cation_[CATION_CHARGE_CLASSES]{};
    signed char site_charge_[CF_SITES]{};
    int oct_sum_[N_OCT]{};
    unsigned char oct_unassigned_[N_OCT]{};
    int site_to_oct_[CF_SITES][OCT_SIZE]{};
    unsigned char site_degree_[CF_SITES]{};

    void build_reachable_sums(uint64_t reachable[OCT_SIZE + 1]) const
    {
        for (int k = 0; k <= OCT_SIZE; ++k)
            reachable[k] = 0;
        reachable[0] = uint64_t(1);

        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        {
            const int copies = min(remaining_cation_[q], OCT_SIZE);
            for (int copy = 0; copy < copies; ++copy)
            {
                for (int k = OCT_SIZE - 1; k >= 0; --k)
                {
                    if (reachable[k] != 0)
                        reachable[k + 1] |= (reachable[k] << q);
                }
            }
        }
    }

    static bool interval_reachable(uint64_t sums, int low, int high)
    {
        if (low < 0) low = 0;
        if (high > 42) high = 42;
        if (low > high) return false;
        // Both shift counts are in [0,43], never 64.
        const uint64_t mask = (uint64_t(1) << (high + 1)) -
                              (uint64_t(1) << low);
        return (sums & mask) != 0;
    }

    bool occupied_capacity_feasible() const
    {
        uint64_t reachable[OCT_SIZE + 1];
        build_reachable_sums(reachable);

        int support = 0;
        for (int o = 0; o < N_OCT; ++o)
        {
            const int missing = static_cast<int>(oct_unassigned_[o]);
            const int low_add = target_ - delta_ - oct_sum_[o];
            const int high_add = target_ + delta_ - oct_sum_[o];

            bool can_be_occupied = false;
            if (missing == 0)
            {
                can_be_occupied =
                    (oct_sum_[o] >= target_ - delta_ &&
                     oct_sum_[o] <= target_ + delta_);
            }
            else
            {
                can_be_occupied =
                    interval_reachable(reachable[missing], low_add, high_add);
            }

            if (can_be_occupied)
            {
                ++support;
                if (support >= occupied_needed_)
                    return true;
            }
        }

        return false;
    }

    void assign_site(int site, int charge)
    {
        site_charge_[site] = static_cast<signed char>(charge);
        --remaining_cation_[charge];
        ++assigned_sites_;

        for (int k = 0; k < site_degree_[site]; ++k)
        {
            const int o = site_to_oct_[site][k];
            oct_sum_[o] += charge;
            --oct_unassigned_[o];
        }
    }

    void unassign_site(int site, int charge)
    {
        for (int k = 0; k < site_degree_[site]; ++k)
        {
            const int o = site_to_oct_[site][k];
            oct_sum_[o] -= charge;
            ++oct_unassigned_[o];
        }

        --assigned_sites_;
        ++remaining_cation_[charge];
        site_charge_[site] = -1;
    }

    bool search()
    {
        if (!occupied_capacity_feasible())
            return false;

        if (assigned_sites_ == CF_SITES)
            return true;

        const int site = SITE_ORDER[assigned_sites_];

        int candidates[CATION_CHARGE_CLASSES];
        int nc = 0;

        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        {
            if (remaining_cation_[q] <= 0)
                continue;

            // Safe because the whole cation sublattice is site-transitive and
            // the anion occupied/vacancy pattern is itself free to transform.
            if (assigned_sites_ == 0 && q != anchor_charge_)
                continue;

            candidates[nc++] = q;
        }

        // Scarcer charge classes first.
        for (int i = 1; i < nc; ++i)
        {
            const int value = candidates[i];
            int j = i - 1;
            while (j >= 0 &&
                   (remaining_cation_[candidates[j]] > remaining_cation_[value] ||
                    (remaining_cation_[candidates[j]] == remaining_cation_[value] &&
                     candidates[j] > value)))
            {
                candidates[j + 1] = candidates[j];
                --j;
            }
            candidates[j + 1] = value;
        }

        for (int i = 0; i < nc; ++i)
        {
            const int q = candidates[i];
            assign_site(site, q);

            if (search())
                return true;

            unassign_site(site, q);
        }

        return false;
    }
};


// Exact necessary congruences A*q=0 modulo 2 and modulo 3.
// Rows are derived by invertible row operations over each prime field,
// eliminating columns in reverse SITE_ORDER. A row is tested as soon as
// its last variable is assigned. No assumption about anion ordering is used.
static const int MOD_ROWS[][34] = {
    {2,31,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,0,0,0,1,0,1,0,0,0,1},
    {2,30,0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,1,0},
    {2,29,0,0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,1,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0},
    {2,28,0,0,0,0,0,0,0,0,0,0,0,1,1,1,0,0,0,0,0,1,0,0,0,0,0,0,0,1,1,0,0,0},
    {2,27,0,0,0,0,0,0,1,1,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0,1,0,1,1,1,0,0,0,0},
    {2,25,0,1,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0,1,0,1,0,0,0,0,0,0},
    {2,24,0,1,0,1,0,0,0,0,0,0,1,1,0,0,0,0,0,0,0,1,1,0,1,0,1,0,0,0,0,0,0,0},
    {2,23,0,0,0,1,1,0,0,0,0,0,0,1,0,0,1,0,0,0,0,1,0,1,1,1,0,0,0,0,0,0,0,0},
    {2,21,0,1,0,1,0,0,0,1,1,0,1,0,1,0,1,0,0,1,0,1,0,1,0,0,0,0,0,0,0,0,0,0},
    {2,20,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0},
    {2,18,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,15,1,0,0,0,0,1,0,0,1,0,0,0,1,1,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,14,1,1,0,0,0,0,1,0,0,0,0,1,0,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,12,0,0,1,0,1,0,1,1,1,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,9,1,0,1,0,0,0,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,5,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,31,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,0,0,0,1,0,1,0,0,0,1},
    {3,30,0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,1,0},
    {3,29,0,0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,1,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0},
    {3,28,0,0,0,0,0,0,0,0,0,0,0,1,1,1,0,0,0,0,0,1,0,0,0,0,0,0,0,1,1,0,0,0},
    {3,27,0,0,0,0,0,0,2,2,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0,2,0,1,2,1,0,0,0,0},
    {3,26,0,0,0,0,0,0,2,2,0,0,1,1,0,2,2,2,0,0,0,0,0,2,0,2,0,1,1,0,0,0,0,0},
    {3,25,0,1,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0,1,0,1,0,0,0,0,0,0},
    {3,24,0,0,0,0,0,0,2,2,0,0,0,0,0,1,0,1,0,0,0,2,2,0,1,0,1,0,0,0,0,0,0,0},
    {3,23,0,0,0,1,2,0,0,0,0,0,0,2,0,0,1,0,0,0,0,2,0,1,2,1,0,0,0,0,0,0,0,0},
    {3,22,0,2,0,1,1,0,0,2,1,0,1,1,2,0,1,0,0,1,0,0,0,1,1,0,0,0,0,0,0,0,0,0},
    {3,21,0,1,0,0,0,1,0,0,0,0,0,0,0,1,0,0,0,1,0,1,0,1,0,0,0,0,0,0,0,0,0,0},
    {3,20,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0},
    {3,19,0,2,0,2,1,2,0,1,0,2,0,1,1,2,2,2,0,2,0,1,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,18,0,0,0,0,1,1,2,2,0,0,1,1,1,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,17,0,0,0,1,0,1,2,0,0,2,1,1,0,0,0,1,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,15,1,0,0,0,0,1,0,0,1,0,0,0,1,1,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,14,1,1,0,0,0,0,1,0,0,0,0,1,0,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,13,2,2,0,1,0,2,2,1,2,0,1,2,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,12,0,0,2,0,1,0,2,2,2,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,9,1,0,1,0,0,0,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,5,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
};

static const bool MOD2_COUNTS[33] = {true,false,false,false,false,false,true,false,true,false,true,false,true,false,true,false,true,false,true,false,true,false,true,false,true,false,true,false,false,false,false,false,true};

static const bool MOD3_COUNTS[33][33] = {
{true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,true,false,false,false,true,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,true,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,true,true,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,true,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,true,false,true,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,true,false,false,false,false,true,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{true,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false},
{true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false}};

// Pair translation (body diagonal of the 2x2x2 conventional cube).
// The simultaneous row/column pairing yields P^T P = 4I + 2J.
static constexpr int MIXED_PARTNER[CF_SITES] = {
    31,29,27,28,26,30,11,10,13,12,7,6,9,8,19,25,
    21,23,24,14,22,16,20,17,18,15,4,2,3,1,5,0
};
static constexpr unsigned ALL_PAIR_SUMS = (1u << 15) - 1;

// For x a sum of two paired cation charges and Q the total cation charge,
// the sum of twelve particular anion-centered local sums is 4*x+2*Q.
// This follows from P^T(Px)=4x+2Q*1; it holds for every configuration,
// even with vacancies, global nonneutrality or positive tolerance.
// Enumerate all possible histograms of those twelve centers. Their local
// sum interval and the complementary twenty-center interval must both
// contain the required sums. The resulting mask is a necessary condition.
static unsigned mixed_pair_sum_mask(const int* c, const int* a, int Q, int D)
{
    int low_s = 0, high_s = 0, left = 6;
    for (int q = 0; q < 8 && left; ++q) {
        const int n = std::min(left, c[q]); low_s += n*q; left -= n;
    }
    left = 6;
    for (int q = 7; q >= 0 && left; --q) {
        const int n = std::min(left, c[q]); high_s += n*q; left -= n;
    }
    // Vacancy centers have no target equation; only the rigorous global
    // min/max six-neighbor bounds apply to them.
    int low[4] = {low_s}, high[4] = {high_s};
    int total_low = a[0]*low_s, total_high = a[0]*high_s;
    for (int z = 1; z < 4; ++z) {
        low[z] = std::max(low_s, 6*z-D);
        high[z] = std::min(high_s, 6*z+D);
        if (a[z] && low[z] > high[z]) return 0;
        total_low += a[z]*low[z]; total_high += a[z]*high[z];
    }
    const int full = 6*Q;
    if (full < total_low || full > total_high) return 0;
    unsigned mask = 0;
    for (int n0 = 0; n0 <= std::min(12,a[0]); ++n0)
        for (int n1 = 0; n1 <= std::min(12-n0,a[1]); ++n1)
            for (int n2 = 0; n2 <= std::min(12-n0-n1,a[2]); ++n2) {
                const int n3 = 12-n0-n1-n2;
                if (n3 > a[3]) continue;
                const int l = n0*low[0]+n1*low[1]+n2*low[2]+n3*low[3];
                const int h = n0*high[0]+n1*high[1]+n2*high[2]+n3*high[3];
                const int lo = std::max(l, full-(total_high-h));
                const int hi = std::min(h, full-(total_low-l));
                if (lo > hi || hi < 2*Q || lo > 2*Q+56) continue;
                const int xlo = std::max(0, (lo-2*Q+3)/4);
                const int xhi = std::min(14, (hi-2*Q)/4);
                if (xlo <= xhi) mask |= (1u << (xhi+1)) - (1u << xlo);
                if (mask == ALL_PAIR_SUMS) return mask;
            }
    return mask;
}

class FastAnionCenteredSolver
{
public:
    FastAnionCenteredSolver(const int cation_count[CATION_CHARGE_CLASSES],
                            const int anion_count[ANION_CHARGE_CLASSES],
                            int delta,
                            bool vacancy_must_be_zero,
                            unsigned pair_sums_mask)
        : delta_(delta),
          vacancy_must_be_zero_(vacancy_must_be_zero),
          assigned_sites_(0), pair_sums_mask_(pair_sums_mask)
    {
        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
            remaining_cation_[q] = cation_count[q];

        for (int a = 0; a < ANION_CHARGE_CLASSES; ++a)
            anion_capacity_[a] = anion_count[a];
        for (int q = 0; q < 8; ++q)
            for (int z = 0; z < 8; ++z)
                if (pair_sums_mask_ & (1u << (q+z))) pair_allowed_[q] |= 1u << z;


        // Fixed capacities and original-to-compact mask mapping for Hall.
        int compact_index[4] = {};
        int active_count = 0;
        for (int z = 0; z < 4; ++z)
            if (anion_capacity_[z] > 0) compact_index[z] = 1 << active_count++;
        hall_subsets_ = 1 << active_count;
        for (int mask = 0; mask < (1 << 4); ++mask) {
            int compressed = 0, capacity = 0;
            for (int z = 0; z < 4; ++z) if (mask & (1 << z)) {
                compressed |= compact_index[z];
                capacity += anion_capacity_[z];
            }
            compact_mask_[mask] = static_cast<unsigned char>(compressed);
            hall_capacity_[compressed] = static_cast<unsigned char>(capacity);
        }

        for (int s = 0; s < CF_SITES; ++s)
        {
            site_charge_[s] = -1;
            site_degree_[s] = 0;
        }

        for (int o = 0; o < N_OCT; ++o)
        {
            oct_sum_[o] = 0;
            oct_unassigned_[o] = OCT_SIZE;
            for (int k = 0; k < OCT_SIZE; ++k)
            {
                const int s = OCTAHEDRA[o][k];
                site_to_oct_[s][site_degree_[s]++] = o;
            }
        }
    }

    bool solve()
    {
        // With negative delta, the original abs(error) <= delta test can never
        // accept an occupied anion.  Preserve that behavior exactly.
        if (delta_ < 0)
            return anion_capacity_[0] == CF_SITES;

        use_modular_ = delta_ == 0 &&
            (anion_capacity_[0] == 0 || vacancy_must_be_zero_);
        if (use_modular_) {
            int r2=0,r31=0,r32=0;
            for (int q=0;q<8;++q) {
                if(q%2) r2+=remaining_cation_[q];
                if(q%3==1) r31+=remaining_cation_[q];
                if(q%3==2) r32+=remaining_cation_[q];
            }
            if(!MOD2_COUNTS[r2] || !MOD3_COUNTS[r31][r32]) return false;
        }
        int anchor = -1;
        for (int q=0; q<8; ++q)
            if (remaining_cation_[q]>0 && (anchor<0 || remaining_cation_[q]<remaining_cation_[anchor])) anchor=q;
        if (anchor<0) return false;
        // CF32 hypergraph is site-transitive; translate any occurrence of
        // the selected charge to SITE_ORDER[0], translating anions with it.
        // Verified explicit automorphisms are in experiments/symmetry_maps.json.
        assign_site(SITE_ORDER[0], anchor);
        return search();
    }

private:
    int hall_subsets_ = 0;
    unsigned char compact_mask_[1 << 4] = {};
    unsigned char hall_capacity_[1 << 4] = {};
    unsigned pair_sums_mask_;
    unsigned pair_allowed_[8] = {};
    bool use_modular_ = false;
    int delta_;
    bool vacancy_must_be_zero_;
    int assigned_sites_;

    int remaining_cation_[CATION_CHARGE_CLASSES];
    int anion_capacity_[ANION_CHARGE_CLASSES];

    signed char site_charge_[CF_SITES];
    int oct_sum_[N_OCT];
    unsigned char oct_unassigned_[N_OCT];

    int site_to_oct_[CF_SITES][OCT_SIZE];
    unsigned char site_degree_[CF_SITES];

    // reachable[k]: bit s is 1 iff exactly k still-unassigned cation sites can
    // be filled from the remaining global stoichiometry with charge sum s.
    void build_reachable_sums(uint64_t reachable[OCT_SIZE + 1]) const
    {
        for (int k = 0; k <= OCT_SIZE; ++k)
            reachable[k] = 0;
        reachable[0] = uint64_t(1);

        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        {
            const int copies = (remaining_cation_[q] < OCT_SIZE)
                             ? remaining_cation_[q]
                             : OCT_SIZE;

            for (int copy = 0; copy < copies; ++copy)
            {
                for (int k = OCT_SIZE - 1; k >= 0; --k)
                {
                    if (reachable[k] != 0)
                        reachable[k + 1] |= (reachable[k] << q);
                }
            }
        }
    }

    bool interval_reachable(uint64_t sums, int low, int high) const
    {
        if (low < 0) low = 0;
        if (high > 42) high = 42;
        if (low > high) return false;
        // Both shift counts are in [0,43], never 64.
        const uint64_t mask = (uint64_t(1) << (high + 1)) -
                              (uint64_t(1) << low);
        return (sums & mask) != 0;
    }

    unsigned char anion_domain_for_oct(int o,
                                        const uint64_t reachable[OCT_SIZE + 1]) const
    {
        unsigned char domain = 0;

        const int missing = static_cast<int>(oct_unassigned_[o]);
        const uint64_t possible_add = reachable[missing];

        // A vacancy has no local equation in VERSION 1.  In the important
        // exact charge-balanced case, however, summing all occupied equations
        // proves that every vacancy-centered octahedron must have total cation
        // charge zero.  Use that derived condition as a safe extra pruning rule.
        if (anion_capacity_[0] > 0)
        {
            if (!vacancy_must_be_zero_ ||
                (oct_sum_[o] == 0 && (possible_add & uint64_t(1)) != 0))
            {
                domain |= 1u;
            }
        }

        for (int magnitude = 1; magnitude <= 3; ++magnitude)
        {
            if (anion_capacity_[magnitude] <= 0)
                continue;

            const int target = 6 * magnitude;
            const int low_add  = target - delta_ - oct_sum_[o];
            const int high_add = target + delta_ - oct_sum_[o];

            if (interval_reachable(possible_add, low_add, high_add))
                domain |= static_cast<unsigned char>(1u << magnitude);
        }

        return domain;
    }

    // Generalized Hall test for assigning 32 octahedra to up to four anion
    // classes with exact capacities.  For every class subset S, the number of
    // octahedra whose entire domain lies inside S must not exceed capacity(S).
    bool anion_capacity_feasible(unsigned char domains[N_OCT]) const
    {
        uint64_t reachable[OCT_SIZE + 1];
        build_reachable_sums(reachable);
        int forced[1 << 4];
        std::fill_n(forced, hall_subsets_, 0);
        for (int i = 0; i < N_OCT; ++i) {
            domains[i] = anion_domain_for_oct(i, reachable);
            if (domains[i] == 0) return false;
            const unsigned mask = compact_mask_[domains[i]];
            if (++forced[mask] > hall_capacity_[mask]) return false;
        }
        // Subset zeta transform: forced[S] = sum_{T subseteq S} frequency[T].
        // This is exactly the original capacitated Hall condition, not a relaxation.
        for (int bit = 1; bit < hall_subsets_; bit <<= 1)
            for (int start = 0; start < hall_subsets_; start += 2 * bit)
                for (int j = 0; j < bit; ++j)
                    forced[start + bit + j] += forced[start + j];
        for (int mask = 1; mask < hall_subsets_; ++mask)
            if (forced[mask] > hall_capacity_[mask]) return false;
        return true;
    }

    int choose_next_site(const unsigned char domains[N_OCT]) const
    {
        (void)domains;
        if (assigned_sites_ < 0 || assigned_sites_ >= CF_SITES)
            return -1;
        return SITE_ORDER[assigned_sites_];
    }

    void assign_site(int site, int charge)
    {
        site_charge_[site] = static_cast<signed char>(charge);
        --remaining_cation_[charge];
        ++assigned_sites_;

        for (int j = 0; j < site_degree_[site]; ++j)
        {
            const int o = site_to_oct_[site][j];
            oct_sum_[o] += charge;
            --oct_unassigned_[o];
        }
    }

    void unassign_site(int site, int charge)
    {
        for (int j = 0; j < site_degree_[site]; ++j)
        {
            const int o = site_to_oct_[site][j];
            oct_sum_[o] -= charge;
            ++oct_unassigned_[o];
        }

        --assigned_sites_;
        ++remaining_cation_[charge];
        site_charge_[site] = -1;
    }

    bool search()
    {
        unsigned char domains[N_OCT];
        if (!anion_capacity_feasible(domains))
            return false;

        if (assigned_sites_ == CF_SITES)
            return true;

        const int site = choose_next_site(domains);
        if (site < 0)
            return false;

        // Try scarcer charge classes first.  This tends to expose impossible
        // stoichiometric branches early while still preserving completeness.
        int candidates[CATION_CHARGE_CLASSES];
        int candidate_count = 0;
        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
            if (remaining_cation_[q] > 0)
                candidates[candidate_count++] = q;

        for (int i = 1; i < candidate_count; ++i)
        {
            const int value = candidates[i];
            int j = i - 1;
            while (j >= 0 &&
                   (remaining_cation_[candidates[j]] > remaining_cation_[value] ||
                    (remaining_cation_[candidates[j]] == remaining_cation_[value] &&
                     candidates[j] > value)))
            {
                candidates[j + 1] = candidates[j];
                --j;
            }
            candidates[j + 1] = value;
        }

        // Restrict only the candidate residues implied by completed linear
        // combinations of exact octahedron equations. All other candidates
        // retain the original exhaustive search and exact Hall test.
        unsigned allowed = 255u;
        if (use_modular_) {
            for (const auto& row : MOD_ROWS) {
                if (row[1] != assigned_sites_) continue;
                int sum = 0;
                for (int j = 0; j < assigned_sites_; ++j)
                    sum += row[j+2] * site_charge_[SITE_ORDER[j]];
                for (int q = 0; q < 8; ++q)
                    if ((sum + q) % row[0] != 0) allowed &= ~(1u << q);
            }
        }
        for (int i = 0; i < candidate_count; ++i)
        {
            const int q = candidates[i];
            if (!(allowed & (1u << q))) continue;
            if (pair_sums_mask_ != ALL_PAIR_SUMS) {
                const int mate = site_charge_[MIXED_PARTNER[site]];
                if (mate >= 0) {
                    if (!(pair_allowed_[q] & (1u << mate))) continue;
                } else {
                    bool possible = false;
                    for (int z = 0; z < 8; ++z)
                        if ((pair_allowed_[q] & (1u << z)) &&
                            remaining_cation_[z] > (z == q ? 1 : 0)) {
                            possible = true; break;
                        }
                    if (!possible) continue;
                }
            }
            assign_site(site, q);

            if (search())
                return true;

            unassign_site(site, q);
        }

        return false;
    }
};


static int popcount32(uint32_t x)
{
    int n = 0;
    while (x)
    {
        x &= (x - 1);
        ++n;
    }
    return n;
}

// Exact minimum number of distinct cation sites covered by v vacancy-centered
// octahedra for v <= 4.  This is tiny (at most C(32,4)=35960 combinations) and
// is cached.  For larger v, return the conservative lower bound 6.
static int minimum_zero_sites_for_vacancies(int v)
{
    if (v <= 0) return 0;
    if (v > 4) return 6;

    // Function-local static initialization is thread-safe in C++11 and later.
    // Compute the four small geometry constants exactly once, then only read
    // them from all worker threads.
    static const array<int, 5> cache = []() {
        array<int, 5> result{};
        result[0] = 0;
        result[1] = 6;

        uint32_t oct_mask[N_OCT];
        for (int o = 0; o < N_OCT; ++o)
        {
            uint32_t m = 0;
            for (int k = 0; k < OCT_SIZE; ++k)
                m |= (uint32_t(1) << OCTAHEDRA[o][k]);
            oct_mask[o] = m;
        }

        int best2 = CF_SITES + 1;
        for (int a = 0; a < N_OCT; ++a)
        for (int b = a + 1; b < N_OCT; ++b)
            best2 = min(best2, popcount32(oct_mask[a] | oct_mask[b]));
        result[2] = best2;

        int best3 = CF_SITES + 1;
        for (int a = 0; a < N_OCT; ++a)
        for (int b = a + 1; b < N_OCT; ++b)
        for (int c = b + 1; c < N_OCT; ++c)
            best3 = min(best3, popcount32(oct_mask[a] | oct_mask[b] | oct_mask[c]));
        result[3] = best3;

        int best4 = CF_SITES + 1;
        for (int a = 0; a < N_OCT; ++a)
        for (int b = a + 1; b < N_OCT; ++b)
        for (int c = b + 1; c < N_OCT; ++c)
        for (int d = c + 1; d < N_OCT; ++d)
            best4 = min(best4, popcount32(oct_mask[a] | oct_mask[b] |
                                         oct_mask[c] | oct_mask[d]));
        result[4] = best4;

        return result;
    }();

    return cache[static_cast<size_t>(v)];
}

static uint64_t histogram_key_from_counts(const int count[8])
{
    uint64_t key = 0;
    for (int q = 0; q < 8; ++q)
        key |= (static_cast<uint64_t>(count[q]) << (6 * q));
    return key;
}

static uint64_t histogram_add_pair(uint64_t key, int q, int k)
{
    key += (uint64_t(1) << (6 * q));
    key += (uint64_t(1) << (6 * (k - q)));
    return key;
}

// Specialized exact solver used when all 32 anions have the same nonzero
// charge.  It is the same 10-variable CF32 reduction used by
// Find-local-balance-32-32-a.cpp, retained here as a fast path.
static bool uniform_exact_fast_path(const int cation_count[8], int magnitude)
{
    const int balance = 6 * magnitude;
    const int k = balance / 3; // 2, 4 or 6

    unsigned int domain_mask = 0;
    for (int q = 0; q < 8; ++q)
        if (cation_count[q] > 0)
            domain_mask |= (1u << q);

    // Necessary complementary-pair histogram condition.
    for (int q = 0; q < 8; ++q)
    {
        if (cation_count[q] == 0) continue;
        const int other = k - q;
        if (other < 0 || other > 7 || cation_count[other] == 0)
            return false;
        if (q == other)
        {
            if (cation_count[q] & 1) return false;
        }
        else if (cation_count[q] != cation_count[other])
        {
            return false;
        }
    }

    const int cache_id = (k << 8) | static_cast<int>(domain_mask);

    // This cache is tiny (only a limited number of k/domain combinations), but
    // it is shared by all workers.  Store immutable sets behind shared_ptr so a
    // worker can release the mutex immediately after obtaining the cached set.
    typedef unordered_set<uint64_t> FeasibleSet;
    static unordered_map<int, shared_ptr<const FeasibleSet> > feasible_cache;
    static mutex feasible_cache_mutex;

    shared_ptr<const FeasibleSet> cached_set;
    {
        lock_guard<mutex> lock(feasible_cache_mutex);
        const auto it = feasible_cache.find(cache_id);
        if (it != feasible_cache.end())
            cached_set = it->second;
    }

    if (!cached_set)
    {
        vector<int> D;
        bool domain_ok = true;
        for (int q = 0; q < 8; ++q)
        {
            if (domain_mask & (1u << q))
            {
                const int other = k - q;
                if (other < 0 || other > 7 ||
                    (domain_mask & (1u << other)) == 0)
                {
                    domain_ok = false;
                    break;
                }
                D.push_back(q);
            }
        }

        shared_ptr<FeasibleSet> generated(new FeasibleSet());

        if (domain_ok)
        {
            generated->reserve(4096);

            for (size_t ff = 0; ff < D.size(); ++ff)
            for (size_t gg = 0; gg < D.size(); ++gg)
            for (size_t hh = 0; hh < D.size(); ++hh)
            for (size_t ii = 0; ii < D.size(); ++ii)
            for (size_t jj = 0; jj < D.size(); ++jj)
            {
                const int f=D[ff], g=D[gg], h=D[hh], i=D[ii], j=D[jj];
                const int p5 = -2*k + f+g+h+i+j;
                if (p5 < 0 || p5 > 7 || (domain_mask & (1u << p5)) == 0) continue;

                for (size_t cc = 0; cc < D.size(); ++cc)
                for (size_t ee = 0; ee < D.size(); ++ee)
                for (size_t dd = 0; dd < D.size(); ++dd)
                {
                    const int c=D[cc], e=D[ee], d=D[dd];
                    const int p21 = c+d+e-g-h;
                    if (p21 < 0 || p21 > 7 || (domain_mask & (1u << p21)) == 0) continue;

                    for (size_t bb = 0; bb < D.size(); ++bb)
                    {
                        const int b=D[bb];
                        const int p15 = -2*k+b+c+e+i+j;
                        if (p15 < 0 || p15 > 7 || (domain_mask & (1u << p15)) == 0) continue;

                        for (size_t aa = 0; aa < D.size(); ++aa)
                        {
                            const int a=D[aa];
                            const int p8 = k+a-b+d-h-i;
                            if (p8 < 0 || p8 > 7 || (domain_mask & (1u << p8)) == 0) continue;
                            const int p10 = k+a+d+e-f-g-h-i;
                            if (p10 < 0 || p10 > 7 || (domain_mask & (1u << p10)) == 0) continue;
                            const int p7 = -2*k-a+b+c+f+h+i+j;
                            if (p7 < 0 || p7 > 7 || (domain_mask & (1u << p7)) == 0) continue;

                            uint64_t key = 0;
                            key = histogram_add_pair(key, j,   k);
                            key = histogram_add_pair(key, h,   k);
                            key = histogram_add_pair(key, f,   k);
                            key = histogram_add_pair(key, g,   k);
                            key = histogram_add_pair(key, p5,  k);
                            key = histogram_add_pair(key, i,   k);
                            key = histogram_add_pair(key, p7,  k);
                            key = histogram_add_pair(key, p8,  k);
                            key = histogram_add_pair(key, a,   k);
                            key = histogram_add_pair(key, p10, k);
                            key = histogram_add_pair(key, p15, k);
                            key = histogram_add_pair(key, e,   k);
                            key = histogram_add_pair(key, b,   k);
                            key = histogram_add_pair(key, c,   k);
                            key = histogram_add_pair(key, d,   k);
                            key = histogram_add_pair(key, p21, k);
                            generated->insert(key);
                        }
                    }
                }
            }
        }

        {
            lock_guard<mutex> lock(feasible_cache_mutex);
            const auto inserted =
                feasible_cache.emplace(cache_id,
                    static_pointer_cast<const FeasibleSet>(generated));
            cached_set = inserted.first->second;
        }
    }

    return cached_set->find(histogram_key_from_counts(cation_count)) !=
           cached_set->end();
}

// Exact, complete catalogue for strict neutral anion-centered CF32.
// Seven cation and three anion counts are packed in 60 bits; the two
// remaining counts are determined by the two 32-site totals.
static bool strict_neutral_catalog_a(const int* c, const int* a)
{
    uint64_t key = 0;
    for (int q = 0; q < 7; ++q) key |= uint64_t(c[q]) << (6*q);
    for (int z = 0; z < 3; ++z) key |= uint64_t(a[z]) << (42+6*z);
    return std::binary_search(std::begin(hnf53_catalog::a_keys),
                              std::end(hnf53_catalog::a_keys), key);
}

bool solve_HNF_53(const Stoichiometry& composition, RunContext& context)
{
    const int* cation_count = composition.cation.data();
    const int* anion_count = composition.anion.data();
    const int delta = context.delta;
    int total_c = 0;
    for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        total_c += cation_count[q];

    int total_a = 0;
    for (int a = 0; a < ANION_CHARGE_CLASSES; ++a)
        total_a += anion_count[a];

    if (total_c != CF_SITES || total_a != CF_SITES)
        return false;

    int cation_charge_sum = 0;
    for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        cation_charge_sum += q * cation_count[q];

    int anion_abs_charge_sum = 0;
    for (int a = 1; a < ANION_CHARGE_CLASSES; ++a)
        anion_abs_charge_sum += a * anion_count[a];

    // Neutrality and D=0 force zero neighbor sums at vacant centers,
    // hence Mq=6a at every position. The complete catalogue covers all
    // allowed charges, including +6/+7, without recursive search.
    if (delta == 0 && cation_charge_sum == anion_abs_charge_sum) {
        if (anion_count[0] == CF_SITES)
            context.path_all_center_vacancy.fetch_add(1, memory_order_relaxed);
        else if (std::any_of(anion_count + 1, anion_count + 4,
                             [](int n) { return n == CF_SITES; }))
            context.path_uniform_d0.fetch_add(1, memory_order_relaxed);
        else
            context.path_general_mixed.fetch_add(1, memory_order_relaxed);
        return strict_neutral_catalog_a(cation_count, anion_count);
    }

    // If all 32 anions are identical and D=0, use the same rank-22 / 10-free-
    // variable reduction as the dedicated exact CF32 solver.
    if (delta == 0 && anion_count[0] == 0)
    {
        for (int magnitude = 1; magnitude <= 3; ++magnitude)
        {
            if (anion_count[magnitude] == CF_SITES)
            {
                context.path_uniform_d0.fetch_add(1, memory_order_relaxed);
                return uniform_exact_fast_path(cation_count, magnitude);
            }
        }
    }

    // If all 32 anions are identical and D>0, avoid the general Hall-domain
    // machinery and use the specialized CF32 tolerance solver.
    if (delta > 0 && anion_count[0] == 0)
    {
        for (int magnitude = 1; magnitude <= 3; ++magnitude)
        {
            if (anion_count[magnitude] == CF_SITES)
            {
                context.path_uniform_dpos.fetch_add(1, memory_order_relaxed);
                FastUniformToleranceSolver solver(
                    cation_count, magnitude, delta);
                return solver.solve();
            }
        }
    }

    // All anion positions vacant: there is no anion-centered local equation.
    if (anion_count[0] == CF_SITES)
    {
        context.path_all_center_vacancy.fetch_add(1, memory_order_relaxed);
        return true;
    }

    // D>0 with exactly one occupied anion charge class plus vacancies:
    // use the cheaper one-capacity solver instead of full 4-class Hall tests.
    if (delta > 0 && anion_count[0] > 0)
    {
        int occupied_classes = 0;
        int occupied_magnitude = 0;
        int occupied_count = 0;

        for (int magnitude = 1; magnitude <= 3; ++magnitude)
        {
            if (anion_count[magnitude] > 0)
            {
                ++occupied_classes;
                occupied_magnitude = magnitude;
                occupied_count = anion_count[magnitude];
            }
        }

        if (occupied_classes == 1)
        {
            context.path_single_center_vacancy.fetch_add(1, memory_order_relaxed);
            FastSingleAnionVacancySolver solver(
                cation_count,
                occupied_magnitude,
                occupied_count,
                delta);
            return solver.solve();
        }
    }

    bool vacancy_must_be_zero = false;

    // For D=0, summing all 32 octahedral cation sums gives 6 times the total
    // cation charge.  Occupied anions account for their exact target sums; the
    // remainder must be the sum around vacancy-centered octahedra.
    if (delta == 0)
    {
        const long long vacancy_sum_required =
            6LL * static_cast<long long>(cation_charge_sum - anion_abs_charge_sum);
        const int vacancy_count = anion_count[0];

        if (vacancy_count == 0)
        {
            if (vacancy_sum_required != 0)
                return false;
        }
        else
        {
            int min_q = 8;
            int max_q = -1;
            for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
            {
                if (cation_count[q] > 0)
                {
                    min_q = min(min_q, q);
                    max_q = max(max_q, q);
                }
            }

            const long long min_possible =
                6LL * vacancy_count * static_cast<long long>(min_q);
            const long long max_possible =
                6LL * vacancy_count * static_cast<long long>(max_q);

            if (vacancy_sum_required < min_possible ||
                vacancy_sum_required > max_possible)
                return false;

            if (vacancy_sum_required == 0)
            {
                vacancy_must_be_zero = true;

                // Every vacancy octahedron must consist entirely of q=0 sites.
                // For up to four vacancies compute the exact minimum union size
                // of such octahedra and reject impossible stoichiometries now.
                const int required_zero_sites =
                    minimum_zero_sites_for_vacancies(vacancy_count);
                if (cation_count[0] < required_zero_sites)
                    return false;
            }
        }
    }

    // Cheap global necessary condition when there are no anion vacancies:
    // every cation site belongs to six anion-centered octahedra.
    if (anion_count[0] == 0 && delta >= 0)
    {
        const long long global_error =
            6LL * (static_cast<long long>(cation_charge_sum) -
                   static_cast<long long>(anion_abs_charge_sum));
        const long long max_error = 32LL * static_cast<long long>(delta);

        if (global_error < -max_error || global_error > max_error)
            return false;
    }

    context.path_general_mixed.fetch_add(1, memory_order_relaxed);

    // Repeated stoichiometries/variants with the same charge histogram are
    // mathematically identical for this filter. Reuse results, but keep the
    // cache bounded so RAM cannot grow with an arbitrarily large input file.

    bool cached_result = false;
    if (context.lookup(composition, cached_result))
        return cached_result;

    const unsigned pair_sums_mask = delta >= 0
        ? mixed_pair_sum_mask(cation_count, anion_count, cation_charge_sum, delta)
        : ALL_PAIR_SUMS;
    if (!pair_sums_mask) {
        context.store(composition, false);
        return false;
    }
    FastAnionCenteredSolver solver(
        cation_count, anion_count, delta, vacancy_must_be_zero, pair_sums_mask);
    const bool result = solver.solve();
    context.solver_calls.fetch_add(1, memory_order_relaxed);

    context.store(composition, result);
    return result;
}

} // namespace

const SolverDescriptor HNF_53_a{53, CF_SITES, {{{2,2,2},{0,4,0},{0,0,4}}}, solve_HNF_53,BalanceCenter::Anion};
