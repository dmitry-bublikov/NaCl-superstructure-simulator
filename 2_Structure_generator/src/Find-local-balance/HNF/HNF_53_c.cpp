// HNF 53: specialized cation-centered CF32 solver.
// Mathematical core from Dmitry Bublikov's Find-local-balance-32-32-c.cpp.
// Geometry and all original pruning/fast paths retained.
#include "HNF.h"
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

static const int ANION_MAG_CLASSES = 4;   // magnitudes 0..3; 0 == vacancy
// CATION_CHARGE_CLASSES defined in HNF.h
static const int OCT_SIZE = 6;
static const int N_OCT = 32;

// OCTAHEDRA[a] contains the six cation sites adjacent to anion site a.
// In this mirror solver, assigning anion site a updates exactly these six
// cation-centered octahedra.  Thus this is the transposed use of the same
// bipartite CF32 graph, with no change to the physical geometry.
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

// Any complete permutation of the 32 anion sites is correct.  Reusing the
// staged order from the original solver preserves a good early-constraint
// behaviour while the graph is used in the opposite direction.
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
// SPECIALIZED FAST SOLVER: UNIFORM OCCUPIED CATION CENTERS, D > 0
//
// All 32 cation centers have the same positive charge, so every cation-centered
// octahedron has the same target interval.  The expensive multi-class Hall test
// is unnecessary: assign only the 32 anion magnitudes and keep the 32 center
// sums incrementally.  Exact remaining-stoichiometry bounds and a rigorously
// valid CF32 complementary-pair inequality prune the DFS.
//
// The PARTNER relation is valid for the transposed CF32 incidence matrix as
// well.  If every center error is bounded by delta, then for each partner pair
// |3*(m_i+m_j)-target| <= 11*delta.  Therefore the integer pair sum must lie in
// [ceil((target-11*delta)/3), floor((target+11*delta)/3)].
//=============================================================================

class FastUniformCationToleranceSolver
{
public:
    FastUniformCationToleranceSolver(
        const int anion_count[ANION_MAG_CLASSES],
        int center_charge,
        int delta)
        : target_(6 * center_charge),
          low_(target_ - delta),
          high_(target_ + delta),
          delta_(delta),
          anchor_magnitude_(-1)
    {
        int rarest = CF_SITES + 1;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            remaining_[a] = anion_count[a];
            if (anion_count[a] > 0 && anion_count[a] < rarest)
            {
                rarest = anion_count[a];
                anchor_magnitude_ = a;
            }
        }

        for (int s = 0; s < CF_SITES; ++s)
            site_magnitude_[s] = -1;

        for (int c = 0; c < N_OCT; ++c)
        {
            center_sum_[c] = 0;
            center_unassigned_[c] = OCT_SIZE;
        }

        pair_low_ = ceil_div3(target_ - 11 * delta_);
        pair_high_ = floor_div3(target_ + 11 * delta_);
        if (pair_low_ < 0) pair_low_ = 0;
        if (pair_high_ > 6) pair_high_ = 6; // two anion magnitudes, each 0..3
    }

    bool solve()
    {
        if (delta_ <= 0)
            return false;
        if (anchor_magnitude_ < 0)
            return false;

        int total_magnitude = 0;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
            total_magnitude += a * remaining_[a];

        // Each anion site belongs to six cation-centered octahedra.
        const long long all_center_sum =
            static_cast<long long>(OCT_SIZE) * total_magnitude;
        if (all_center_sum < static_cast<long long>(N_OCT) * low_ ||
            all_center_sum > static_cast<long long>(N_OCT) * high_)
            return false;

        return dfs(0);
    }

private:
    static constexpr int PARTNER[CF_SITES] = {
        31,29,27,28,26,30,11,10,13,12,7,6,9,8,19,25,
        21,23,24,14,22,16,20,17,18,15,4,2,3,1,5,0
    };

    int target_;
    int low_;
    int high_;
    int delta_;
    int pair_low_ = 0;
    int pair_high_ = 6;
    int anchor_magnitude_;

    int remaining_[ANION_MAG_CLASSES]{};
    signed char site_magnitude_[CF_SITES]{};
    int center_sum_[N_OCT]{};
    unsigned char center_unassigned_[N_OCT]{};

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
        for (int a = 0; a < ANION_MAG_CLASSES && used < OCT_SIZE; ++a)
        {
            const int count = remaining_[a];
            for (int k = 0; k < count && used < OCT_SIZE; ++k)
            {
                sum += a;
                ++used;
                min_add[used] = sum;
            }
        }

        used = 0;
        sum = 0;
        for (int a = ANION_MAG_CLASSES - 1;
             a >= 0 && used < OCT_SIZE; --a)
        {
            const int count = remaining_[a];
            for (int k = 0; k < count && used < OCT_SIZE; ++k)
            {
                sum += a;
                ++used;
                max_add[used] = sum;
            }
        }
    }

    bool adjacent_feasible(int anion_site) const
    {
        int min_add[OCT_SIZE + 1];
        int max_add[OCT_SIZE + 1];
        make_bounds(min_add, max_add);

        // Assigning one anion site changes exactly the six cation centers listed
        // in OCTAHEDRA[anion_site].
        for (int k = 0; k < OCT_SIZE; ++k)
        {
            const int c = OCTAHEDRA[anion_site][k];
            const int sum = center_sum_[c];
            const int slots = static_cast<int>(center_unassigned_[c]);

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

        const int partner = PARTNER[anion_site];
        const int here = static_cast<int>(site_magnitude_[anion_site]);
        const int there = static_cast<int>(site_magnitude_[partner]);

        if (there >= 0)
        {
            const int pair_sum = here + there;
            if (pair_sum < pair_low_ || pair_sum > pair_high_)
                return false;
        }
        else
        {
            int min_a = -1;
            int max_a = -1;
            for (int a = 0; a < ANION_MAG_CLASSES; ++a)
            {
                if (remaining_[a] > 0)
                {
                    min_a = a;
                    break;
                }
            }
            for (int a = ANION_MAG_CLASSES - 1; a >= 0; --a)
            {
                if (remaining_[a] > 0)
                {
                    max_a = a;
                    break;
                }
            }

            if (min_a >= 0 &&
                (here + min_a > pair_high_ ||
                 here + max_a < pair_low_))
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
        for (int k = 0; k < OCT_SIZE; ++k)
        {
            const int c = OCTAHEDRA[site][k];
            desired +=
                static_cast<double>(target_ - center_sum_[c]) /
                static_cast<double>(center_unassigned_[c]);
        }
        desired /= static_cast<double>(OCT_SIZE);

        pair<double, int> candidates[ANION_MAG_CLASSES];
        int nc = 0;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            if (remaining_[a] <= 0)
                continue;
            if (depth == 0 && a != anchor_magnitude_)
                continue;

            // With site 0 anchored, the CF32 dual-hypergraph stabilizer can
            // permute sites 1..5 of the first completed center.  Sorting these
            // five magnitudes removes equivalent branches without losing a
            // distinct solution, mirroring the proven anion-centered path.
            if (depth >= 2 && depth <= 5)
            {
                const int previous = SITE_ORDER[depth - 1];
                if (a < site_magnitude_[previous])
                    continue;
            }

            candidates[nc++] =
                make_pair(abs(static_cast<double>(a) - desired), a);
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
            const int a = candidates[i].second;

            --remaining_[a];
            site_magnitude_[site] = static_cast<signed char>(a);
            for (int k = 0; k < OCT_SIZE; ++k)
            {
                const int c = OCTAHEDRA[site][k];
                center_sum_[c] += a;
                --center_unassigned_[c];
            }

            if (adjacent_feasible(site) && dfs(depth + 1))
                return true;

            for (int k = 0; k < OCT_SIZE; ++k)
            {
                const int c = OCTAHEDRA[site][k];
                center_sum_[c] -= a;
                ++center_unassigned_[c];
            }
            site_magnitude_[site] = -1;
            ++remaining_[a];
        }

        return false;
    }
};

constexpr int FastUniformCationToleranceSolver::PARTNER[CF_SITES];


//=============================================================================
// SPECIALIZED FAST SOLVER: ONE OCCUPIED CATION CHARGE + CATION VACANCIES, D>0
//
// With only one occupied cation charge class, every cation center has a domain
// {occupied target, vacancy}.  The full up-to-8-class Hall enumeration therefore
// collapses to one exact capacity condition: at least occupied_needed_ centers
// must still be able to reach the target interval.  The remaining centers may
// be cation vacancies.  The final complete assignment is checked exactly.
//=============================================================================

class FastSingleCationVacancySolver
{
public:
    FastSingleCationVacancySolver(
        const int anion_count[ANION_MAG_CLASSES],
        int center_charge,
        int occupied_count,
        int delta)
        : target_(6 * center_charge),
          occupied_needed_(occupied_count),
          delta_(delta),
          assigned_sites_(0),
          anchor_magnitude_(-1)
    {
        int rarest = CF_SITES + 1;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            remaining_anion_[a] = anion_count[a];
            if (anion_count[a] > 0 && anion_count[a] < rarest)
            {
                rarest = anion_count[a];
                anchor_magnitude_ = a;
            }
        }

        for (int s = 0; s < CF_SITES; ++s)
            anion_site_magnitude_[s] = -1;

        for (int c = 0; c < N_OCT; ++c)
        {
            center_sum_[c] = 0;
            center_unassigned_[c] = OCT_SIZE;
        }
    }

    bool solve()
    {
        if (occupied_needed_ <= 0)
            return true;
        if (occupied_needed_ > N_OCT)
            return false;
        if (anchor_magnitude_ < 0)
            return false;
        return search();
    }

private:
    int target_;
    int occupied_needed_;
    int delta_;
    int assigned_sites_;
    int anchor_magnitude_;

    int remaining_anion_[ANION_MAG_CLASSES]{};
    signed char anion_site_magnitude_[CF_SITES]{};
    int center_sum_[N_OCT]{};
    unsigned char center_unassigned_[N_OCT]{};

    void build_reachable_sums(uint64_t reachable[OCT_SIZE + 1]) const
    {
        for (int k = 0; k <= OCT_SIZE; ++k)
            reachable[k] = 0;
        reachable[0] = uint64_t(1);

        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            const int copies = min(remaining_anion_[a], OCT_SIZE);
            for (int copy = 0; copy < copies; ++copy)
            {
                for (int k = OCT_SIZE - 1; k >= 0; --k)
                {
                    if (reachable[k] != 0)
                        reachable[k + 1] |= (reachable[k] << a);
                }
            }
        }
    }

    static bool interval_reachable(uint64_t sums, int low, int high)
    {
        if (low < 0) low = 0;
        if (high > 18) high = 18;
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
        for (int c = 0; c < N_OCT; ++c)
        {
            const int missing = static_cast<int>(center_unassigned_[c]);
            const int low_add = target_ - delta_ - center_sum_[c];
            const int high_add = target_ + delta_ - center_sum_[c];

            bool can_be_occupied = false;
            if (missing == 0)
            {
                can_be_occupied =
                    (center_sum_[c] >= target_ - delta_ &&
                     center_sum_[c] <= target_ + delta_);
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

    void assign_site(int site, int magnitude)
    {
        anion_site_magnitude_[site] = static_cast<signed char>(magnitude);
        --remaining_anion_[magnitude];
        ++assigned_sites_;

        for (int k = 0; k < OCT_SIZE; ++k)
        {
            const int c = OCTAHEDRA[site][k];
            center_sum_[c] += magnitude;
            --center_unassigned_[c];
        }
    }

    void unassign_site(int site, int magnitude)
    {
        for (int k = 0; k < OCT_SIZE; ++k)
        {
            const int c = OCTAHEDRA[site][k];
            center_sum_[c] -= magnitude;
            ++center_unassigned_[c];
        }

        --assigned_sites_;
        ++remaining_anion_[magnitude];
        anion_site_magnitude_[site] = -1;
    }

    bool search()
    {
        if (!occupied_capacity_feasible())
            return false;

        if (assigned_sites_ == CF_SITES)
            return true;

        const int site = SITE_ORDER[assigned_sites_];

        int candidates[ANION_MAG_CLASSES];
        int nc = 0;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            if (remaining_anion_[a] <= 0)
                continue;
            if (assigned_sites_ == 0 && a != anchor_magnitude_)
                continue;
            candidates[nc++] = a;
        }

        // Scarcer anion magnitudes first.
        for (int i = 1; i < nc; ++i)
        {
            const int value = candidates[i];
            int j = i - 1;
            while (j >= 0 &&
                   (remaining_anion_[candidates[j]] > remaining_anion_[value] ||
                    (remaining_anion_[candidates[j]] == remaining_anion_[value] &&
                     candidates[j] > value)))
            {
                candidates[j + 1] = candidates[j];
                --j;
            }
            candidates[j + 1] = value;
        }

        for (int i = 0; i < nc; ++i)
        {
            const int a = candidates[i];
            assign_site(site, a);

            if (search())
                return true;

            unassign_site(site, a);
        }

        return false;
    }
};


//=============================================================================
// EXACT FINITE-FIELD PRUNING FOR THE CATION-CENTERED MIRROR PROBLEM
//
// Let B = A^T be the 32x32 incidence matrix from ANION sites to CATION centers,
// and m the 32 anion charge magnitudes.  At D=0, whenever every cation center
// has an exact equation (or a vacancy center is globally forced to sum to 0),
//
//                         B*m = 6*q
//
// for some cation-charge vector q.  Therefore every valid solution satisfies
//
//                         B*m = 0 (mod 2)
//                         B*m = 0 (mod 3).
//
// Gaussian elimination is performed offline on B in reverse SITE_ORDER.
// rank(B mod 2) = 16, nullity = 16, kernel size = 65536.
// rank(B mod 3) = 21, nullity = 11, kernel size = 177147.
// Exhaustive kernel enumeration gives 13 residue histograms mod 2
// and 39 residue histograms mod 3.  These are NECESSARY conditions
// only; acceptance is still decided by the original exact Hall/CSP solver.
//
// Each MOD_ROW has: {prime, pivot_depth, 32 coefficients in SITE_ORDER}.
// The pivot coefficient is normalized to 1 and all later coefficients are 0,
// so the row can safely reject a candidate as soon as that pivot is assigned.
//=============================================================================

static const int MOD_ROWS[][34] = {
    {2,31,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,0,0,0,1,0,1,0,0,0,1},
    {2,30,0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,1,0},
    {2,29,0,0,0,0,0,0,0,0,0,0,1,0,1,0,0,1,0,0,0,0,1,0,0,0,0,0,0,1,0,1,0,0},
    {2,28,0,0,0,0,0,0,1,0,1,0,0,0,0,1,0,0,0,1,0,0,0,0,0,0,0,0,1,0,1,0,0,0},
    {2,27,0,0,0,0,0,0,1,1,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0,1,0,1,1,1,0,0,0,0},
    {2,25,0,0,0,1,1,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,1,0,0,0,1,1,0,0,0,0,0,0},
    {2,24,0,0,0,1,1,0,1,1,0,0,0,1,0,1,1,1,0,0,0,0,1,1,0,1,1,0,0,0,0,0,0,0},
    {2,23,0,0,1,1,0,0,1,1,0,1,0,1,0,1,1,1,0,0,1,0,1,1,1,1,0,0,0,0,0,0,0,0},
    {2,21,0,0,0,1,0,1,0,0,0,0,0,0,0,0,0,1,1,0,0,0,1,1,0,0,0,0,0,0,0,0,0,0},
    {2,20,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0},
    {2,18,0,0,0,0,1,1,1,1,0,0,1,1,1,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,15,1,0,0,1,0,0,0,1,0,0,1,0,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,14,0,0,1,1,1,1,1,0,0,0,0,1,0,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,12,0,0,1,0,1,0,1,1,1,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,9,1,0,1,0,0,0,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {2,5,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,31,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,0,0,0,1,0,1,0,0,0,1},
    {3,30,0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,1,0},
    {3,29,0,0,0,0,0,0,0,0,0,0,1,0,1,0,0,1,0,0,0,0,1,0,0,0,0,0,0,1,0,1,0,0},
    {3,28,0,0,0,0,0,0,1,0,1,0,0,0,0,1,0,0,0,1,0,0,0,0,0,0,0,0,1,0,1,0,0,0},
    {3,27,0,0,0,0,0,0,2,2,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0,2,0,1,2,1,0,0,0,0},
    {3,26,0,0,0,0,0,0,2,2,0,0,1,1,0,2,2,2,0,0,0,0,0,2,0,2,0,1,1,0,0,0,0,0},
    {3,25,0,0,0,1,1,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,1,0,0,0,1,1,0,0,0,0,0,0},
    {3,24,0,0,1,1,0,0,0,1,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,1,0,0,0,0,0,0,0},
    {3,23,0,0,2,2,0,0,2,2,0,1,0,0,2,1,0,0,2,0,0,0,2,1,0,1,0,0,0,0,0,0,0,0},
    {3,22,0,0,2,1,1,0,2,1,0,2,0,0,2,1,0,0,1,0,1,0,2,1,1,0,0,0,0,0,0,0,0,0},
    {3,21,0,0,0,1,0,1,0,0,0,0,0,0,0,0,0,1,1,0,0,0,1,1,0,0,0,0,0,0,0,0,0,0},
    {3,20,0,0,0,0,0,0,1,1,0,0,2,2,0,0,0,0,2,2,0,1,1,0,0,0,0,0,0,0,0,0,0,0},
    {3,19,0,0,2,0,1,0,2,0,2,0,0,1,1,0,0,0,0,2,0,1,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,18,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,17,0,0,0,1,2,0,0,1,0,2,1,1,2,0,1,1,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,15,1,0,0,0,0,1,0,0,1,0,0,0,1,1,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,14,0,0,0,1,0,2,0,1,2,0,1,0,2,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,13,2,2,0,1,0,2,2,1,2,0,1,2,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,12,1,0,0,0,1,0,0,0,0,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,9,1,0,1,0,0,0,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
    {3,5,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
};

static const bool MOD2_COUNTS[33] = {true, false, false, false, false, false, true, false, true, false, true, false, true, false, true, false, true, false, true, false, true, false, true, false, true, false, true, false, false, false, false, false, true};

static const bool MOD3_COUNTS[33][33] = {
    {true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, true, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, true, false, false, false, false, false, false, true, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, true, false, false, false, true, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, true, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, true, false, true, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, true, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, true, false, false, false, false, true, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {true, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false},
    {true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false}
};

class FastCationCenteredSolver
{
public:
    FastCationCenteredSolver(const int anion_count[ANION_MAG_CLASSES],
                             const int cation_count[CATION_CHARGE_CLASSES],
                             int delta,
                             bool cation_vacancy_must_be_zero)
        : delta_(delta),
          cation_vacancy_must_be_zero_(cation_vacancy_must_be_zero),
          assigned_sites_(0)
    {
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
            remaining_anion_[a] = anion_count[a];

        for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
            cation_capacity_[q] = cation_count[q];

        // Fixed capacities and original-to-compact mask mapping for Hall.
        int compact_index[8] = {};
        int active_count = 0;
        for (int z = 0; z < 8; ++z)
            if (cation_capacity_[z] > 0) compact_index[z] = 1 << active_count++;
        hall_subsets_ = 1 << active_count;
        for (int mask = 0; mask < (1 << 8); ++mask) {
            int compressed = 0, capacity = 0;
            for (int z = 0; z < 8; ++z) if (mask & (1 << z)) {
                compressed |= compact_index[z];
                capacity += cation_capacity_[z];
            }
            compact_mask_[mask] = static_cast<unsigned char>(compressed);
            hall_capacity_[compressed] = static_cast<unsigned char>(capacity);
        }

        for (int s = 0; s < CF_SITES; ++s)
            anion_site_magnitude_[s] = -1;

        for (int c = 0; c < N_OCT; ++c)
        {
            center_sum_[c] = 0;
            center_unassigned_[c] = OCT_SIZE;
        }
    }

    bool solve()
    {
        // With negative delta, abs(error) <= delta can never accept an occupied
        // center. Preserve the same convention as the baseline solver.
        if (delta_ < 0)
            return cation_capacity_[0] == CF_SITES;

        // The finite-field equations are valid only at D=0 when every cation
        // center has an exact equation.  A cation-vacancy center may be included
        // only when the baseline global identity proves that its neighbour sum
        // is necessarily zero.
        use_modular_ = delta_ == 0 &&
            (cation_capacity_[0] == 0 || cation_vacancy_must_be_zero_);

        if (use_modular_)
        {
            int r2 = 0;
            int r31 = 0;
            int r32 = 0;
            for (int a = 0; a < ANION_MAG_CLASSES; ++a)
            {
                if ((a % 2) == 1)
                    r2 += remaining_anion_[a];
                if ((a % 3) == 1)
                    r31 += remaining_anion_[a];
                if ((a % 3) == 2)
                    r32 += remaining_anion_[a];
            }

            if (!MOD2_COUNTS[r2] || !MOD3_COUNTS[r31][r32])
                return false;
        }

        // The dual (anion-site) CF32 hypergraph is site-transitive.  Therefore
        // any valid solution can be moved by an automorphism so that one chosen
        // occurrence of a charge magnitude sits at SITE_ORDER[0].  Pick a rare
        // magnitude to reduce branching.  This is safe for D=0 and D>0.
        int anchor = -1;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            if (remaining_anion_[a] > 0 &&
                (anchor < 0 || remaining_anion_[a] < remaining_anion_[anchor]))
            {
                anchor = a;
            }
        }

        if (anchor < 0)
            return false;

        assign_site(SITE_ORDER[0], anchor);
        return search();
    }

private:
    int hall_subsets_ = 0;
    unsigned char compact_mask_[1 << 8] = {};
    unsigned char hall_capacity_[1 << 8] = {};
    bool use_modular_ = false;
    int delta_;
    bool cation_vacancy_must_be_zero_;
    int assigned_sites_;

    int remaining_anion_[ANION_MAG_CLASSES];
    int cation_capacity_[CATION_CHARGE_CLASSES];

    signed char anion_site_magnitude_[CF_SITES];
    int center_sum_[N_OCT];
    unsigned char center_unassigned_[N_OCT];

    // reachable[k]: bit s is 1 iff exactly k still-unassigned anion sites can
    // be filled from the remaining global stoichiometry with magnitude sum s.
    // At most 6*3=18, so uint64_t is ample.
    void build_reachable_sums(uint64_t reachable[OCT_SIZE + 1]) const
    {
        for (int k = 0; k <= OCT_SIZE; ++k)
            reachable[k] = 0;
        reachable[0] = uint64_t(1);

        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        {
            const int copies = (remaining_anion_[a] < OCT_SIZE)
                             ? remaining_anion_[a]
                             : OCT_SIZE;

            for (int copy = 0; copy < copies; ++copy)
            {
                for (int k = OCT_SIZE - 1; k >= 0; --k)
                {
                    if (reachable[k] != 0)
                        reachable[k + 1] |= (reachable[k] << a);
                }
            }
        }
    }

    bool interval_reachable(uint64_t sums, int low, int high) const
    {
        if (low < 0) low = 0;
        if (high > 18) high = 18;
        if (low > high) return false;
        // Both shift counts are in [0,43], never 64.
        const uint64_t mask = (uint64_t(1) << (high + 1)) -
                              (uint64_t(1) << low);
        return (sums & mask) != 0;
    }

    unsigned int cation_domain_for_center(
        int center,
        const uint64_t reachable[OCT_SIZE + 1]) const
    {
        unsigned int domain = 0;

        const int missing = static_cast<int>(center_unassigned_[center]);
        const uint64_t possible_add = reachable[missing];

        // A cation vacancy has no local equation.  In the exact charge-balanced
        // D=0 case, a zero total remainder proves that every cation-vacancy-
        // centered octahedron must have anion-magnitude sum zero.
        if (cation_capacity_[0] > 0)
        {
            if (!cation_vacancy_must_be_zero_ ||
                (center_sum_[center] == 0 &&
                 (possible_add & uint64_t(1)) != 0))
            {
                domain |= 1u;
            }
        }

        for (int q = 1; q < CATION_CHARGE_CLASSES; ++q)
        {
            if (cation_capacity_[q] <= 0)
                continue;

            const int target = 6 * q;
            const int low_add  = target - delta_ - center_sum_[center];
            const int high_add = target + delta_ - center_sum_[center];

            if (interval_reachable(possible_add, low_add, high_add))
                domain |= (1u << q);
        }

        return domain;
    }

    // Exact capacitated Hall condition for assigning 32 cation centers to
    // charge classes 0..7.  Only classes present in the stoichiometry are
    // included in subset enumeration, avoiding unnecessary 255-subset scans
    // when the cation side has few components (e.g. the important 1+3 case).
    bool cation_capacity_feasible(unsigned int domains[N_OCT]) const
    {
        uint64_t reachable[OCT_SIZE + 1];
        build_reachable_sums(reachable);
        int forced[1 << 8];
        std::fill_n(forced, hall_subsets_, 0);
        for (int i = 0; i < N_OCT; ++i) {
            domains[i] = cation_domain_for_center(i, reachable);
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

    int choose_next_site(const unsigned int domains[N_OCT]) const
    {
        (void)domains;
        if (assigned_sites_ < 0 || assigned_sites_ >= CF_SITES)
            return -1;
        return SITE_ORDER[assigned_sites_];
    }

    void assign_site(int anion_site, int magnitude)
    {
        anion_site_magnitude_[anion_site] = static_cast<signed char>(magnitude);
        --remaining_anion_[magnitude];
        ++assigned_sites_;

        // OCTAHEDRA[anion_site] are exactly the six cation centers adjacent to
        // this anion site in the bipartite graph.
        for (int k = 0; k < OCT_SIZE; ++k)
        {
            const int c = OCTAHEDRA[anion_site][k];
            center_sum_[c] += magnitude;
            --center_unassigned_[c];
        }
    }

    void unassign_site(int anion_site, int magnitude)
    {
        for (int k = 0; k < OCT_SIZE; ++k)
        {
            const int c = OCTAHEDRA[anion_site][k];
            center_sum_[c] -= magnitude;
            ++center_unassigned_[c];
        }

        --assigned_sites_;
        ++remaining_anion_[magnitude];
        anion_site_magnitude_[anion_site] = -1;
    }

    bool search()
    {
        unsigned int domains[N_OCT];
        if (!cation_capacity_feasible(domains))
            return false;

        if (assigned_sites_ == CF_SITES)
            return true;

        const int site = choose_next_site(domains);
        if (site < 0)
            return false;

        // Try scarcer anion-magnitude classes first, mirroring the original
        // cation assignment heuristic.
        int candidates[ANION_MAG_CLASSES];
        int candidate_count = 0;
        for (int a = 0; a < ANION_MAG_CLASSES; ++a)
            if (remaining_anion_[a] > 0)
                candidates[candidate_count++] = a;

        for (int i = 1; i < candidate_count; ++i)
        {
            const int value = candidates[i];
            int j = i - 1;
            while (j >= 0 &&
                   (remaining_anion_[candidates[j]] > remaining_anion_[value] ||
                    (remaining_anion_[candidates[j]] == remaining_anion_[value] &&
                     candidates[j] > value)))
            {
                candidates[j + 1] = candidates[j];
                --j;
            }
            candidates[j + 1] = value;
        }

        // Exact prefix congruences for B=A^T.  Every tested row is a linear
        // combination of the exact cation-centered equations modulo 2 or 3.
        // Therefore rejecting a residue-incompatible candidate cannot remove
        // any true solution.
        unsigned int allowed = 0x0Fu; // anion magnitudes 0..3
        if (use_modular_)
        {
            for (const auto& row : MOD_ROWS)
            {
                if (row[1] != assigned_sites_)
                    continue;

                int sum = 0;
                for (int j = 0; j < assigned_sites_; ++j)
                {
                    sum += row[j + 2] *
                           anion_site_magnitude_[SITE_ORDER[j]];
                }

                for (int a = 0; a < ANION_MAG_CLASSES; ++a)
                {
                    if ((sum + a) % row[0] != 0)
                        allowed &= ~(1u << a);
                }
            }
        }

        for (int i = 0; i < candidate_count; ++i)
        {
            const int a = candidates[i];
            if ((allowed & (1u << a)) == 0)
                continue;

            assign_site(site, a);

            if (search())
                return true;

            unassign_site(site, a);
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

// Exact minimum number of distinct ANION sites covered by v cation-centered
// vacancy octahedra for v<=4.  Build the transposed neighborhood masks directly
// from OCTAHEDRA so this pruning is geometrically exact for the mirror solver.
static int minimum_zero_anion_sites_for_cation_vacancies(int v)
{
    if (v <= 0) return 0;
    if (v > 4) return 6;

    static const array<int, 5> cache = []() {
        array<int, 5> result{};
        result[0] = 0;

        uint32_t center_mask[N_OCT] = {};
        for (int a = 0; a < N_OCT; ++a)
        {
            for (int k = 0; k < OCT_SIZE; ++k)
            {
                const int c = OCTAHEDRA[a][k];
                center_mask[c] |= (uint32_t(1) << a);
            }
        }

        // Every cation center has exactly six neighboring anion sites.
        result[1] = 6;

        int best2 = CF_SITES + 1;
        for (int a = 0; a < N_OCT; ++a)
        for (int b = a + 1; b < N_OCT; ++b)
            best2 = min(best2, popcount32(center_mask[a] | center_mask[b]));
        result[2] = best2;

        int best3 = CF_SITES + 1;
        for (int a = 0; a < N_OCT; ++a)
        for (int b = a + 1; b < N_OCT; ++b)
        for (int c = b + 1; c < N_OCT; ++c)
            best3 = min(best3, popcount32(center_mask[a] | center_mask[b] |
                                         center_mask[c]));
        result[3] = best3;

        int best4 = CF_SITES + 1;
        for (int a = 0; a < N_OCT; ++a)
        for (int b = a + 1; b < N_OCT; ++b)
        for (int c = b + 1; c < N_OCT; ++c)
        for (int d = c + 1; d < N_OCT; ++d)
            best4 = min(best4, popcount32(center_mask[a] | center_mask[b] |
                                         center_mask[c] | center_mask[d]));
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

// Specialized exact solver for a uniform occupied CENTER sublattice at D=0.
// The rank-22 / 10-free-variable CF32 reduction depends only on the common
// six-neighbour target sum, so it is valid for either orientation of the same
// bipartite graph.  For the mirror case, neighbor_count holds ANION magnitudes
// (0..3; classes 4..7 simply have zero multiplicity).
static bool uniform_exact_fast_path(const int neighbor_count[8], int center_charge)
{
    const int balance = 6 * center_charge;
    const int k = balance / 3; // complementary-pair sum = 2*center_charge

    unsigned int domain_mask = 0;
    for (int q = 0; q < 8; ++q)
        if (neighbor_count[q] > 0)
            domain_mask |= (1u << q);

    for (int q = 0; q < 8; ++q)
    {
        if (neighbor_count[q] == 0) continue;
        const int other = k - q;
        if (other < 0 || other > 7 || neighbor_count[other] == 0)
            return false;
        if (q == other)
        {
            if (neighbor_count[q] & 1) return false;
        }
        else if (neighbor_count[q] != neighbor_count[other])
        {
            return false;
        }
    }

    const int cache_id = (k << 8) | static_cast<int>(domain_mask);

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
            const auto inserted = feasible_cache.emplace(
                cache_id, static_pointer_cast<const FeasibleSet>(generated));
            cached_set = inserted.first->second;
        }
    }

    return cached_set->find(histogram_key_from_counts(neighbor_count)) !=
           cached_set->end();
}

// Complete strict-neutral cation-centered catalogue. Each 48-bit key packs
// 4 anion counts followed by 4 cation counts (6 bits per count, 0..32).
// Any occupied cation charge >3 is impossible at D=0: six anions <=18.
// Generated by CRT/GF(2) elimination; independent regeneration and exhaustive
// histogram comparison: tests/test_hnf53_optimization.cpp.
static constexpr uint64_t STRICT_CATALOG_C[] = {
    0x000020000020ULL, 0x000608200018ULL, 0x00078200A28CULL, 0x00078204924DULL,
    0x0007820C71CFULL, 0x000782106190ULL, 0x000782184112ULL, 0x000782280016ULL,
    0x000800000800ULL, 0x000800004604ULL, 0x000800006506ULL, 0x000800008408ULL,
    0x00080000A30AULL, 0x00080000C20CULL, 0x000800010010ULL, 0x00250A200018ULL,
    0x00278000C28AULL, 0x00278008830AULL, 0x00278010438AULL, 0x00278018040AULL,
    0x003605280016ULL, 0x00470010820CULL, 0x00470018618EULL, 0x004700204110ULL,
    0x004700300014ULL, 0x006488280016ULL, 0x006506010010ULL, 0x006602204110ULL,
    0x006602300014ULL, 0x008504300014ULL, 0x008600184388ULL, 0x008600200408ULL,
    0x00A5801C71CBULL, 0x00A58020618CULL, 0x00A58028410EULL, 0x00A580380012ULL,
    0x00B501380012ULL, 0x00C48228410EULL, 0x00C482380012ULL, 0x00F401280406ULL,
    0x01040010C304ULL, 0x01040014B2C5ULL, 0x01040018A286ULL, 0x0104001C9247ULL,
    0x010400208208ULL, 0x0104002471C9ULL, 0x01040028618AULL, 0x01040030410CULL,
    0x010400400010ULL, 0x012302400010ULL, 0x0162802C71C7ULL, 0x016280306188ULL,
    0x01628038410AULL, 0x01628048000EULL, 0x01720148000EULL, 0x01820020E106ULL,
    0x018200210008ULL, 0x01C100308204ULL, 0x01C100386186ULL, 0x01C100404108ULL,
    0x01C10050000CULL, 0x01E00250000CULL, 0x01E08028A300ULL, 0x01E08028C202ULL,
    0x01E08028E104ULL, 0x01E080290006ULL, 0x020000020000ULL, 0x020000118100ULL,
    0x020000194180ULL, 0x020000210200ULL, 0x02000028C280ULL, 0x020000308300ULL,
    0x020000400400ULL, 0x0403D018001AULL, 0x0485C0380012ULL, 0x04B443380012ULL,
    0x04C3C4380012ULL, 0x04F3C118A286ULL, 0x04F3C11C9247ULL, 0x04F3C12471C9ULL,
    0x04F3C128618AULL, 0x04F3C130410CULL, 0x04F3C1400010ULL, 0x0503C019000AULL,
    0x0542C048000EULL, 0x080780300014ULL, 0x086486300014ULL, 0x08C480400010ULL,
    0x09230038410AULL, 0x09230048000EULL, 0x098180404108ULL, 0x09818050000CULL,
    0x09E00030A280ULL, 0x09E000349241ULL, 0x09E0003C71C3ULL, 0x09E000406184ULL,
    0x09E000484106ULL, 0x09E00058000AULL, 0x0D12C148000EULL, 0x10C304400010ULL,
    0x10F30148000EULL, 0x11420050000CULL, 0x1580C058000AULL, 0x19218250000CULL,
    0x194180400400ULL, 0x21218058000AULL, 0x218000600008ULL, 0x294080600008ULL,
    0x40F001680006ULL, 0x800000800000ULL,
};

static bool strict_neutral_catalog_c(const int* c, const int* a)
{
    for (int q = 4; q < CATION_CHARGE_CLASSES; ++q)
        if (c[q]) return false;
    uint64_t key = 0;
    for (int i = 0; i < 4; ++i) {
        key |= uint64_t(a[i]) << (6 * i);
        key |= uint64_t(c[i]) << (6 * (i + 4));
    }
    return std::binary_search(std::begin(STRICT_CATALOG_C),
                              std::end(STRICT_CATALOG_C), key);
}

bool solve_HNF_53_c(const Stoichiometry& composition, RunContext& context)
{
    const int* cation_count = composition.cation.data();
    const int* anion_count = composition.anion.data();
    const int delta = context.delta;
    int total_c = 0;
    for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        total_c += cation_count[q];

    int total_a = 0;
    for (int a = 0; a < ANION_MAG_CLASSES; ++a)
        total_a += anion_count[a];

    if (total_c != CF_SITES || total_a != CF_SITES)
        return false;

    int cation_charge_sum = 0;
    for (int q = 0; q < CATION_CHARGE_CLASSES; ++q)
        cation_charge_sum += q * cation_count[q];

    int anion_abs_charge_sum = 0;
    for (int a = 1; a < ANION_MAG_CLASSES; ++a)
        anion_abs_charge_sum += a * anion_count[a];

    // Global neutrality + D=0 implies zero neighbour sum at vacant centers.
    // Thus M^T a = 6c everywhere; the exact catalogue covers every such case.
    if (delta == 0 && cation_charge_sum == anion_abs_charge_sum) {
        if (cation_count[0] == CF_SITES)
            context.path_all_center_vacancy.fetch_add(1, memory_order_relaxed);
        else if (std::any_of(cation_count + 1, cation_count + 8,
                             [](int n) { return n == CF_SITES; }))
            context.path_uniform_d0.fetch_add(1, memory_order_relaxed);
        else
            context.path_general_mixed.fetch_add(1, memory_order_relaxed);
        return strict_neutral_catalog_c(cation_count, anion_count);
    }

    // Uniform occupied cation centers at D=0: exact 10-variable CF32 fast path.
    if (delta == 0 && cation_count[0] == 0)
    {
        for (int q = 1; q < CATION_CHARGE_CLASSES; ++q)
        {
            if (cation_count[q] == CF_SITES)
            {
                context.path_uniform_d0.fetch_add(1, memory_order_relaxed);
                int neighbor_count[8] = {0};
                for (int a = 0; a < ANION_MAG_CLASSES; ++a)
                    neighbor_count[a] = anion_count[a];
                return uniform_exact_fast_path(neighbor_count, q);
            }
        }
    }

    // Uniform occupied cation centers at D>0: use the low-overhead mirror
    // tolerance DFS instead of the general 8-class Hall-capacity solver.
    if (delta > 0 && cation_count[0] == 0)
    {
        for (int q = 1; q < CATION_CHARGE_CLASSES; ++q)
        {
            if (cation_count[q] == CF_SITES)
            {
                context.path_uniform_dpos.fetch_add(1, memory_order_relaxed);
                FastUniformCationToleranceSolver solver(anion_count, q, delta);
                return solver.solve();
            }
        }
    }

    // All cation centers vacant: no cation-centered local equation exists.
    if (cation_count[0] == CF_SITES)
    {
        context.path_all_center_vacancy.fetch_add(1, memory_order_relaxed);
        return true;
    }

    // D>0 with exactly one occupied cation charge class plus vacancies.
    // Hall matching reduces to a single occupied-capacity support test.
    if (delta > 0 && cation_count[0] > 0)
    {
        int occupied_classes = 0;
        int occupied_charge = 0;
        int occupied_count = 0;

        for (int q = 1; q < CATION_CHARGE_CLASSES; ++q)
        {
            if (cation_count[q] > 0)
            {
                ++occupied_classes;
                occupied_charge = q;
                occupied_count = cation_count[q];
            }
        }

        if (occupied_classes == 1)
        {
            context.path_single_center_vacancy.fetch_add(1, memory_order_relaxed);
            FastSingleCationVacancySolver solver(
                anion_count, occupied_charge, occupied_count, delta);
            return solver.solve();
        }
    }

    bool cation_vacancy_must_be_zero = false;

    // Exact D=0 global identity.  Sum of all 32 cation-centered neighbour
    // magnitude sums = 6 * total anion magnitude.  Occupied cation centers
    // contribute their exact targets 6*q; the remainder belongs to cation-
    // vacancy-centered octahedra.
    if (delta == 0)
    {
        const long long vacancy_sum_required =
            6LL * static_cast<long long>(anion_abs_charge_sum - cation_charge_sum);
        const int vacancy_count = cation_count[0];

        if (vacancy_count == 0)
        {
            if (vacancy_sum_required != 0)
                return false;
        }
        else
        {
            int min_a = 4;
            int max_a = -1;
            for (int a = 0; a < ANION_MAG_CLASSES; ++a)
            {
                if (anion_count[a] > 0)
                {
                    min_a = min(min_a, a);
                    max_a = max(max_a, a);
                }
            }

            const long long min_possible =
                6LL * vacancy_count * static_cast<long long>(min_a);
            const long long max_possible =
                6LL * vacancy_count * static_cast<long long>(max_a);

            if (vacancy_sum_required < min_possible ||
                vacancy_sum_required > max_possible)
                return false;

            if (vacancy_sum_required == 0)
            {
                cation_vacancy_must_be_zero = true;

                const int required_zero_sites =
                    minimum_zero_anion_sites_for_cation_vacancies(vacancy_count);
                if (anion_count[0] < required_zero_sites)
                    return false;
            }
        }
    }

    // No cation vacancies: every center carries a local equation.  The sum of
    // the 32 local errors is 6*(anion magnitude total - cation charge total),
    // hence its absolute value cannot exceed 32*delta.
    if (cation_count[0] == 0 && delta >= 0)
    {
        const long long global_error =
            6LL * (static_cast<long long>(anion_abs_charge_sum) -
                   static_cast<long long>(cation_charge_sum));
        const long long max_error = 32LL * static_cast<long long>(delta);

        if (global_error < -max_error || global_error > max_error)
            return false;
    }

    context.path_general_mixed.fetch_add(1, memory_order_relaxed);

    bool cached_result = false;
    if (context.lookup(composition, cached_result))
        return cached_result;

    FastCationCenteredSolver solver(
        anion_count, cation_count, delta, cation_vacancy_must_be_zero);
    const bool result = solver.solve();
    context.solver_calls.fetch_add(1, memory_order_relaxed);

    context.store(composition, result);
    return result;
}

} // namespace
const SolverDescriptor HNF_53_c{53, CF_SITES, {{{2,2,2},{0,4,0},{0,0,4}}}, solve_HNF_53_c, BalanceCenter::Cation};
