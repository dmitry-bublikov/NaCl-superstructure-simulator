#pragma once

// CF32 translation-periodicity filter (C++17).
// Labels must represent actual component identities, including vacancies.
// A cation/anion pair of arrays must describe one complete configuration,
// NOT a sorted list of charges or a histogram.
#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace hnf_filter {

using Site = std::array<int, 3>; // integer primitive-FCC coordinates
using Hnf = std::array<Site, 3>; // row Hermite normal form

// All means all covered classes inside the CF32 geometric catalogue.
enum class Mode { All, Assigned, Manual, Exact };

struct ClassInfo {
    int id;
    int n;
    Hnf hnf;
};

// IDs 1..53 match Parent_cells_CF32.cpp, B=2, Nmax=32.
// IDs 54 (N=16) and 55 (N=8) are extra minimal periods outside the
// geometric catalogue, found in the complete quotient-subgroup audit.
// Covered/excluded lists include these diagnostic IDs; assigned lists do not.
// They are rejected in EVERY mode. owner(54) and owner(55) return 0.
const ClassInfo& class_info(int id);
const std::vector<int>& parents(); // N descending, then ID ascending
const std::vector<int>& covered_classes(int parent);
const std::vector<int>& assigned_classes(int parent);
const std::vector<int>& excluded_classes(int parent);
int owner(int minimum_hnf);

// Canonical quotient representatives: 0<=x<h00, 0<=y<h11,
// 0<=z<h22; z varies fastest. Same integer translation origin on each
// sublattice; the fixed physical anion offset is not part of Site.
std::vector<Site> canonical_sites(int parent);

class Filter {
public:
    // Empty order vectors select canonical_sites(parent). Otherwise each
    // vector is the actual solver's site ordering, one representative per
    // coset, expressed in the catalogue parent orientation.
    // Manual exclusions may include only classes covered by this parent.
    explicit Filter(int parent, Mode mode = Mode::Assigned,
                    const std::vector<int>& manual_exclusions = {},
                    const std::vector<Site>& cation_order = {},
                    const std::vector<Site>& anion_order = {});

    int parent() const noexcept { return parent_; }
    int size() const noexcept { return n_; }
    const std::vector<int>& exclusions() const noexcept { return excluded_; }

    // Exact class of the FULL translation stabilizer, not just any
    // periodic translation. Throws on an invalid array size.
    int minimum_hnf(const int* cation, const int* anion, std::size_t n) const;
    bool accepts(const int* cation, const int* anion, std::size_t n) const;

    int minimum_hnf(const std::vector<int>& c, const std::vector<int>& a) const;
    bool accepts(const std::vector<int>& c, const std::vector<int>& a) const;

    template<std::size_t N>
    int minimum_hnf(const std::array<int,N>& c, const std::array<int,N>& a) const {
        return minimum_hnf(c.data(), a.data(), N);
    }
    template<std::size_t N>
    bool accepts(const std::array<int,N>& c, const std::array<int,N>& a) const {
        return accepts(c.data(), a.data(), N);
    }

private:
    using Mask = std::uint32_t;
    using Perm = std::array<unsigned char, 32>;
    int parent_, n_;
    std::vector<int> excluded_;
    std::array<bool, 56> reject_{};
    std::vector<Perm> cation_perm_, anion_perm_;
    std::unordered_map<Mask, int> mask_to_class_;
    void check(const int* c, const int* a, std::size_t n) const;
    int classify(const int* c, const int* a) const;
};

} // namespace hnf_filter
