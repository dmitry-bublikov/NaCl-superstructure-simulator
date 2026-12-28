# Software architecture — CF32

[Русская версия](ARCHITECTURE_RU.md) · [Technical index](README.md) · [Algorithms](ALGORITHMS.md) · [Parent reference](HNF/README.md) · [User guide](../../README.md)

This document describes the distributed **Find-local-balance-v2** sources, not the earlier fixed-cell CF32/CF108 executables. The two C++17 programs have separate entry points and builds, and share the translation-periodicity classifier. The repository covers the geometric CF32 catalogue (53 classes, 25 maximal parents). CF108, stoichiometry generation, symmetry-inequivalence reduction, cell export and relaxation are outside this package.

## 1. Data flow and contracts

```mermaid
flowchart TD
  A[Stoichiometry records] --> B[Find-local-balance: parse and select parent]
  B --> C[Specialized charge-histogram existence solver]
  C --> D{Local balance exists?}
  D -->|No| R[Reject record]
  D -->|Yes| E[Allowed minimum-period existence check]
  E -->|No| R
  E -->|Yes| F[Accepted original records]
  F --> G[Gen-structures: parse settings and components]
  G --> H[Exact labelled enumeration]
  H --> I[Classify full translation stabilizer]
  I --> J[Retain allowed minimum classes]
  J --> K[Per-composition configuration files]
  K --> L[External crystallographic processing]
```

The filter answers an **existential** question; the generator enumerates **all labelled assignments** satisfying the selected local criterion and HNF restriction. A charge histogram is sufficient for the chemical existence test, but not for the minimum period of isovalent components. The program therefore preserves component labels when periodicity matters. The downstream files do not contain Cartesian coordinates, primitive bases, or symmetry-inequivalent representatives. Translational class assignment is not the same as point-group or space-group deduplication.

## 2. Source modules and interfaces

Paths in the table are relative to `src/`. The pair of specialized files for every parent is indexed in [HNF/README.md](HNF/README.md).

| Source | Responsibility / principal interface |
| --- | --- |
| [`HNF_filter.h`](../HNF_filter.h) | `ClassInfo`, `Mode`, `Site`, `Hnf`, `Filter`; public catalogue and full-stabilizer classification API. |
| [`HNF_filter.cpp`](../HNF_filter.cpp) | Embedded row-HNF catalogue, cubic transformations, quotient reduction, subgroup registry, coverage/ownership lists, translation permutations and `minimum_hnf`/`accepts`. |
| [`Find-local-balance/main.cpp`](../Find-local-balance/main.cpp) | CLI, parent/direction dispatch through `SolverDescriptor`, validation of selected input/settings, output names and batch `--cell all`. |
| [`Find-local-balance/HNF.h`](../Find-local-balance/HNF.h) | Charge-histogram `Stoichiometry`, `BalanceCenter`, `RunContext`, solver function type, 50 descriptors and `run_calculation`. |
| [`Find-local-balance/HNF_common.cpp`](../Find-local-balance/HNF_common.cpp) | Streaming parser/worker engine, per-run sharded cache, original component multiplicities, `exclusion_possible`, `strict_period_filter`, `WitnessTopology`, `allowed_witness`, counters and output. |
| `Find-local-balance/HNF/HNF_<id>_a.cpp`, `HNF_<id>_c.cpp` | 25 pairs of specialized Boolean local-balance solvers, independent by parent and direction. |
| [`Find-local-balance/HNF/HNF_53_a_strict_catalog.h`](../Find-local-balance/HNF/HNF_53_a_strict_catalog.h) | Immutable strict-neutral charge-histogram keys for anion-centred HNF 53. |
| [`Find-local-balance/HNF/HNF_53_period_catalog.h`](../Find-local-balance/HNF/HNF_53_period_catalog.h), [`HNF_49_period_catalog.h`](../Find-local-balance/HNF/HNF_49_period_catalog.h) | Immutable maps from histogram keys to possible minimum-class masks; consumed by the common screening engine. |
| [`Gen-structures/main.cpp`](../Gen-structures/main.cpp) | Input filename decoding, options, selection of records, output encoding, per-composition file management and statistics. |
| [`Gen-structures/Stoichiometry.h`](../Gen-structures/Stoichiometry.h), [`Stoichiometry.cpp`](../Gen-structures/Stoichiometry.cpp) | `Component`, labelled `Stoichiometry`, `parse_stoichiometry`; multiplicity, sign, label and neutrality checks. |
| [`Gen-structures/HNF_geometry.h`](../Gen-structures/HNF_geometry.h), [`HNF_geometry.cpp`](../Gen-structures/HNF_geometry.cpp) | `Geometry`: canonical quotient sites and weighted incidence matrices for both directions; legacy HNF 53 ordering map. |
| [`Gen-structures/Structure_generator.h`](../Gen-structures/Structure_generator.h), [`Structure_generator.cpp`](../Gen-structures/Structure_generator.cpp) | `enumerate`, `Statistics`, `Emit`; exact integer linear path, DFS/Hall path, label-preserving classification and parallel jobs. |
| [`build_find_local_balance.rsp`](../build_find_local_balance.rsp), [`build_gen_structures.rsp`](../build_gen_structures.rsp) | Independent MSVC C++17 response files. The shared filter is compiled into both executables. |

## 3. Shared geometry and minimum periods

`ClassInfo` holds the catalogue label, index N and a representative row HNF. `canonical_sites` supplies the same canonical translation origin and quotient order on both sublattices; the physical anion offset is separate. `Filter` can also receive explicitly specified solver site orders. Construction creates the permutation for each translation and a lookup from the **entire** stabilizer mask to the minimum HNF class. The registry audits all subgroups by independent subgroup generation. Unknown masks or inconsistent classes are errors, not guessed classifications.

The fixed catalogue contains 53 admissible geometric classes plus two diagnostic entries 54/55 solely to recognize periods outside CF32. Neither is assigned to a parent as an admissible result. `assigned_classes`, `covered_classes`, `excluded_classes` have different meanings; coverage can contain diagnostics, whereas ownership only covers 1–53. Every `Filter` rejects the diagnostics. In `exact` only the chosen maximal parent is accepted; `all` accepts covered geometric classes; `assigned` accepts the disjoint ownership set; manual exclusions replace that ownership restriction. See [Algorithms §3](ALGORITHMS.md#3-translation-stabilizer-and-hnf-modes).

The generator counts all chemically balanced labelled configurations before HNF filtering (`balanced`, `by_hnf`), then counts and emits the accepted ones (`retained`, `kept_hnf`). The diagnostic IDs can appear in rejected-count statistics, never as retained configurations.

## 4. Screening execution

`main.cpp` selects one descriptor (or sequentially runs all maximal parents of the requested N). Each descriptor fixes the cell, N, direction, representative HNF and solver. `RunContext` is new for each calculation; result cache keys contain the two charge histograms and D, with parent and direction implicit in the context. The common cache has 64 mutex-protected shards and a nominal cap of 250,000 entries. At saturation new insertions are skipped; the calculation remains exact. Individual specialists may maintain additional tables/caches. No filtered label-specific answer is stored as a charge-only answer.

`run_calculation` parses records into `WorkItem`, aggregates by formal-charge magnitude for `solve`, and retains original labels/counts for the HNF stage. After chemical success, the divisibility test can prove excluded periods impossible. Otherwise the strict period table is tried for supported HNF 49/53 inputs; if inapplicable or missing, `allowed_witness` performs an exact existence search over actual labels. It fixes a translation anchor only because existence and minimum class are invariant under translations. It stops at the first permitted witness. The generic witness search is distinct from the Hall-based enumeration engine and does not use all of its pruning.

The producer streams input through a bounded work queue. Workers run searches independently; an output mutex serializes writes of accepted original records, with flushing before the corresponding console announcement. Progress is reported every million records. Output order may vary with scheduling. `HNF witness searches`, `HNF period catalogue lookups` and `Rejected by HNF filter` diagnose the second stage; `General Hall solver calls` diagnoses a chemical solver path. Not every table lookup corresponds to a newly executed exhaustive search. The screening program has some non-neutral test branches, so input neutrality must be ensured for the normal workflow.

## 5. Generator execution

The generator decodes N, parent, D, direction and mode from the filter-output filename. It processes all accepted records by default, or a selected one (`--line`); `--count-only` avoids configuration files. It validates selected records and destination conflicts before enumeration, and enforces global neutrality. `Geometry` uses the common catalogue, not a second list of parent matrices.

`enumerate` selects the exact linear route only for D=0 with one common nonzero centre charge (possibly several labels of that charge). Otherwise it uses incremental DFS with capacity-constrained Hall tests. Each branch tracks remaining neighbour labels, partial weighted sums, missing bond multiplicities, centre domains and residual centre capacities. At complete assignments the local sums are recomputed, both arrays are passed to `minimum_hnf`, and accepted assignments are emitted. `Emit` receives zero-based component indices in canonical site order and the actual class; it is called serially under an output mutex. Prefix jobs partition labelled search without symmetry anchoring, and worker statistics are merged with checked 64-bit counts.

Default files contain N cation and N anion **charge magnitudes** separated by ` | `, one configuration per line without headers. If either sublattice has distinct isovalent components, both arrays use component codes (`V=0`, `A..G=1..7`, `X..Z=1..3`), and the filename ends `_ids.txt`. The composition in the filename identifies their charges. The filename retains the chosen **parent**, not the minimum HNF of each line; different retained classes may coexist in one file. `--legacy-output` is restricted to the specified HNF 53 uniform-anion workflow and writes the old cation order only. File output uses `.partial` during enumeration and final rename; existing targets require `--overwrite`. The programs do not promise deterministic row order.

## 6. Build, development and validation

From `src/`, use `cl @build_find_local_balance.rsp` and `cl @build_gen_structures.rsp` independently, or the GCC commands in the [user guide](../../README.md#4-installation-and-building). Generated headers are already included; do not rebuild them during a routine build. Baseline sources and generators in `tests/` must not be added to production linkage.

- `Find-local-balance/tests/`: independent geometric/oracle comparisons, specialist tests, legacy fixtures, HNF ownership/CLI tests, original catalogue and period-table generators.
- `Gen-structures/tests/`: explicit enumeration reference comparisons and legacy order checks.
- `tests/`: shared CF32 geometric-scope regression tests.
- [`validation/`](validation/): preserved measured verification protocols; [`history/`](history/): prior derivations and development notes (old commands may not work in the new layout).

The normal scientific workflow can continue to crystallographic symmetry reduction and minimum-basis construction externally. The package supplies minimum-class information, but does not itself construct a reduced basis for every emitted configuration. See [Algorithms](ALGORITHMS.md) for proof obligations, exactness conditions and limitations. No general statement about thermodynamic stability, uniqueness, CF108 completeness or all-input runtime follows from these modules.
