# Local valence-balance search and structure generation for NaCl-type CF32 superstructures

[Русская версия](README_ru.md) · [Examples](example_files/README.md) · [CF32 Configuration Catalog (HNF)](https://github.com/dmitry-bublikov/NaCl-CF32-HNF-Structures) · [Validation and Technical Materials](src/docs/README.md)

This package contains two independent C++17 programs for chemically informed enumeration of NaCl-type (rocksalt) superstructures. The first selects stoichiometries admitting at least one arrangement consistent with a specified local valence-balance criterion; the second explicitly enumerates the corresponding labelled site configurations. Both use the same parent-cell catalogue and translation-periodicity filter.

## 1. Programs and scope

| Program | Function |
| --- | --- |
| `find-local-balance.exe` | Tests whether a composition admits at least one locally balanced configuration in the selected parent cell and HNF mode. Writes accepted stoichiometry records. |
| `gen-structures.exe` | Enumerates the allowed configurations of both sublattices for the accepted compositions. Writes a separate file for each composition. |

- **CF32:** 53 geometrically admissible HNF classes, covered by 25 maximal parent classes; 50 specialized local-balance solvers (25 parents × two balance directions).
- Up to seven occupied cation components and three occupied anion components, plus vacancies on either sublattice. Distinct components may have equal formal charges.
- Anion-centred or cation-centred local balance, strict or relaxed; translation-periodicity modes `assigned`, `exact`, `all` and manual exclusions.
- CF108 is not implemented in this package. The separate stoichiometry generator and subsequent crystallographic processing programs are not included.

The output configurations are **not** a list of symmetry-inequivalent crystal structures. Space-group/point-symmetry equivalence, mirror-pair comparison, reduction to primitive or conventional cells and CIF export are subsequent steps. Local balance is a chemical constraint, not a proof of energetic stability or experimental synthesizability.

## 2. Chemical model

The NaCl parent lattice has two interpenetrating FCC sublattices. Each occupied centre has six nearest neighbours on the opposite sublattice. Let `q` be the magnitude of the formal charge of the centre, and `q_j` the magnitudes of its six neighbour charges. The implemented local condition is

$$\left|\sum_{j=1}^{6}q_j-6q\right|\le D.$$

- `--center a`: each occupied anion is a centre; the sum is over cation charges.
- `--center c`: each occupied cation is a centre; the sum is over anion charge magnitudes.
- `--delta 0` is strict balance; positive integer `D` allows deviation in the **sum of six charges** (not the average). In the averaged Pauling-valence convention the tolerance is `D/6`. One value of `D` applies to all occupied centres in a run.
- A vacancy contributes zero as a neighbour. A vacant centre imposes no local equation. Repeated neighbours under periodic boundary conditions count with their bond multiplicities.

For neutral compositions, total positive and negative charge magnitudes must agree. Prepare globally electroneutral inputs for the normal two-program workflow: the generator explicitly verifies neutrality, whereas the filter also supports some non-neutral test cases and must not be used as a general neutrality checker. `ch=` is metadata, not a constraint. Passing the two directions separately does not establish that the same configuration satisfies both. Simultaneous two-direction balance is not implemented here.

## 3. Parent cells and minimum periodicity

HNF denotes a row Hermite normal form in a primitive FCC basis. For a matrix `H`, `N = det(H)` is the number of sites **on each** sublattice; a parent contains `2N` sites including vacancies. The CF32 geometric catalogue uses the original envelope of a `2a0 × 2a0 × 2a0` conventional cubic region, where `a0` is the lattice parameter of the NaCl parent. A class is in scope if its primitive translation lattice admits a fundamental parallelepiped fitting that envelope. The filter classifies the full translation stabilizer of the labelled configuration, using both sublattices. It accepts only configurations whose minimum-period class belongs to the original 53-class catalogue.

Supported maximal parents:
[Distribution of HNF classes among maximal CF32 parent cells](CF32_HNF_distribution.md)

| N per sublattice | Parent HNF IDs |
| ---: | --- |
| 4 | 7 |
| 5 | 14 |
| 6 | 18, 19, 21 |
| 7 | 24, 25 |
| 8 | 27, 29, 30, 31, 35 |
| 9 | 38, 39, 40 |
| 10 | 42 |
| 12 | 43, 44, 45, 46 |
| 13 | 47 |
| 14 | 48 |
| 16 | 49 |
| 20 | 52 |
| 32 | 53 |

The ID is a catalogue label, not a volume. Two diagnostic classes (54 and 55, with N=16 and 8) represent possible minimum periods of parent-cell colourings outside the geometric catalogue. They are detected internally and always excluded from accepted results, including in `all` and manual modes. They are not additional CF32 parent cells. This scope deliberately differs from unrestricted enumeration of all colourings of the fixed cubic CF32 cell. Their status in a future CF108 catalogue requires a separate geometric audit.

### HNF modes

| Mode | Acceptance condition for minimum HNF |
| --- | --- |
| `assigned` (default) | Class assigned to the selected parent by the disjoint catalogue partition. |
| `exact` | Class is exactly the selected maximal parent. |
| `all` | Any covered class in the geometric CF32 catalogue. |
| `--exclude-hnf IDs` | Covered geometric classes except the explicitly excluded IDs (manual mode). This replaces `assigned`, not adds to it. |

The `assigned` partition is built by visiting maximal parents in descending N, then ascending ID for equal N, assigning each covered class to its first parent. For example, HNF 43 owns 5, 9, 20 and 43; HNF 53 owns 1, 2, 3, 8, 10, 11, 12, 13, 32, 33, 34, 36, 37, 50, 51 and 53. This prevents a minimum-period class from being assigned to several parents; it does not remove all symmetry-equivalent configurations inside a parent. `exact` is a restriction on translation periodicity, not a synonym for strict local balance (`D=0`). A non-maximal class cannot be passed directly as `--cell`.

## 4. Installation and building

The distributed Windows executables can be run directly. For rebuilding, use a C++17 compiler. Python 3 is needed only for the test scripts.

### Windows (Visual Studio / MSVC)

Open the Visual Studio Developer Command Prompt (or Native Tools Command Prompt) and enter the repository root:

```cmd
cd src
cl @build_find_local_balance.rsp
cl @build_gen_structures.rsp
copy /Y find-local-balance.exe ..\
copy /Y gen-structures.exe ..\
cd ..
```

In Developer PowerShell, quote the response-file argument (`cl '@build_find_local_balance.rsp'`, etc.) and use `Copy-Item` to copy the executables. The response files are separate; build either program independently. Commands in the usage example_files below assume the repository root, and Windows CMD; use `.\` before executable names in PowerShell. Use quoted paths if they contain spaces.

## 5. Input format

The recommended input is a plain-text file named

```text
stoichiometry_KcKa_32_N.txt
```

`KcKa` is a two-digit component-count code supplied by the stoichiometry generator (e.g. `21` for two cation and one anion component); the programs carry this code into filenames without reinterpreting vacancy-count conventions. `32` identifies the CF32 catalogue, while `N` is the number of sites per sublattice in the chosen parent. Actual compositions are read from the records, not inferred from the code. Each line contains a cation part, `|`, an anion part, and optional metadata. For example:

```text
A6+1 B6+3 | X12-2 ch=24 3
A8+1 B3+2 V1 0 | X4-2 Y6-1 V2 0 ch=14 1
```

The first line represents six +1 and six +3 cations and twelve −2 anions. The second illustrates vacancies and mixed anions (format example, not a claim of local feasibility). `A`–`G` label occupied cation species (+1…+7), `X`–`Z` occupied anion species (−1…−3); labels do not imply charges. `Vn 0` denotes `n` vacancies on that side. Use each label once per sublattice, with a positive count for an active component; the sum of multiplicities must be exactly N on both sides, including vacancies. `ch=...` and the trailing variant number are optional metadata; `gen-structures` computes actual neutrality from the charges and counts. Use compact lines (less than 4096 bytes including the line ending for the filter). Do not use element symbols as labels.

## 6. Find-local-balance: stoichiometry screening

```cmd
find-local-balance.exe example_files\stoichiometry_21_32_12.txt --cell 43 --delta 0 --center a
```

This example creates `example_files/local_balance_21_32_12_43_0_a_assigned.txt`. Each accepted line is the original composition record, not a configuration count or a set of coordinates. Repeating the same calculation **overwrites** that result; use a separate working directory or save old results first. For the included example_files, see the copy-to-work-directory commands in section 8.

| Argument | Meaning |
| --- | --- |
| `--cell ID` | Maximal parent HNF; N must match the input filename. |
| `--cell all` | All maximal parents with the specified N, sequentially in ascending ID. E.g. for N=12: 43, 44, 45, 46. |
| `--delta D` | Integer 0…100000000. |
| `--center a` / `--center c` | Anion / cation centres. |
| `--hnf-mode assigned` / `exact` / `all` | HNF filtering mode (default: assigned). |
| `--exclude-hnf 1,2` | Manual comma-separated IDs covered by the parent. Cannot be combined with `--hnf-mode`; with `--cell all`, every parent must cover each listed ID. |
| `--threads T` | 1…1024 requested worker threads; defaults to hardware concurrency (fallback 1). |
| `--list` / `--help` | List available parent/direction modules / show usage. |

The first three options (`--cell`, `--delta`, `--center`) are required for direct stoichiometry input. `--cell all` and `--hnf-mode all` are independent. For instance, to require the minimum period of the selected parent exactly, use:

```cmd
find-local-balance.exe example_files\stoichiometry_21_32_12.txt --cell 43 --delta 0 --center a --hnf-mode exact
```

The result may be empty even when `assigned` yields accepted stoichiometries; a smaller minimum period may be the only feasible one. Filename scheme:

```text
local_balance_KcKa_32_N_CELL_D_CENTER_MODE.txt
```

`MODE` is `assigned`, `all`, `exact` or `exclude_1_2` (sorted and deduplicated IDs). A batch creates one result per parent beside the input. The original input is not modified. Records may be reordered by worker threads, so compare output multisets rather than line order. Each parent has its own streamed reading pass, bounded work queue and solver cache. An unsuccessful I/O run can leave a partial output; check the exit status and console diagnostics.

## 7. Gen-structures: explicit enumeration

```cmd
gen-structures.exe example_files\local_balance_21_32_12_43_0_a_assigned.txt
```

The filename carries N, parent, D, centre and mode from `Find-local-balance`; the generator does not accept a replacement HNF mode on its command line. It validates selected records and destination paths before enumeration. It processes all nonblank records by default, ignoring duplicate labelled compositions (metadata and order of component tokens do not define a new composition). Invalid composition records abort processing rather than being silently accepted.

| Option | Meaning |
| --- | --- |
| `--line L` | Select physical line L, starting at 1 (blank lines count in the numbering). |
| `--all` | Explicit alias for default: all nonblank records; incompatible with `--line`. |
| `--count-only` | Enumerate and count without writing configurations; computation is still required. |
| `--threads T` | Request worker threads (1…1024); defaults to hardware concurrency. Actual parallelism may be smaller. |
| `--overwrite` | Permit replacement of existing result files. |
| `--legacy-output` | HNF 53 only, one occupied anion component, distinct cation charges; writes 32 cation charges in historical p1…p32 order, with `_legacy.txt` suffix. Not for general mixed sublattices. |
| `--help` | Usage information. |

### Output format

A separate plain-text result is written beside the input for each distinct composition:

```text
21_32_12_43_0_a_assigned__A6+1_B6+3__X12-2.txt
```

There is no `structures_` prefix. Components are sorted by label in the name, vacancy count is encoded as e.g. `V1q0`, and metadata are not copied into the filename. A result line consists of N integers for cations, ` | `, and N integers for anions; there is no header. Normally the numbers are charge magnitudes (0 for a vacancy). Example of the format (not necessarily locally balanced):

```text
1 3 1 3 1 3 1 3 1 3 1 3 | 2 2 2 2 2 2 2 2 2 2 2 2
```

If distinct active components on either sublattice share a charge, **both** sublattices are written as component IDs: `A`–`G` → 1–7, `X`–`Z` → 1–3, `V` → 0. Such files have `_ids.txt` appended instead of `.txt`; charges can be recovered from the composition in the filename. This preserves chemically distinct isovalent species.

The canonical site order is x outermost, then y, then z fastest, over `0 <= x < H00`, `0 <= y < H11`, `0 <= z < H22`. In Cartesian units `a0/2`, the primitive basis vectors are `(0,1,1)`, `(1,0,1)`, `(1,1,0)` and the anion offset from the same translation origin is `(1,0,0)`. Consult `src/HNF_filter.cpp` and `src/Gen-structures/HNF_geometry.cpp` for the matrices, reduction and neighbourhoods. These are **site labels in the parent cell**, not fractional coordinates in a reduced cell. The minimum-period ID is reported in console statistics, not stored per configuration in the output filename or rows.

`Locally balanced` counts all configurations satisfying the chosen local condition before HNF filtering; `Retained` counts written/accepted configurations, and `Rejected by HNF filter` counts the difference. A configuration with a diagnostic HNF 54 or 55 always has zero retained entries in its class. An empty result file means no configurations were retained. Existing results are protected unless `--overwrite` is given. During generation a `.txt.partial` file is written, then renamed upon successful completion; if interrupted, remove or rename the partial file before rerunning. Output row order can vary with thread scheduling. Large enumerations can take substantial time and disk space; `--count-only` avoids disk output but does not bypass the search.

## 8. Quick start and reference cases

Run from the repository root, copying input files to a separate directory to preserve the distributed example_files:

```cmd
mkdir work
copy example_files\stoichiometry_21_32_12.txt work\
find-local-balance.exe work\stoichiometry_21_32_12.txt --cell 43 --delta 0 --center a
gen-structures.exe work\local_balance_21_32_12_43_0_a_assigned.txt
copy example_files\stoichiometry_21_32_32.txt work\
find-local-balance.exe work\stoichiometry_21_32_32.txt --cell 53 --delta 0 --center a
gen-structures.exe work\local_balance_21_32_32_53_0_a_assigned.txt --count-only
```

| Case | Locally balanced | Retained (`assigned`) |
| --- | ---: | ---: |
| HNF 43, `A6+1 B6+3 \| X12-2` | 20 | 18 |
| HNF 53, `A16+1 B16+3 \| X32-2` | 140 | 140 |

For HNF 43 the two HNF 2 arrangements are excluded, and 18 arrangements with minimum HNF 20 remain. Both counts refer to raw labelled parent-cell configurations, not symmetry-distinct structures. HNF 53 is the cubic CF32 parent. For these benchmark compositions the centre is `a` and D=0. The distributed `local_balance_*.txt` example_files also allow running the generator directly, without the screening step. See [example_files](example_files/README.md).

## 9. Implementation, performance and validation

The screening program combines 50 specialized solvers, streamed input and a bounded cache with an exact labelled witness search when the HNF mode requires it. It uses specialized linear/modular pruning and capacity-constrained Hall tests. For strict, neutral problems in HNF 49/53 with at most one active component per charge on each sublattice, precomputed minimum-period masks avoid repeated witness searches; other cases use the exact search. An odd multiplicity rules out any smaller period in these power-of-two parents. The console counter `HNF period catalogue lookups` identifies the fast path, whereas `HNF witness searches` counts explicit searches. The generator uses a universal geometry-dependent enumerator, exact integer linear reduction for uniform nonzero centres when D=0, or DFS with capacity-constrained Hall pruning. It does not apply point-symmetry elimination.

A previous reproducible test on 1,103,229 input records for HNF 53, D=0, `a`, four threads, gave 2,117 accepted records and 907 fast-path checks with no additional witness searches; the recorded mean was 6.60 s (old unrestricted version: 6.20 s). These timings are machine-specific and do not imply the same acceleration for relaxed balance or isovalent compositions. The full report records 10,296 filter comparisons across all parents, 2,286 generator comparisons and 93,764 raw configurations checked. These are finite validation suites, not an exhaustive proof of correctness for all compositions.

Run the current regression tests from `src/` after rebuilding both executables there:

```cmd
python tests/test_extra_hnf_geometry.py
python tests/test_cf32_scope.py find-local-balance.exe gen-structures.exe
python Find-local-balance/tests/test_hnf53_period_catalog_cli.py find-local-balance.exe
python Find-local-balance/tests/test_hnf49_period_catalog_cli.py find-local-balance.exe
python Find-local-balance/tests/test_hnf_all_filter_cli.py find-local-balance.exe
python Find-local-balance/tests/test_stoichiometry_cli.py find-local-balance.exe
python Gen-structures/tests/test_gen_structures.py gen-structures.exe
```

The original protocols and implementation notes are preserved in [src/docs](src/docs/README.md). Historical 49/53 unrestricted-geometry CLI fixtures are not authoritative expected outputs for the current geometrically restricted filter. They are retained under `src/Find-local-balance/tests/fixtures/legacy_example_files/`, not mixed with user example_files. The previous benchmark is documented in [TEST_performance_restore.txt](src/docs/validation/TEST_performance_restore.txt); see [the packaging verification](src/docs/validation/TEST_repository_packaging.txt) for checks performed for this repository layout.

## 10. Repository layout

```text
README.md                     English user documentation
README_ru.md                  Russian user documentation
find-local-balance.exe        supplied Windows screening executable
gen-structures.exe            supplied Windows enumeration executable
example_files/                     current end-to-end example_files
src/
  build_find_local_balance.rsp
  build_gen_structures.rsp
  HNF_filter.cpp, HNF_filter.h  shared minimum-period filter
  Find-local-balance/          screening sources, 50 solvers, tables, tests
  Gen-structures/              geometry, universal enumeration, tests
  tests/                      shared geometric and integration tests
  docs/                       validation protocols and historical notes
```