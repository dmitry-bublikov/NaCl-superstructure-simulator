# Mathematical algorithms — CF32

[Русская версия](ALGORITHMS_RU.md) · [Architecture](ARCHITECTURE.md) · [HNF reference](HNF/README.md) · [Technical index](README.md)

The scope is the current C++17 implementation. The derivations below explain exactness within its discrete formal-charge model. They distinguish necessary conditions, sufficient conditions for a subproblem, and the final acceptance test. Detailed original specialist derivations and historical test reports remain available through the parent reference.

## 1. Chemical constraints and problem formulation

Let N denote the number of sites on each sublattice of one parent. Each component has a label, a nonnegative multiplicity and a charge magnitude. The allowed occupied cation charges are 1–7, occupied anion magnitudes 1–3, with zero for vacancies. Each side has total multiplicity N. Let $q_i$ denote neighbour charge magnitudes, $c_i$ centre magnitudes and $W$ the centre-to-neighbour incidence matrix, including repeated bonds in the quotient. For anion centres use $W=M$; for cation centres use $W=M^T$. Both have row and column sums six. The selected condition is

$$s_i=(Wq)_i,\qquad |s_i-6c_i|\le D\quad(c_i>0).$$

Vacant centres have no local equation; vacant neighbours contribute zero. $D$ is a nonnegative integer tolerance in the six-charge sum (average tolerance $D/6$). The input model uses one D for the selected direction in one run. It does not impose both directions simultaneously or provide individual centre tolerances in this CLI. Independent acceptance in both directions need not have a common witness. Global neutrality, $\sum_i q_i=\sum_i c_i$, is enforced by the generator; the filter can also process certain non-neutral test inputs. Metadata `ch=` is not used as a neutrality proof.

The screening question is whether at least one pair of labelled arrays with the specified multiplicities satisfies these constraints and the permitted minimum-period class. The generator enumerates every such pair, without reducing point-symmetry or mirror equivalence. Charge aggregation is valid for local sums, but labels are required for translation symmetry.

## 2. Quotient lattice and octahedral geometry

Use primitive FCC basis rows $(0,1,1),(1,0,1),(1,1,0)$ in Cartesian units $a_0/2$. The parent translation lattice $L$ is the integer row span of upper triangular row HNF $H$ in this basis. $N=\det H$, and the physical parent volume is $N a_0^3/4$. The two sublattices have N sites each, including vacancies. The finite translation group is $G=\mathbb Z^3/L$. In the canonical order, the representatives satisfy $0\le x<h_{00},0\le y<h_{11},0\le z<h_{22}$; z varies fastest. To reduce a vector, subtract integer multiples of each HNF row in order, using floor division on its diagonal coordinate. The index is $(x h_{11}+y)h_{22}+z$.

With the physical anion offset $(1,0,0)$ in the same Cartesian units, the six neighbour offsets from anion to cation in primitive coordinates are `(0,0,0), (-1,1,1), (0,0,1), (-1,1,0), (0,1,0), (-1,0,1)`. For each centre index i, reduce its representative plus each offset and increment the corresponding matrix entry. Thus $M_{ij}$ is a bond multiplicity, not a Boolean adjacency. Reversing offsets gives the transpose. The specialist modules can use different but equivalent origins or internal cyclic orders; do not interpret those orders as the generator's output order. The [parent sheets](HNF/README.md) give canonical stencil indices and ranks for every parent.

The original geometric CF32 catalogue has 53 cubic-equivalence classes and 25 maximal parents. Geometric admissibility refers to existence of a fundamental parallelepiped fitting the original $2a_0$ cubic envelope, not merely $N\le32$. The representative HNF need not itself be that fitting basis. The construction of the geometric catalogue precedes this package; the embedded classifier checks coverage and subgroups, not a new independent geometric-envelope proof. See `HNF_filter.cpp` and the preserved [geometric scope report](validation/TEST_cf32_scope.txt).

## 3. Translation stabilizer and HNF modes

For labelled arrays $C,A:G\to\text{labels}$, define

$$T=\{t\in G:C(x+t)=C(x),\ A(x+t)=A(x)\;\forall x\in G\}.$$

The set T is a subgroup: zero belongs to it, and closure under sums and inverses follows from invariance of both arrays. Its preimage in $\mathbb Z^3$ is the full translation lattice of the colouring, containing L. The minimum index is $N_{\min}=N/|T|$. If T is trivial, no smaller translation cell preserves the labels. A change to another primitive basis or Niggli reduction preserves the minimum volume; finding the actual basis for a configuration is a separate operation.

The registry applies 48 signed Cartesian axis permutations expressed in the FCC basis. For candidate minimum lattice and orientation, it tests inclusion of the parent rows, builds the mask of quotient elements belonging to the candidate lattice and associates it with the cubic class. It checks mask size, identity and uniqueness. Independent enumeration of subgroups by adjoining generators must match the precomputed mask set exactly. Runtime classification intersects the invariance conditions of the two sublattices via translation permutations and looks up the **full** mask. It is not a test of a single translation or a charge-only periodicity. The 25 parents cover all 53 admitted classes; coverage also contains two diagnostic non-geometric periods, HNF 54 (N=16) under 53 and HNF 55 (N=8) under 49. These are always rejected, including in `all`/manual mode. They do not enlarge CF32. The independent bounded-basis test reports minimum maximum Cartesian spans of 3a0 and 2.5a0, respectively, beyond the 2a0 envelope. Their future CF108 classification is not determined here.

| Mode | Allowed minimum classes |
| --- | --- |
| `assigned` | Owner partition, formed by decreasing parent N then increasing ID. The first covering parent owns a geometric class. |
| `exact` | Parent ID only. |
| `all` | Every covered geometric class. |
| manual | Covered geometric classes minus explicit exclusions. |

Ownership removes overlap of minimum **classes** between parents, not symmetry duplicates of configurations. See the [complete assignment table](HNF/README.md). For a configuration with multiplicity vector $(m_j)$ across both sides, invariance under T makes each label a union of free translation orbits of size $|T|$. Thus $|T|$ divides $g=\gcd_j m_j$. For an excluded class of index n, $N/n$ must divide g. If no excluded class meets this necessary condition, the chemical existence answer is already sufficient for the selected filter. It is not legitimate to infer an actual nontrivial period from divisibility alone.

## 4. Capacity-constrained matching (Hall's condition)

Given a fixed neighbour assignment, each centre i has a domain $B_i$ of compatible labels: occupied label j is compatible if $|s_i-6c_j|\le D$, while a vacancy is always compatible. Let $b_j$ be the exact required multiplicity of label j. With total capacity equal to the number of centres, existence of a centre assignment is equivalent to the following capacitated Hall condition:

$$\#\{i:B_i\subseteq S\}\le\sum_{j\in S} b_j\quad\text{for every subset }S\text{ of labels}.$$

Empty domains are rejected. This follows from ordinary Hall matching by replacing label j with $b_j$ identical slots. If a set of centres cannot be matched, the union of their domains is a subset S with insufficient capacity; conversely a violation gives a set of centres whose combined slots are too few. Capacities therefore impose more than individual per-label availability. The formula is exact for **fixed domains**; during neighbour search the domains are optimistic supersets, so failure prunes safely but success does not prove a full configuration.

Use a bit mask for each domain; for k active classes compute frequencies $f[T]$ and $F[S]=\sum_{T\subseteq S} f[T]$ via the subset zeta transform. Then compare F with capacity(S). The operation count changes from scanning N centres for every subset to $O(N+k2^k)$ plus capacities. At most 15 nonempty subsets for four anion classes, or 255 for eight cation classes (including vacancies). The general HNF 53 specialist and `Gen-structures/Structure_generator.cpp::hall` use this principle; the common fallback witness engine uses simpler domain/availability pruning and exact backtracking rather than the full Hall test. Some specialists instead use exact greedy sorted-interval matching: for occupied centres sorted by increasing charge, match the smallest unused compatible local sum; the ordered interval endpoints justify the exchange argument, and vacant centres receive the leftovers.

## 5. Specialized screening and modular constraints

With neutrality and D=0, occupied centres consume the entire sum $\sum_i s_i=6\sum_i q_i=6\sum_i c_i$. Every $s_i\ge0$, so vacant centres necessarily have zero sum. Consequently the equality $Wq=6c$ holds at **all** sites, even vacant ones, in this specific regime. It follows that

$$Wq\equiv0\pmod2,\qquad Wq\equiv0\pmod3.$$

Congruences are necessary, not generally sufficient. The Chinese remainder theorem combines the two residue vectors uniquely modulo 6, after which all permitted integer lifts must be checked against charge bounds, multiplicities and exact sums. Cation-centred use the transposed geometry. For non-neutral inputs with vacant centres or D>0, the full strict equality is not assumed. Each specialist selects applicable analytic shortcuts, exact table lookups or exhaustive bounded/pruned searches. The common cache stores only the Boolean charge existence answer, scoped to the current parent, direction and D.

Examples of specialization (full list and sources in [HNF reference](HNF/README.md)):

- HNF 7: three opposite-pair partitions suffice for existence in the four-cycle, with sums three times a pair sum. HNF 14: five-cycle triple sums and an exact inverse in the fully constrained D=0 case.
- HNF 18/19/21/24/25: exact minimum-deviation tables by histogram pair. HNF 27/29/30/31/35/38/39/40: lazily constructed exact patterns/thresholds. For a fixed histogram pair the least attainable maximum occupied-centre error $D_{\min}$ is sufficient and necessary: accept iff $D\ge D_{\min}$.
- HNF 42: invertible cyclic incidence matrix with fixed-D exact search. HNF 43: opposite pairs give $s_i=(Q+(Ad)_i)/2$, $s_{i+6}=(Q-(Ad)_i)/2$ for the six signed charge differences $d_i=q_i-q_{i+6}$. The exact pair matching and signed difference search avoid raw permutation enumeration. HNF 44 uses mod-3 residues; HNF 45/46/47/48/52 use CRT mod-6 strict tables and interval search. HNF 49 decomposes two groups of four opposite-layer pairs.
- HNF 53: large strict-neutral catalogue and optimized general search. For general a-centred search, the opposite-pair sum matrix P satisfies $P^TP=4I+2J$. The identity constrains sums of pairs of neighbours using intervals of local sums; these necessary bounds prune the DFS, not replace the exact local test. The uniform-centre, single occupied-centre class with vacancies, and all-vacant cases have dedicated paths. See the historical [HNF 53 derivation](history/Find-local-balance/HNF_53_optimization.md) for the exact construction.

## 6. Strict-neutral and minimum-period catalogues

HNF 53's a-centred strict catalogue contains 223,701 sorted 60-bit keys (six bits per stored multiplicity, with the highest charge multiplicity inferred from N). Its c-centred strict counterpart contains 110 keys in the solver. These count charge-histogram pairs, not structures. The anion-centred generator of this table enumerates the mod-2 and mod-3 kernels, combines residues by CRT, enumerates allowed +6 lifts, and checks divisibility by 6 and the allowed centre charges. In the stored generation report the kernels have 65,536 and 177,147 vectors respectively. Symmetry reduction of residue orbits is valid for histogram existence; two enumeration orders verify equality of the resulting key sets. It is not a symmetry reduction of the final labelled outputs.

A chemical catalogue alone does not answer whether a permitted minimum period exists. For N=16 and 32, every smaller period requires even multiplicities on both sides. Under strict neutrality and one component per charge on each side, the centre charge array is uniquely $Wq/6$, and a translation preserving the neighbour charges also preserves the centres. Thus the neighbour stabilizer is the common labelled stabilizer. Inversion and a fixed rocksalt offset interchange the two sides. The neutral strict c-centred catalogue can therefore reuse the appropriate a-centred period entries (strict cation charges above three cannot be realised with anion neighbours of magnitude at most three).

`HNF_49_period_catalog.h` (420 even-histogram keys) and `HNF_53_period_catalog.h` (13,150 keys) store 64-bit masks of **all possible minimum classes** for each eligible pair. An allowed witness exists iff removing every excluded bit, including diagnostics, leaves a nonzero mask. Missing entries, isovalent distinct labels, non-neutrality or D>0 cause fallback to `allowed_witness`, not a guessed answer. An odd count precludes smaller periods. The fallback anchors a least-frequent neighbour label at one site and explores the remaining labels, with safe local bounds and exact residual centre assignment, stopping at an allowed complete witness. Every translation orbit has an anchored representative, so the anchor is safe for existence but would not be safe for raw enumeration.

Reproduce the two tables from `src/` (GCC, only for development):

```bash
g++ -O3 -std=c++17 Find-local-balance/tests/generate_hnf53_a_catalog.cpp HNF_filter.cpp -o generate53
./generate53 check_original.h --verify --period-header check_period53.h
cmp check_original.h Find-local-balance/HNF/HNF_53_a_strict_catalog.h
cmp check_period53.h Find-local-balance/HNF/HNF_53_period_catalog.h
g++ -O3 -std=c++17 Find-local-balance/tests/generate_hnf49_period_catalog.cpp HNF_filter.cpp -o generate49
./generate49 check_period49.h Find-local-balance/tests/HNF_49_oracle.txt
cmp check_period49.h Find-local-balance/HNF/HNF_49_period_catalog.h
```

The generated headers are part of the production sources; neither regeneration nor a runtime external database is required. The preserved [performance report](validation/TEST_performance_restore.txt) records the large HNF 53 test: 1,103,229 records, 2,117 accepted, 907 period-table checks, zero extra witness searches, identical output multiset against the old fast version. The reported average 6.20 versus 6.60 s is specific to the measured GCC/Linux four-worker setup, not a general runtime guarantee. The table construction and scope are described in [PERFORMANCE_RESTORE_RU.md](validation/PERFORMANCE_RESTORE_RU.md).

## 7. Exact configuration generation

`Gen-structures` builds the same weighted matrix for the selected parent. It keeps **component** capacities rather than collapsing isovalent labels. There are two routes:

**Linear route.** When D=0 and all centres share a nonzero charge c, reduce the augmented matrix $[W\mid6c\mathbf1]$ using exact integer row operations and gcd normalization. No floating-point rank/tolerance is used. If a conservative coefficient bound of $10^6$ is exceeded, fall back to general DFS. Enumerate free-site component labels, use bounds on remaining charges to prune, solve pivot equations exactly, require integrality and charge range, and compare the required pivot-charge histogram with remaining multiplicities. Enumerate all permitted label choices at the pivots, including isovalent alternatives. The reduced system is equivalent to the original equations; final exact local sums are recomputed. The free variables reduce the search from N sites to $N-\operatorname{rank}_{\mathbb Q} W$ independent sites, although filling pivots with multiple labels and assigning centres may still be expensive.

**General route.** Fix a geometry-based neighbour order favouring constrained centres. At depth k retain partial sums $u_i$ and missing bond counts $r_i$. If remaining charges lie between l and h, every possible final sum belongs to $[u_i+r_i l,u_i+r_i h]$. Build optimistic domains by interval intersection; apply Hall with the full centre capacities. If it fails, no completion exists. At a complete neighbour assignment recompute exact sums and domains, then enumerate centre labels in minimum-domain order, applying residual Hall after each choice. All distinct neighbour labels with remaining multiplicity are tried; no symmetry anchor is used. At complete pairs, classify both labelled arrays and apply the chosen filter.

Prefix partitioning into independent jobs (up to two initial choices when multithreaded) covers disjoint labelled branches. Counts are merged; output writes are serialized. For either route, all retained pairs obey multiplicities, the selected inequality, neutrality and minimum-period restriction. Conversely a feasible labelled pair has a branch in the exact search: its completion keeps the necessary bounds and Hall conditions true, so it cannot be pruned. This is a correctness argument for the algorithm under the stated assumptions, not a substitute for regression testing. Raw configuration multiplicity is not the number of crystallographically different structures.

## 8. Verification, reproducibility and boundaries

See [validation/](validation/) and the test source paths in [Architecture](ARCHITECTURE.md). The archived packaging report records 25 parents, 162 subgroups, 10,296 screening comparisons, 67,602 HNF 53 and 8,452 HNF 49 period checks, 2,286 generator comparisons over 93,764 configurations, with no reported discrepancies in those test sets. The specialist reports distinguish exhaustive strict-neutral histogram comparisons from sampled D>0/non-neutral cases. These are preserved prior measurements, not new measurements made for this documentation. The `TEST_exact` and original strict-catalogue CLI reports may predate mandatory geometric exclusion; use current scope tests for current expected retained counts.

To run the current scope and period-table CLI tests after building the Linux binaries at the repository root, from `src/`:

```bash
python3 tests/test_cf32_scope.py ../find-local-balance ../gen-structures
python3 Find-local-balance/tests/test_hnf_all_filter_cli.py ../find-local-balance
python3 Find-local-balance/tests/test_hnf53_period_catalog_cli.py ../find-local-balance
python3 Find-local-balance/tests/test_hnf49_period_catalog_cli.py ../find-local-balance
```

Use corresponding `.exe` paths and `python` on Windows. The root examples demonstrate HNF 43 (20 balanced, 18 assigned) and HNF 53 (140 balanced and retained) for the specified binary cation examples. Compare multisets rather than row order. The discrete formal-charge model does not calculate energies, bond lengths, relaxations, experimental feasibility, space groups, mirror pairs, or CIFs. CF108 needs a distinct catalogue and solver validation. Relaxed and general multicomponent enumeration may be exponential; results are exact subject to successful completion, not a promise of tractable search. Input charge ranges, the selected direction, the geometric catalogue and explicit label identities define the model's scope.
