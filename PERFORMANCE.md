# Performance and correctness notes

ClustAssess measures clustering robustness across feature selections, graph
parameters, resolutions, and random seeds. These repeated computations are part
of the assessment, not redundant work to remove indiscriminately. Performance
changes must preserve partitions, frequencies, seed associations, ordering,
names, and consistency scores, except for documented bug fixes and opt-in API
changes.

## Implementation

- Duplicate partitions use compact canonical-membership keys, followed by an
  exact membership check so hash collisions cannot merge different partitions.
  Keys and exact comparisons use the same label equivalence without converting
  numeric labels to text.
- Flat numeric labels are identifiers, not integer cluster indices. Native
  scoring uses a shared compact encoding when needed, preserving distinctions
  between fractional, negative, large, or precision-sensitive values and avoiding
  tables sized from the raw label range. The encoding keeps the order of
  numbers and of factor levels, so sums over clusters run in the order of
  1.2.0. Ordinary pairwise calls incur some validation/encoding cost; this
  correction is not itself a speedup claim.
- `merge_partitions()` skips ECS matrix construction for unordered (`"none"`)
  merges unless `return_ecs_matrix = TRUE`; frequency- and agreement-ordered
  results retain `avg_agreement` for 1.2.0 parity. Nested calls forward the
  same options.
- ECS and ECC values preserve the exact IEEE-754 arithmetic and summation order
  of 1.2.0 so strict comparisons in stability workflows cannot drift in their
  last bits. For clean flat disjoint partitions, native C++ batch paths encode
  each partition once (`O(U * n)`) and accumulate pairs in exact 1.2.0 order
  (using exact two-pass `long double` compensated means matching R's
  `mean.default()` and a linear-storage sparse fallback for singleton-heavy
  pairs, with `O(p log p)` sorting of distinct pairs in scalar `disjointECSaverage()`).
  Unsupported, mixed-type, or missing-label inputs retain the R pairwise path.
  Overlapping and hierarchical ECS use sparse `Matrix::Diagonal()` projections
  and sparse transition matrices to avoid dense $O(n^2)$ diagonal allocations,
  and power-iteration PPR uses an $\ell_1$ contraction error bound with `prpack`
  fallback on non-convergence.
- Automatic SNN pruning (`get_highest_prune_param()`,
  `get_highest_prune_param_embedding()`) and kNN connected-component evolution
  (`get_nn_conn_comps()`) run native C++ disjoint-set searches on CSC /
  kNN-index storage for eligible `dgCMatrix` inputs with positive integer
  `n_neigh` (falling back to the R implementation otherwise). Standard binary
  NN inputs with nonzero cutoffs avoid materializing the unpruned SNN matrix;
  zero-cutoff and weighted inputs still materialize it before pruning.
- `automatic_stability_assessment()` reuses each selected configuration's PCA
  kNN index across connected-component and NN-stability stages via a scoped
  cache cleared unconditionally on exit.
- PCA graph stability constructs one neighborhood's graph matrices at a time.
  SNN-only workers do not retain an unused NN matrix. Shared graph construction
  is checked against the original primitives, including automatic pruning.
- Feature stability in PCA mode (`assess_feature_stability()`), PCA NN
  stability (`assess_nn_stability()`), and final clustering
  (`assess_clustering_stability()`) group jobs into balanced worker chunks
  (contiguous seed chunks in Stages 1–2 and strided resolution/seed chunks
  within bounded resolution batches in Stage 3) when `ncores > 1`, reducing
  PSOCK task-scheduling and result-collection overhead while restoring exact
  nested positions and seed order. The single-cluster-count summary reuses the
  exact ECC already computed by merging.
- `automatic_stability_assessment(..., include_umap_nn_assessment = TRUE)`
  fuses UMAP kNN connected-component counting into the UMAP NN-stability pass
  rather than running the identical `uwot::umap` + `RANN::nn2` ensemble twice
  (falling back cleanly to pure-R `igraph::components()` when native symbols
  are unavailable on uninitialized source-tree PSOCK workers).
- `consensus_cluster()` uses a packed upper-triangular 32-bit integer state
  (`src/calculate_pac.cpp`) that updates co-sampling, co-clustering, and
  ambiguity counts incrementally per repetition without allocating or rescanning
  full $n \times n$ consensus matrices. Packed state memory scales as
  $O(n(n-1)/2 \cdot (1 + n_k))$ 32-bit integers; for large datasets
  ($n > 5{,}000$), subsample or use geometric sketching before running PAC.
- `write_objects()` streams expression variance/mean filtering and sorted HDF5
  expression/rank serialization in two bounded row-chunk passes
  ($O(\text{chunk\_size} \times n_{\text{cells}})$ peak memory) into a
  transactional sibling staging directory so failed exports leave no partial
  output files.
- Native C-level Leiden clustering via `igraph::cluster_leiden()`
  (`clustering_algorithm = 7`, `"Leiden_igraph"`) avoids Python/`reticulate`
  overhead and dense adjacency conversion; `clustering_algorithm = 5`
  (`"Leiden_matrix"`) is deprecated. For algorithm 7, explicit sparse zeros are
  dropped, symmetric matrices retain their edge weights once, and directed or
  asymmetric inputs assign unit weights where missing and collapse opposing
  edges by summing weights (`igraph::as_undirected(mode = "collapse",
  edge.attr.comb = "sum")`). The default objective is `"modularity"` (with
  `"CPM"`, `num_starts`, and `num_iters`/`n_iterations` aliases supported;
  multi-start keeps the highest-quality partition and restores `.Random.seed`,
  whereas `clustering_algorithm = 6` (`"Leidenbase"`) retains its legacy seeded
  RNG behavior across multi-start draws).
- Direct package `Imports` were reduced from 32 to 16 non-default packages by
  retiring `reshape2` and moving Shiny app, HDF5, enrichment, and Python-Leiden
  packages to `Suggests` with runtime checks. This slims direct `Imports` only;
  transitive dependencies of core packages (such as `Seurat`) can still pull
  some of those packages into a user library.
- Shiny app modules isolate per-session state under
  `session$rootScope()$userData$clustassess_env`, initialize each tab once in
  newly generated `app.R` launchers, perform selective HDF5 subgroup reads with
  precomputed hover grids/summaries in Graph Construction, and compute
  vectorized contingency-table JSI with independent full marginals in Sandbox
  and Comparison. Existing apps generated prior to 1.3.0 remain compatible, but
  regenerating `app.R` is recommended to obtain the single-initialization
  tab lifecycle.
- Wilcoxon rank-sum scoring (`src/wilcox.cpp::wilcox_test()`) clears only
  touched rank-frequency slots per gene, accumulates tie statistics in `long
  double`, and falls back to an `O(n log n)` pair sort when `max_rank` is
  disproportionately large relative to the cell count. App generation and
  marker helpers use `matrixStats::rowRanks()`, avoid quadratic `rbind()` loops,
  and issue selective/batched `rhdf5::h5read()` calls.
- Forced garbage collection is opt-in through
  `options(ClustAssess.force_gc = TRUE)`; normal R garbage collection remains active.

Correctness fixes include large-cell-count ECS arithmetic, numeric-label
equivalence and unused values, frequency-weighted average agreement, full ECS
matrix ordering after ties, nested merge options,
UMAP custom seeds and graph names, and
installed-package PSOCK execution. These are fixes rather than claims of exact
parity with broken baseline behavior; see [NEWS.md](https://core-bioinformatics.github.io/ClustAssess/news/index.html).

UMAP respects an explicit `umap_arguments$n_neighbors`, capped at the cell count
minus one; the default is 15. Earlier versions silently replaced explicit values
with that default. Comparisons using such values can therefore produce different
embeddings or downstream results even with matching seeds.

## Explicit tradeoffs

PCA graph construction, including automatic pruning, runs serially in the main
R process for each neighborhood size. It avoids retaining every neighborhood's
NN/SNN matrices at once, but gives up the previous worker-parallel graph-building
stage. This can trade graph memory for wall-clock time; the net pipeline effect
depends on the workload and worker count.

Final clustering (`assess_clustering_stability()`) schedules resolutions in
bounded batches inside a per-batch helper scope (`batch_size = 1` sequentially,
`max(ncores, 4L)` in parallel). Each batch distributes strided resolution/seed
chunks across workers, summarizes those resolutions immediately, and releases
raw membership vectors before starting the next batch. This caps peak memory to
at most `batch_size` resolutions while keeping multi-core workers saturated;
each parallel batch still dispatches a fresh `foreach` step, and with
`verbose = TRUE`, progress advances per completed batch rather than per
individual worker job.

Disabling repeated explicit `gc()` calls avoids forced collection pauses, but
can also delay memory reclamation and change peak RSS. Set
`options(ClustAssess.force_gc = TRUE)` when that tradeoff is useful, and measure
both runtime and aggregate memory under the chosen policy.

Exact PCA remains the pipeline default. The explicit
`make_pca_matrix_processing(method = "exact")` factory is not a drop-in replica
of the default processor: for a cells-by-features input it caps components at
`min(requested_pcs, n_cells - 1, n_features)`, while the default processor caps
them at `min(requested_pcs, max(1L, n_features %/% 2))`, retaining one component
for a one-feature input. The factory uses the ambient BLAS
thread settings; the default processor sets BLAS threads to the registered
worker count for PCA and sets them to one afterward.
This thread control applies only when the optional `RhpcBLASctl` package is
installed; otherwise the caller's BLAS settings remain unchanged. Parallel
nearest-neighbor workers use shared matrices when `SharedObject` is available
and ordinary matrix exports otherwise, which can require more worker memory.
Different component counts or numerical results are therefore possible even
with the exact method. Automatic assessment records the actual returned
embedding dimension in `stable_config$n_pcs`.

`make_pca_matrix_processing(method = "irlba")` uses fixed-seed approximate PCA
and restores the caller's RNG state. It also caps components below the feature
count, as required by the truncated SVD. Its embeddings and downstream clusterings
need not match exact PCA.

`compute_umap_embeddings = FALSE` omits stored feature UMAP embeddings. Keep the
default `TRUE` for feature plots, Shiny apps exported with `write_shiny_app()`,
and Monocle conversions with `create_monocle_from_clustassess()` that use these
embeddings. `return_nn_idx = FALSE` omits retained neighbor indices from results.
Both are opt-in output changes; defaults retain those outputs.

With `include_umap_nn_assessment = TRUE`, automatic assessment ranks both PCA
and UMAP graph summaries. If UMAP wins, the existing first merged representative
for that graph type and neighbor count supplies the seed (frequency ordering
with agreement tie-breaking). The pipeline replays only that UMAP with the same
input, recorded worker RNG kinds, and normalized single-thread arguments, then
builds the final graph from its neighbors. This adds one UMAP calculation for a
UMAP winner without retaining
every seed's embedding or neighbor matrix. `stable_config$umap_seed` records the
selected seed; retained `nn_idx` and the configuration's `umap` correspond to that
graph. The replay restores the caller's RNG kinds and state, even when workers
use separate streams such as `clusterSetRNGStream()`.
`compute_umap_embeddings = FALSE` still omits stored embeddings, not the UMAP
calculations needed to assess and build graphs.

The representative-graph choice is a workflow policy, not a uniquely optimal
UMAP embedding. Results are merged in the supplied seed order, without sorting
seed values, including when optional seed metadata is disabled. This makes
tie handling independent of worker completion order. The original feature-stage
plotting embeddings in `feature_stability$embedding_list` remain unchanged;
feature plots use those coordinates with feature-stage scores. Selected
configurations' `umap` coordinates instead serve graph/clustering plots and
Monocle export, and can differ when UMAP wins the graph assessment.

In both entrypoints, feature subset counts below one or above the feature-set
size, including infinities, use the complete feature set before integer
conversion. Remaining counts are truncated, sorted, and deduplicated; missing
values (`NA` and `NaN`) are omitted. This keeps selected feature counts and cached
embeddings consistent for integer, double, and fractional inputs.

Stored feature UMAP embeddings are not used to calculate stability scores.
However, computing them resets and consumes R's global RNG state. Later
unseeded stochastic steps, such as custom `matrix_processing` processors, can
therefore differ when toggling `compute_umap_embeddings` (built-in UMAP
feature/graph repetitions set each repetition's seed explicitly). Manage seeds
in custom processors if comparable results are required. Exact PCA and
processors from `make_pca_matrix_processing()` do not depend on that
intervening RNG state.

No hidden cache is applied to arbitrary `matrix_processing` functions: equal
feature sets need not imply equal ordered inputs, and caller code can have side
effects. Reusing a larger feature set's PCA for smaller subsets changes the
assessment. Further graph caching or result-assembly parallelism needs measured
end-to-end benefit before implementation.

## Measurement requirements and limits

Runtime and memory depend on dataset dimensions, partition diversity, assessment
settings, and worker count. Correctness tests and isolated kernel timings do not
establish end-to-end speedups. Full-scale and multi-dataset performance of this
release remains unvalidated; no general speedup or memory-reduction guarantee is
made.

For a meaningful comparison:

- Force native recompilation and install each revision into a separate library.
  Use matching R, dependency, compiler, and BLAS settings, and ensure workers
  load the same package revision as the main process.
- Keep data, feature ordering, seeds, assessment settings, and requested outputs
  identical. Compare approximate PCA or omitted outputs separately from default
  behavior. Check numerical results as well as timings, allowing only documented
  correctness fixes.
- Measure the complete pipeline before optimizing individual stages. Repeat
  representative cases across dataset sizes and multiple datasets; record exact
  revisions, fixture dimensions, settings, and worker counts with the results.
- Include the main R process and every worker in memory measurements. Report
  aggregate RSS and PSS separately: RSS can count shared pages more than once.
  Allocation totals from `Rprofmem()` are not peak resident memory.

## Validation

Tests cover independent pairwise ECC references, edge-case memberships, graph
primitives, deterministic scheduling, optional-output parity, PCA RNG state,
and installed-package PSOCK paths. Run source tests and a clean package check:

```sh
Rscript -e 'pkgbuild::clean_dll("."); testthat::test_local(".")'
R CMD build --no-manual --no-build-vignettes .
R CMD check --no-manual --no-build-vignettes --install-args="--preclean" ClustAssess_*.tar.gz
```

Use a directory with only the intended tarball for the check command. Source
tests skip installed-package-only worker checks; the tarball check runs them.
Optional Python comparisons require separate environments. Keep object files
during package checks (`--preclean`, without `--clean`) so compiled-code
inspection can run. This differs from clean benchmark installations, which may
remove objects afterward. Benchmark commands and privacy precautions are in
[the benchmark guide](https://github.com/Core-Bioinformatics/ClustAssess/blob/release-1.3.0/analysis/bench/README.md).

Build the pkgdown website from a clean checkout, as in CI, or a staging tree
containing only intended public files. Its top-level Markdown auto-discovery
does not honor Git ignore rules. Review generated pages and the search index
before publication.
