# ClustAssess 1.3.0

## Algorithm and performance

These are implementation changes, not a measured end-to-end speedup or
memory-reduction guarantee. See `PERFORMANCE.md` in the source repository for
tradeoffs and measurement requirements.

- Reworked flat disjoint ECS partition comparison paths used by
  `merge_partitions()` and related consistency scoring.
- Added compact label-invariant keys for duplicate partition matching, with
  the same label equivalence as the exact comparison and no numeric-to-text
  rounding. Exact comparisons guard against hash collisions.
- Avoided unnecessary pairwise ECS matrix construction when callers only need
  aggregate ECC values (for example `element_consistency()` and unordered
  merging).
- Reused exact single-cluster-count summary ECC instead of recomputing the same
  weighted consistency result.
- Avoided hidden PSOCK dispatch for non-identity ECS-threshold partition
  merging; that internal path runs serially.
- Added native C++ batch paths for `weighted_element_consistency()`, serial
  `element_sim_matrix()`, and `corrected_l1_mb_at_once()` that encode each
  partition once and execute the exact IEEE-754 arithmetic, pair summation
  order, compensated mean, element names, and `.Random.seed` semantics of 1.2.0
  (with automatic `O(n)` sparse handling for high-cardinality pairs—also added
  to direct pairwise `disjointECS()` and `disjointECSaverage()`—and exact R
  fallback for mixed, classed-weight, bytes-encoded, missing-name, or
  missing-label cases).
- Replaced `igraph`-based binary search and union loops in
  `get_highest_prune_param()`, `get_highest_prune_param_embedding()`, and
  `get_nn_conn_comps()` with native C++ disjoint-set operations on CSC /
  kNN-index arrays for standard `dgCMatrix` inputs with positive integer
  `n_neigh` (falling back to the R implementation otherwise). Standard binary
  NN inputs with nonzero cutoffs avoid materializing the unpruned SNN matrix
  (zero-cutoff and weighted inputs still construct the full SNN matrix); inputs
  with explicit stored zero entries now return a valid pruned matrix instead of
  failing.
- Reused each selected configuration's exact PCA kNN index across
  `get_nn_conn_comps()` and `assess_nn_stability()` inside
  `automatic_stability_assessment()` via a scoped cache cleared on exit.
- Centralized NN/SNN graph construction from precomputed neighbor indices. PCA
  graph stability now builds one neighborhood's graph matrices at a time in the
  main process rather than building all neighborhoods in parallel on workers.
- Changed feature-stability (PCA mode), PCA NN-stability, and final
  clustering-stability scheduling to group jobs into balanced worker chunks
  (contiguous seed chunks in `assess_feature_stability()` and
  `assess_nn_stability()`, strided resolution/seed chunks within bounded
  resolution batches in `assess_clustering_stability()`), cutting PSOCK
  scheduling and result-collection overhead while capping Stage 3 peak
  membership memory to one batch at a time (`1` resolution sequentially,
  `max(ncores, 4L)` in parallel) and advancing progress per completed batch.
- Fused UMAP kNN connected-component counting into the UMAP NN-stability pass
  inside `automatic_stability_assessment(..., include_umap_nn_assessment = TRUE)`
  so the `uwot::umap` + `RANN::nn2` ensemble runs once instead of twice, with a
  pure-R `igraph::components()` fallback on uninitialized source-tree PSOCK
  workers.
- Rewrote `consensus_cluster()` PAC accumulation (`src/calculate_pac.cpp`) to
  maintain packed upper-triangular 32-bit integer co-sampling/co-clustering
  arrays and incremental ambiguity counters rather than allocating and
  rescanning full $n \times n$ matrices at every repetition.
- Rewrote `write_objects()` expression filtering and HDF5 serialization as a
  two-pass bounded-chunk streaming pipeline ($O(\text{chunk\_size} \times n_{\text{cells}})$
  memory) with transactional sibling-directory staging so failed exports never
  leave partial project files.
- Switched Shiny Graph Construction to read only the required `nn_stability`
  child datasets and precompute ordered hover grids/summaries, and vectorized
  Sandbox/Comparison JSI computation via contingency tables with independent
  full marginals.
- Rewrote `src/wilcox.cpp::wilcox_test()` to clear only touched rank-frequency
  slots per gene (`O(n_unique)` instead of `O(max_rank)` per gene), accumulate
  group-1 counts in a single pass with `long double` tie-variance arithmetic,
  and automatically switch to an `O(n log n)` pair-sort path when `max_rank`
  is disproportionately larger than the cell count.
- Replaced per-row `apply(..., rank)` / R loops in `write_objects()` and
  `calculate_markers()` with `matrixStats::rowRanks(..., ties.method = "min")`,
  eliminated quadratic in-loop `rbind()` in `write_objects()` and
  `read_sparse_matrix_from_app()`, vectorized `stats::cutree()` across `k_min:k_max`
  in `consensus_cluster()`, used sparse `Matrix::Diagonal()` projections and
  sparse transition matrices in overlapping and hierarchical ECS, pre-split
  clusters in `marker_overlap()`, and switched
  `get_expression_matrix_from_clustassess_app(..., use_all_genes = FALSE)` and
  the Shiny gene heatmap to selective/batched `rhdf5::h5read()` calls.
- Replaced repeated full-library `utils::installed.packages()` scans in
  `is_package_installed()` with `find.package(..., quiet = TRUE)`.
- Made forced garbage collection in stability workflows opt-in via
  `options(ClustAssess.force_gc = TRUE)`. Avoiding forced pauses can also delay
  memory reclamation; normal R garbage collection remains active.
- Leiden with `leidenbase` (`clustering_algorithm = 6`): a worker reuses the
  igraph and edge weights of the last adjacency matrix it clustered for the
  next clusterings of the same matrix, rather than building them for each
  clustering and start. Each worker keeps a copy of that matrix's data and
  its igraph.

Results are those of 1.2.0, except for the fixes under "Correctness and
robustness" and these implementation effects:

- `merge_partitions()` and `element_consistency()` no longer create R's random
  number state (`.Random.seed`) when none exists while they look for identical
  partitions with numeric labels; 1.2.0 created it in the native code of that
  check. They create it only where two partitions without character labels
  are then compared, as 1.2.0 also did. These functions draw no random numbers.
- Serial similarity matrices no longer warn that `%dopar%` runs sequentially,
  and their errors no longer start with `task 1 failed`.

## API and options

- Added native C-level Leiden clustering via `igraph::cluster_leiden()` as
  `clustering_algorithm = 7` (`"Leiden_igraph"`), supporting `modularity`
  (default) and `CPM` objectives, deterministic multi-start selection, RNG
  state restoration, and `num_iters`/`n_iterations` aliases without Python or
  `reticulate`. Explicit sparse zeros are dropped, symmetric weights are
  preserved once, and directed/asymmetric inputs collapse opposing edges by
  summing weights (with explicit unit weights when unweighted).
- Deprecated `clustering_algorithm = 5` (`"Leiden_matrix"`), emitting a single
  coordinator-level warning per assessment; prefer algorithm `7`
  (`"Leiden_igraph"`) or `6` (`"Leidenbase"`).
- Retired `reshape2` completely (replaced all direct `reshape2::melt()` calls
  with internal helpers `melt_matrix()` and `melt_named_list()`, preserving
  categorical dimnames where required) and reduced direct package `Imports`
  from 32 to 16 non-default packages by moving Shiny app, HDF5, enrichment,
  and Python-Leiden packages to `Suggests` with runtime guards and
  CRAN/Bioconductor install guidance.
- Updated `write_shiny_app.Seurat()` for Seurat v5 split-layer assays (joining
  `^data($|\.)` layers automatically, honoring explicit `metadata`, validating
  >= 2D finite UMAP coordinates and paired `UMAP_1`/`UMAP_2` columns, and
  providing actionable normalization errors when no `data` layer exists).
- Isolated Shiny app session state under
  `session$rootScope()$userData$clustassess_env` (moving fallback state off
  `.GlobalEnv`), removed global `ggplot2::theme_set()` side effects, and
  updated generated `app.R` launchers to initialize each tab module once with
  upfront optional-dependency validation. Existing apps generated with older
  ClustAssess versions remain compatible, but regenerating `app.R` is
  recommended to benefit from the single-initialization tab lifecycle.
- Added `make_pca_matrix_processing()` for explicit exact PCA and optional
  fixed-seed `irlba`-backed approximate PCA. The factory uses the input's rank
  limits and ambient BLAS settings, whereas the default processor caps components
  at half the feature count, with a minimum feature-derived cap of one, and
  controls BLAS threads when `RhpcBLASctl` is available. Exact
  factory processing is therefore not necessarily equivalent to the default.
- Added `compute_umap_embeddings` to `assess_feature_stability()` and
  `automatic_stability_assessment()` so callers can skip feature UMAP output
  when only stability scores are required.
- Added `return_nn_idx` to `assess_nn_stability()` and
  `automatic_stability_assessment()` to reduce result size when stored neighbor
  indices are not needed.
- Added opt-in `return_partition_seeds` to `assess_nn_stability()` to expose
  the existing merged representative's seed and RNG kinds for each UMAP graph
  type and neighbor count, without retaining all embeddings or neighbor matrices.

## Correctness and robustness

- Fixed the writing of the app's expression file (`write_objects()`, used by
  `write_shiny_app()`) for one-gene chunks (both a last block of one gene and
  `chunk_size = 1` when writing `rank_matrix`) and clamped HDF5 `rank_matrix`
  chunk height to `min(chunk_size, nrow(expression_matrix))` so small filtered
  matrices do not trigger chunk-dimension warnings.
- Fixed `SharedObject::unshare()` cleanup calls across feature, graph, and
  clustering stability so the shared object (rather than the unshared input) is
  unshared, including on worker error paths via `on.exit()` / `tryCatch(..., finally = ...)`.
- Migrated `src/optimise_snn.cpp::highest_prune_param_cpp()` from the removed
  `Eigen::MappedSparseMatrix<double>` type to `Eigen::Map<Eigen::SparseMatrix<double> >`
  for Eigen 5.0 (`RcppEigen >= 0.5.0`) compatibility while preserving Eigen 3.3+
  support.
- Fixed four leaked `new[]` heap buffers, 32-bit integer overflow for
  `n1 >= 46,341`, extreme-tie precision drift, zero-variance division by zero,
  and empty-group rank validation in `src/wilcox.cpp::wilcox_test()`.
- Added input/index bounds, integer-value, and per-row duplicate-neighbor
  validation in `getNNmatrix()`, positive-integer validation in
  `get_nn_conn_comps()` and `assess_nn_stability()`, and non-finite weight
  rejection in `get_highest_prune_param()`.
- Fixed `calculate_markers()` and `calculate_markers_shiny()`: subsetted
  `rank_matrix` alongside `expression_matrix` when `avg_expr_threshold_group1 > 0`
  (previously computed Wilcoxon p-values from the wrong genes), validated and
  aligned named `rank_matrix` dimensions and cell indices, switched mean
  helpers to `Matrix::rowSums()` for `dgCMatrix` inputs, and returned typed
  zero-row data frames when no genes pass filtering.
- Fixed mixed, named, hierarchical, and weighted overlapping ECS calculations:
  `numerical_ppr_scores()` now indexes by integer vertex position instead of
  element names (previously yielded all-zero affinity matrices for named cells
  and labeled `hclust` objects), computes per-vertex PPR for weighted
  overlapping clusterings rather than reusing support-only permutations,
  preserves double precision for numeric labels in `create_clustering()`,
  handles zero-sum columns in `make_cielg_overlapping()`, fixes the R >= 4.3
  `&&` crash in `element_agreement()`, allows valid mixed lists in
  `element_consistency()` and `element_sim_matrix()`, symmetrizes
  `element_sim_matrix(..., output_type = "data.frame")`, handles singleton
  inputs, enforces consistent element-name validation across ECS entry points,
  and validates weights in `weighted_element_consistency()` plus direct C++
  guards in `disjointECS()`/`disjointECSaverage()` and batch helpers.
- Fixed complete-linkage `merge_partitions(..., ecs_thresh < 1)` to update both
  triangles of the similarity matrix symmetrically so merges no longer depend
  on input order through stale lower-triangle entries.
- Fixed `n_different_partitions` in `assess_nn_stability()` (PCA and UMAP) to
  report `length(n_neigh$partitions)` instead of the wrapper list length (`2`).
- Aligned explicit `umap_arguments$seed` handling across feature stability,
  connected-component assessment, UMAP graph stability, and UMAP replay so each
  repetition uses its repetition seed consistently.
- Fixed `consensus_cluster()` for `dist_method = "pearson"` (sample-by-sample
  distance via `stats::as.dist(1 - stats::cor(t(x), method = "pearson"))`),
  added input and C++ bounds guards in `consensus_cluster()`,
  `calculate_pac_cpp()`, and `update_connectivity_cpp()`, and updated
  `pac_landscape()` from `dplyr::top_n()` to `dplyr::slice_max()` with integer
  `n_shade` clamping.
- Separated `marker_overlap()`'s empty-set JSI (`0`) from Shiny's
  `jaccard_index()` (`1`) and fixed empty-string cluster matching (`""`).
- Fixed `make_pca_matrix_processing()` when `prcomp(..., tol = ...)` retains
  fewer components than requested, preserved explicit `num_iters` in
  `process_clustering_arguments()`, coerced dense adjacency matrices in
  `leiden_graph()`, ensured default `matrix_processing` resets BLAS threads via
  `on.exit()`, fixed single-`k` `plot_clust_hierarchical()`, fixed
  `plot_feature_per_resolution_stability_boxplot(..., violin_plot = TRUE)`
  unknown-parameter warnings, and fixed a corrupted `ecs_thresh` error message.
- Fixed Seurat, Monocle, and HDF5 conversion helpers: replaced broken
  `methods::as(..., "dgCMatrix")` calls with a `Matrix >= 1.5.0` helper,
  preserved underscore-containing features when assigning `SeuratObject::LayerData()`,
  aligned named metadata and embeddings to expression cell order instead of
  silently overwriting rownames, rejected unshifted negative normalized values
  without `count_matrix`, capped default `RunUMAP` neighbors on small Seurat
  objects, fixed `create_monocle_from_clustassess_app()` 1D HDF5 array
  subsetting and false missing-`k` warnings, and removed global
  `rhdf5::h5closeAll()` from `write_objects()`.
- Fixed Shiny app bugs across `write_shiny_app()`, `write_objects()`,
  `add_metadata()`, and UI/server modules: enforced canonical cell-ID
  validation and alignment across `expression_matrix`, `metadata`, and
  `clustassess_object` (storing verified `cells` in `stability.h5` and
  validating on read); validated `matrix_processing()` custom embedding cell
  alignment upstream in feature/automatic stability; fixed
  `create_monocle_from_clustassess()` to align `metadata_df` before appending
  positional memberships/ECC; enforced atomic Tab 2 -> Tab 4 -> Tab 5
  clustering confirmation so Comparison cannot combine a new UMAP with old
  cluster assignments; made Comparison metadata, masks, plots, markers, and
  enrichment reactively invalidate on data/group changes (including reloading
  legacy `used_genes` matrices and fixing legacy mixed-gene heatmap reads);
  added reactive per-side confirmation and distinct `cluster::`/`meta::` JSI
  identifiers in Sandbox so same-`k` configuration switches and numeric
  metadata names behave accurately; fixed missing-label JSI marginals in both
  Sandbox and Comparison; added on-demand cached discrete palette generation
  (`get_discrete_colours()`) for 5+ clustering methods, logical metadata
  palette normalization, `data.frame` geometric-median handling, and
  `on.exit()` graphics-device cleanup (`with_plot_device()`) across all
  download and legend handlers; validated `chunk_size`,
  `gene_variance_threshold`, resolution HDF5 key collisions, bounded
  `nFeature` scanning for `dgRMatrix`/`DelayedMatrix`, non-interactive EOF
  handling for `prompt_feature_choice`, and missing-UMAP light-app validation;
  replaced `quit()` with `stop()` and added row-count/cell alignment in
  `add_metadata()`; safely serialized quoted app titles and guarded optional
  `styler::style_file()` and `ComplexHeatmap`; defaulted
  `write_shiny_app.Seurat(assay_name = NULL)`; prevented re-running landing
  initialization on Home tab revisits; hid Sandbox in light apps; fixed
  single-step and mixed-step incremental feature stability, `RdYIGn` palette
  typos and margin-click bounds, `groups_highlight` in `color_plot2()`,
  Sandbox scrambled ECC UMAP ordering / color lookup / thresholded gene
  palettes / JSI sources, Comparison overlapping cell annotations, Group 2
  marker ordering for enrichment, `ggplot2 >= 4.0` violin quantiles, violin
  summary-table row indices, gene heatmap zero-variance scaling and filetype
  downloads, and gene fuzzy search JS/observer bugs.
- Enforced finite non-negative whole-number replication-count semantics and
  overflow-checked normalization in `weighted_element_consistency()` (plus
  `freq` validation before the singleton fast path in `merge_partitions()`),
  preserved original gene IDs during named `rank_matrix` alignment and
  non-integer rank normalization in `calculate_markers()`, added full
  parameter/overflow/pointer-tag/`NA`-cut validation in `consensus_cluster()`
  and `src/calculate_pac.cpp`, restored empty-resolution handling and strict
  grid validation in `assess_clustering_stability()`, and switched
  `automatic_stability_assessment()` `save_temp` checkpoints to atomic
  writes with explicit partial-checkpoint tagging and pre-save `"ClustAssess"`
  class assignment.
- Fixed additional scientific, converter, Shiny, and parallel-worker bugs:
  - `get_info_from_clustassess_app()` / `create_seurat_object_from_clustassess_app()`
    now authoritatively overwrite pre-existing `stable_<k>_clusters` / `ecc_<k>`
    metadata columns instead of retaining stale values or creating duplicate columns,
    and verify `stability.h5` cell ordering consistently.
  - `create_monocle_from_clustassess()` now aligns independently named membership
    and ECC vectors by their own cell names; `create_monocle_default()` checks
    for `monocle3` upfront with an accurate installation hint.
  - Power-iteration PPR in overlapping/hierarchical ECS now uses a contraction-scaled
    `L1` convergence bound `(alpha / (1 - alpha)) * ||p_{t+1} - p_t||_1 < 1e-8` on
    a sparse transition matrix and warns/falls back to `prpack` on non-convergence.
  - `merge_partitions()` drops zero-frequency records before merging so unobserved
    partitions cannot become representatives or alter approximate-merge ECC.
  - `marker_overlap()` aligns explicitly named `clustering1`/`clustering2` vectors,
    handles `NA` labels safely, and validates `overlap_type` via `match.arg()`.
  - Centralized strict `>` expression thresholding across Sandbox, Comparison, and
    Feature Stability (and their download handlers) so default threshold `0` no
    longer highlights unexpressed cells in Sandbox, and shared a single finite
    masked color domain across continuous metadata plots, legends, and downloads.
  - Unified PSOCK worker native-library probing (`workers_have_native_clustassess()`)
    and self-contained worker environments (`baseenv()` parent) across Stages 1–3
    and parallel ECS, with sequential fallback when workers cannot load `ClustAssess`.
  - Tightened per-backend Leiden argument routing (rejecting reserved internal
    arguments `edge_weights`/`resolution`/`resolution_parameter`/`random_seed`/`seed`
    and incompatible `partition_type` values for algorithm 7), added Stage 3
    adjacency-matrix square/cell-order validation and safe column alignment,
    normalized `Matrix` (`dgCMatrix`/`dgeMatrix`) handling in `consensus_cluster()`,
    `assess_feature_stability()`, `automatic_stability_assessment()`, and
    `calculate_markers()`, and upgraded `write_objects()` / `write_shiny_app()`
    rollback to `on.exit()` so R interrupts also clean up partial exports.
  - Fixed mixed named/unnamed ECS comparison consistency, all-zero-height
    rescaled dendrogram `0/0` NaN, large-height hierarchical `exp()` overflow
    (via per-element log-sum-exp normalization), strict `alpha` bounds
    (`[1e-6, 1)`), numeric sorting of decimal resolution axes (`0.05 < 0.1`,
    `2 < 10`), duplicate Stage 1 resolution keys, `n_repetitions`/`seed_sequence`/`actual_npcs`
    32-bit bounds (honoring `seed_sequence` overrides across all stages),
    `add_metadata()` >500-category replacement cleanup, full-app 2D UMAP validation
    across top configurations and `feature_stability$embedding_list`, feature-stage
    ECC/membership cell-order validation, explicit sparse-zero dropping in
    `leiden_graph()`, `Matrix` adjacency/embedding normalization across Seurat
    clustering (`1:3`), `parallel_nn2_idx()`, `uwot::umap()`, HDF5 export, and
    Seurat/Monocle converters, strict `RBConfigurationVertexPartition` compatibility
    for algorithm 7 modularity, stale metadata cleanup for unavailable requested
    `k` in Seurat/Monocle converters, unified constant-domain expansion in
    `continuous_color_domain()`, single-stage directory-locked transactional
    publication and SHA-256 content-verified quarantine rollback (native exclusive
    `O_CREAT | O_EXCL` fallback, canonical tilde-expanded absolute paths,
    non-recursive `rmdir` stage cleanup, literal `expand = FALSE` cleanup) across
    `write_objects()`/`write_shiny_app()`, checkpoint non-overwrite
    warning, reserved/duplicate/path-separator (`"cells"`, `"colors"`,
    `"feature_ordering"`, `"feature_stability"`, `"/"`, `"\\"`, `"."`, `".."`)
    and mismatched `features_sets`/`steps` / `n_top_configs` validation,
    `parallel_nn2_idx()` already-shared guard,
    `NA_INTEGER` guards in legacy C++ helpers, registered native routines
    (`useDynLib(ClustAssess, .registration = TRUE)`), and re-enabled external
    Python ECS parity checks when `RETICULATE_PYTHON` is set.
- Fixed `parallel_nn2_idx()` when more workers are registered than rows in
  `embedding` by capping parallel chunks to `nrow(embedding)`.
- Fixed `automatic_stability_assessment()` so `save_temp = FALSE` is respected
  during the connected-components and NN-stability stages, `n_top_configs` is
  capped per feature set rather than carried over across sets, and single-step
  feature sets no longer fail during incremental ranking.
- Fixed integer overflow in `element_sim()` when the cell count times a cluster
  size exceeds the integer range, which could produce negative, infinite, or
  inflated similarity values. The optimized similarity-matrix and threshold
  merging paths also use this corrected calculation.
- Fixed average ECS for partitions whose numeric label ranges contain unused
  values.
- Made flat numeric labels consistent across scalar/per-element ECS, reference
  comparisons with `element_agreement()`, ECC, similarity
  matrices, and partition merging. Fractional,
  negative, large, and precision-sensitive labels retain their equality pattern
  instead of being truncated or rounded through integer/text conversion.
  Internal compact encoding also avoids allocating tables from raw label ranges.
- Flat membership vectors with missing labels (`NA` or `NaN`) now stop with a
  clear error where 1.2.0 failed on them, often by stopping R in native code.
  Where 1.2.0 gave a result, the missing labels are compared as 1.2.0 compared
  them:
  - two vectors of numbers or factors are compared as 1.2.0 compared them in
    native code: a vector whose labels are all missing is one cluster. A
    vector with only some missing labels, and any missing label where
    character labels are compared, stop;
  - `merge_partitions()` with `ecs_thresh = 1`, and `element_consistency()`,
    merge a list with missing labels first as 1.2.0 merged it: in its order
    and with its check, also for the partitions without missing labels
    (character and factor labels through `table()`, where both have a label
    and with the unused levels of a factor; other labels as integers). They
    stop where 1.2.0 failed to compare two of the partitions left. Of these,
    the partitions without missing labels that give the same partition are
    then merged, as without missing labels;
  - a comparison with a hierarchical or overlapping clustering puts the
    element with a missing label in no cluster;
  - `merge_partitions()` and `element_sim_matrix()` accept a list of one such
    partition.

  Vectors of different lengths are not the same partition, which 1.2.0 could
  find for numbers. Empty-string labels remain valid.
- Fixed exact duplicate merging for numeric relabellings whose label ranges
  contain unused values.
- Fixed the `avg_agreement` value of `merge_partitions()` (frequency and
  agreement ordering): after duplicate or threshold merging, it now uses the
  frequencies of the merged partitions. Before, it could use the frequencies of
  the input records, which gave wrong values (for example a low value to a
  partition found in most repetitions) and a wrong order of tied partitions.
  Ordering by agreement, and breaking frequency ties by it, can change.
- `merge_partitions()` with frequency or agreement ordering now gives
  `avg_agreement` 1 when every repetition found the same partition; before,
  that result had no value. An agreement given with the input is kept, and a
  single repetition has no value, as before.
- Fixed exact duplicate merging of factors to ignore unused factor levels.
- Fixed `merge_partitions()` to forward `return_ecs_matrix` and `check_ties`
  through pre-merged and nested partition inputs.
- Fixed `merge_partitions(return_ecs_matrix = TRUE)` so the full returned ECS
  matrix follows partition order after frequency tie-breaking.
- Fixed UMAP argument handling in feature stability, graph stability, and
  connected-component assessment to honor `umap_arguments$n_neighbors` instead
  of silently replacing it with 15. The default remains 15, capped at the cell
  count minus one. Results can change for previously ignored explicit settings.
- Fixed UMAP and PCA graph-stability handling for custom seed sequences and
  repeated neighbor counts; both PCA and UMAP deduplicate `n_neigh_sequence`
  and assess each distinct positive integer neighbor count once.
- Fixed NN-only and SNN-only UMAP graph-stability output names. PCA NN-only
  graph stability (`graph_type = 0`) no longer returns extra `PCA_snn`
  summaries.
- Fixed Leiden worker dependency selection in `assess_clustering_stability()`
  to use `clustering_algorithm` rather than the auxiliary arguments list.
- Fixed Leiden with `leidenbase` (`clustering_algorithm = 6`):
  - its results are named `Leidenbase`; they were stored under `NA`, which the
    Shiny app and `get_clusters_from_clustassess_object()` could not read;
  - it uses Seurat's partition type, `RBConfigurationVertexPartition`
    (modularity with a resolution parameter, on the scale of Louvain), unless
    `clustering_arguments` sets `partition_type`. `leidenbase`'s own default,
    the Constant Potts Model, reads the resolution on another scale and put
    almost every cell in its own cluster at the usual resolutions;
  - `assess_feature_stability()`, `assess_nn_stability()` and the matching
    steps of `automatic_stability_assessment()` accept it, as
    `assess_clustering_stability()` did.
  - with several starts (`num_starts` above 1 in `clustering_arguments`), it
    gives the same partitions for the same seeds. Each start now gets a seed
    drawn from the clustering's seed; it had none, so `leidenbase` seeded it
    from the clock and the partitions changed from run to run. R's random
    number state after the clustering is as before.
- Fixed `assess_feature_stability()` with `graph_reduction_type = "UMAP"`,
  also as a step of `automatic_stability_assessment()`: each repetition's UMAP
  now starts from the seed of that repetition, as in `assess_nn_stability()`.
  It started from R's random number state at that time unless
  `umap_arguments` had a `seed`, so runs on several workers gave other results
  each time. Results change where `umap_arguments` had no `seed`.
- Fixed the point shapes of `plot_k_resolution_corresp()`,
  `plot_k_n_partitions()` and the Shiny app for five or more clustering
  methods or configurations: the fifth had no shape, or the plot failed. The
  shapes repeat after the five filled ones. The app's method filters show
  every method by default, `Leiden_matrix` and `Leidenbase` included.
- Fixed the Shiny app's plot of the number of partitions per number of
  clusters with its legend at small text sizes, which stopped with "figure
  margins too large": its legend row now holds the margins of its plots.
- Fixed the Shiny app's plots with a legend (the plot of the number of
  partitions per number of clusters, the boxplots of the clustering and
  feature stability, and the UMAPs) at large text or legend sizes or on
  narrow screens, which stopped with "figure margins too large" when the
  legend left the plot no room: the legend text is then drawn smaller, or the
  plot without its legend when even a small one does not fit. A UMAP colour
  bar at a small legend size, under its UMAP or on its own, which stopped in
  the same way, now fits. The plots that 1.2.0 drew are drawn as before,
  whatever graphical parameters the caller set. After `par(new = TRUE)`, the
  plots with a legend row are drawn as in 1.2.0, as are the separate colour
  bar and the feature stability plots drawn into one figure of a caller's own
  layout of several figures.
- Fixed `automatic_stability_assessment()` to record the actual embedding
  dimension in `stable_config$n_pcs`, including for custom matrix processors.
- Unified feature-count normalization between feature and automatic assessment,
  fixing cache misses for large double-valued counts and fractional counts.
  Counts below one or above the feature-set size, including infinities, use all
  features before integer conversion; missing counts are omitted. Cache
  fallbacks and single-feature processors receive dimension-preserving
  cells-by-features matrices. Default PCA retains one component for a
  one-feature subset.
- Fixed combined PCA/UMAP graph assessment to merge named summaries without
  corrupting neighbor indices, and to pass clustering arguments to both paths.
  A UMAP winner now rebuilds the final graph from its evaluated representative
  seed and worker RNG kinds, including PSOCK RNG streams. Replay restores the
  caller's RNG state. The seed is recorded as `stable_config$umap_seed`, and the
  graph-building embedding is returned when requested. PCA winners keep PCA
  neighbor indices.
- Feature stability and graph stability (PCA and UMAP, also their counts of
  connected components) now take the results of the repetitions in seed order,
  whatever order the workers finish in. One core and `doParallel` gave this
  order before; with a backend that returns results as they finish, the
  representative partitions and their order, and the merges at a threshold
  below 1, no longer depend on worker timing. The feature-stage UMAPs in
  `feature_stability$embedding_list` stay unchanged; the `umap` of a selected
  configuration can be replaced by the embedding of the winning UMAP graph.
- Made `RhpcBLASctl` and `SharedObject` genuinely optional on default PCA and
  parallel nearest-neighbor paths. Missing packages leave BLAS settings alone
  or use ordinary matrix exports; behavior with the packages installed is retained.
- Exact PCA remains the default. Approximate PCA remains
  opt-in, uses a fixed seed for deterministic matrix processing, and restores
  the caller RNG state.

## Testing and benchmarks

- Added correctness and regression coverage for ECS edge cases, PAC scoring,
  graph construction, matrix processing, automatic stability assessment, final
  clustering stability, and PSOCK worker paths.
- Added benchmark and profiling harnesses for ECS, graph construction, matrix
  processing, automatic stability assessment, and clustering-stability worker
  scaling.
- Added a release-branch comparison benchmark harness with optional function
  tracing, `Rprof`/`Rprofmem` output, and saved results (with MD5) for separate
  parity checks. The harness does not itself compare saved results.
- Added a Linux process-session RSS/PSS sampler so PSOCK memory comparisons
  include the main process and all workers.
- Require testthat 3.2.0 or newer for regression-test binding mocks, and use a
  supported Matrix coercion in clustering test fixtures.

## Documentation

- Added portable `PERFORMANCE.md` and `analysis/bench/README.md` guides with
  correctness boundaries, runtime/memory tradeoffs, validation commands, and
  requirements for comparable measurements.
- Documented downstream UMAP consumers and RNG considerations for stochastic
  steps when optional feature UMAP computation is disabled.
- Updated the pipeline and dimensionality-reduction vignettes for explicit
  UMAP neighbor counts, processor contracts, retained outputs, and actual
  embedding dimensions. Separate dependency/data setup from rendering, clean up
  example worker processes, and fix composite QC figure construction.
- Made real-data benchmark paths explicit caller inputs; excluded raw benchmark
  artifacts from Git and package builds.

# ClustAssess 1.2.0

---

## Updates

- Add subsetting option for the Shiny heatmaps and bubbleplots. The subset is based on already existing metadata columns.
- Use `leidenbase` package for Leiden clustering instead of `leiden` (aligning with Seurat's changes). Algorithm=6 contains the leidenbase implementation, whereas algorithm=4 and 5 are associated with leiden (for matrix and igraph input objects, respectively).
- Minimise redundant calculations of the adjacency matrix in the automatic assessment.
- Add function that calculates the nn2 index in parallel.
- Add an ordering of the points in the metadata shiny plots based on the order of the input subgroups.
- Scale the colour values of gene expression in ShinyApp based on provided cap value.
- Control the number of values shown on the continuous UMAP legend.
- Add option to download multiple genes in separate UMAP files.
- Removes `ggtext` dependency from the package (used in the shiny gene UMAP plots).

## Fixes

- Ensure the expression matrix or embedding has row names. If not, set them to "cell_1", "cell_2", etc.
- Treat the case when enrichment analysis returns no results.
- Sort the group 2 markers for enrichment analysis based on the absolute logfoldchange.
- Discard the metadata columns with too many unique values for visualisation in the Shiny app.
- When creating a Seurat object, the number of PCs is set to the minimum between 30 and half the number of genes. This is to avoid errors when the number of genes is low.

---

# ClustAssess 1.1.0

---

## Updates

- Add barplot with Cell count or percentage of metadata in the Shiny context.
- Add option to combine (split) metadata and dynamically create a new metadata column in the Shiny context.
- Add option to calculate the percentage of cells expressing gene above a threshold in the summary table from the Shiny Violin section.
- Add hierarchical plot that shows the relationship between partitions with different number of clusters.
- Add the option to create the ClustAssess app without the need to run the stability assessment (the light version). If the clustassess parameter is NULL, the app will contain only the 'Comparison' tab. In this case, the user should provide the UMAP coordinates in the metadata dataframe.
- Enable live filtering of the marker genes based on all the columns. The filtered table will be used as input for the enrichment analysis.

## Fixes

- Fix the case in `write_object` when the gene variance filtering leaves the chunk with one or zero genes.
- Stop allowing the user to calculate the ECC or perform the merging to a list with less than two partitions by raising an exception.
- Sort the k values numerically in the `merge_resolutions` function.
- Fix the `qualpalr` colour space parameter in the `add_metadata` function.
