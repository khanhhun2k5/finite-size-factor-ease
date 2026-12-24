# Graph Report - Finite-Size Factor EASE  (2026-12-24)

## Corpus Check
- 89 files · ~78,675 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 54 file(s) not represented in the graph (top: .csv 34, .tex 11, .bib 2)
- WARNING: 54 of 143 files seen (38%) have no supported extractor and are missing from this graph entirely. It may look complete while representing only part of the codebase.

## Summary
- Source revision: `315434a`
- 436 nodes · 1058 edges · 38 communities (21 shown, 17 thin omitted)
- Extraction: 88% EXTRACTED · 12% INFERRED · 0% AMBIGUOUS · INFERRED: 128 edges (avg confidence: 0.92)
- Token cost: semantic usage unavailable

## Community Hubs (Navigation)
- Shared simulation utilities
- FEASE design and results
- Tail dependence kernels
- Crossover models and tests
- Figures and reporting
- Real factor comparison
- Data and experiment pipeline
- Data storytelling guide
- EASE and archived proofs
- Manuscript and robustness checks
- Original EASE method
- Archived experiment design
- Leave-one-out and direction sensitivity
- Python dependencies
- Finite-size crossover theory
- Heterogeneous factor loadings
- Directional signal and EASE
- HOSE factor comparison
- Manuscript drafts and correspondence
- Directional power calibration
- Checkpoint recovery tests
- Independent shock benchmarks
- Population PCA scaling
- Past-only factor validation
- Ancestral order preservation
- Within-sector permutation tests
- Bootstrap uncertainty intervals
- Stock universe sensitivity
- Financial network benchmarks
- Finite-sample EASE sensitivity
- Destination loading sensitivity
- Tail-Granger null diagnostics
- Tail inference calibration
- Autoencoder and PCA comparison
- Manuscript email icon

## God Nodes (most connected - your core abstractions)
1. `generator()` - 25 edges
2. `tail_count()` - 22 edges
3. `run_parallel()` - 22 edges
4. `Timer` - 19 edges
5. `save_summary()` - 18 edges
6. `save_table()` - 17 edges
7. `main()` - 15 edges
8. `main()` - 14 edges
9. `load_panels()` - 14 edges
10. `LimitCurve` - 14 edges

## Surprising Connections (you probably didn't know these)
- `E1 data collapse` --semantically_similar_to--> `Finite-size crossover theorem`  [INFERRED] [semantically similar]
  manuscript/backup_2026-12-23_truoc_khi_ha_dinh_ly_1/thiet_ke_thuc_nghiem.md → manuscript/main.pdf
- `E3 directional washout` --semantically_similar_to--> `Fixed-dimensional residual saturation`  [INFERRED] [semantically similar]
  manuscript/backup_2026-12-23_truoc_khi_ha_dinh_ly_1/thiet_ke_thuc_nghiem.md → manuscript/main.pdf
- `E4 internal versus external factors` --semantically_similar_to--> `Vietnamese equity panels`  [INFERRED] [semantically similar]
  manuscript/backup_2026-12-23_truoc_khi_ha_dinh_ly_1/thiet_ke_thuc_nghiem.md → manuscript/main.pdf
- `E7 sector benchmarks` --semantically_similar_to--> `Within-sector residual extremal dependence`  [INFERRED] [semantically similar]
  manuscript/backup_2026-12-23_truoc_khi_ha_dinh_ly_1/thiet_ke_thuc_nghiem.md → manuscript/main.pdf
- `E5 common-volatility control PNG` --semantically_similar_to--> `E5 common-volatility control PDF`  [INFERRED] [semantically similar]
  FEASE/report/figure/figure_5_common_volatility.png → FEASE/report/figure/figure_5_common_volatility.pdf

## Import Cycles
- None detected.

## Communities (38 total, 17 thin omitted)

### Community 0 - "Shared simulation utilities"
Cohesion: 0.12
Nodes (45): main(), design(), main(), replicate(), summarize(), main(), dispersion(), log_volatility() (+37 more)

### Community 1 - "FEASE design and results"
Cohesion: 0.05
Nodes (59): Simulation compared with G(lambda), E1 curve collapse (PDF), E1 curve collapse (plot), Alignment by the scaling ratio, Separate curves by tail probability, Simulation compared with G(lambda) (visual), Alignment by the scaling ratio (visual), Separate curves by tail probability (visual) (+51 more)

### Community 2 - "Tail dependence kernels"
Cohesion: 0.19
Nodes (31): draw_graph(), large_sample_psi(), leading_score(), regress_out(), replicate(), residual_panels(), score_psi(), student() (+23 more)

### Community 3 - "Crossover models and tests"
Cohesion: 0.11
Nodes (17): conditional_response(), estimate_point(), locate_threshold(), proposal_sample(), source_weights(), LimitCurve, panel(), reference_psi() (+9 more)

### Community 4 - "Figures and reporting"
Cohesion: 0.19
Nodes (20): collapse(), common_volatility(), dimension(), direction(), direction_axis(), direction_grid(), direction_power(), heterogeneous() (+12 more)

### Community 5 - "Real factor comparison"
Cohesion: 0.23
Nodes (17): bootstrap_task(), calibrate(), deltas(), draw_subset(), draw_subsets(), evaluate(), external_score(), main() (+9 more)

### Community 6 - "Data and experiment pipeline"
Cohesion: 0.19
Nodes (10): main(), save_json(), add_returns(), build_panels(), garch_filter(), panel_fingerprint(), read_metadata(), read_prices() (+2 more)

### Community 7 - "Data storytelling guide"
Cohesion: 0.12
Nodes (19): Advanced visualization catalog, Analytical application types, Analytical dashboard, Audience-tailored data narrative, Dashboard anatomy and navigation, Dashboard information hierarchy, Graph matrix small multiples, Guide to Becoming a Data Storyteller (+11 more)

### Community 8 - "EASE and archived proofs"
Cohesion: 0.16
Nodes (15): Finite-size crossover numbered theorem 2, Shared-source formula numbered theorem 1, Symmetric exposure ordering numbered proposition 2, Unabridged manuscript draft, Finite-size crossover numbered theorem 2, Manuscript before result renumbering, Shared-source formula numbered theorem 1, Symmetric exposure ordering numbered proposition 2 (+7 more)

### Community 9 - "Manuscript and robustness checks"
Cohesion: 0.15
Nodes (15): Archived supplementary figures, Delayed-factor and calibration figures, Destination-loading finite-threshold response, Paired factor-comparison intervals, PNJ edge deletion audit, Finite-Size Effects of Factor Removal on Extremal Dependence in Financial Networks, Delayed-factor no-crosslag null, Financial risk network benchmarks (+7 more)

### Community 10 - "Original EASE method"
Cohesion: 0.16
Nodes (15): Causal Discovery in Heavy-Tailed Models, Causal topological order, causalXtreme R package, Comparable regular variation, Empirical tail-rank estimator, Extremal Ancestral Search, Fixed-dimension EASE consistency, Heavy-tailed linear structural causal model (+7 more)

### Community 11 - "Archived experiment design"
Cohesion: 0.18
Nodes (13): Archived FEASE experimental design, E1 data collapse, E2 heterogeneous loadings, E4 internal versus external factors, E5 common volatility control, E7 sector benchmarks, E8 basket composition, Daily price limit clipping (+5 more)

### Community 12 - "Leave-one-out and direction sensitivity"
Cohesion: 0.18
Nodes (11): E1 internal LOO finite-size collapse PDF, E1 internal LOO finite-size collapse PNG, LOO dimension-dependent tail curves, LOO scaling-ratio curve collapse, E3 single-edge direction sensitivity PDF, E3 single-edge direction sensitivity PNG, Single-edge mean asymmetry, Single-edge reversal frequency (+3 more)

### Community 13 - "Python dependencies"
Cohesion: 0.22
Nodes (9): arch, FEASE pinned Python dependencies, joblib, matplotlib, numba, numpy, pandas, pytest (+1 more)

### Community 14 - "Finite-size crossover theory"
Cohesion: 0.28
Nodes (9): E3 directional washout, Finite-size study highlights, Finite-size crossover theorem, Fixed-dimensional residual saturation, Noncommuting threshold and dimension limits, Pareto overshoot limit, Population covariance-PCA residuals, Rare-event importance sampling (+1 more)

### Community 15 - "Heterogeneous factor loadings"
Cohesion: 0.36
Nodes (8): Prediction errors and slopes by group size, Known factor loadings, E2 observed versus predicted tail dependence (PDF), PCA-estimated factor loadings, E2 observed versus predicted tail dependence (plot), Prediction errors and slopes by group size (visual), Known factor loadings (visual), PCA-estimated factor loadings (visual)

### Community 16 - "Directional signal and EASE"
Cohesion: 0.36
Nodes (8): Fraction of ancestor pairs reversed by EASE, Mean directional difference on true edges, E3 directional signal and reversed EASE orders (PDF), E3 directional signal and reversed EASE orders (plot), Comparison of three tail fractions, Fraction of ancestor pairs reversed by EASE (visual), Mean directional difference on true edges (visual), Comparison of three tail fractions (visual)

### Community 17 - "HOSE factor comparison"
Cohesion: 0.36
Nodes (8): Independent-shock benchmark and 95% HOSE intervals, Internal versus external PCA, Internal LOO versus external mean, HOSE factor-removal comparison (PDF), HOSE factor-removal comparison (plot), Independent-shock benchmark and 95% HOSE intervals (visual), Internal versus external PCA (visual), Internal LOO versus external mean (visual)

### Community 18 - "Manuscript drafts and correspondence"
Cohesion: 0.25
Nodes (8): Physica A cover letter, Physica A cover letter, Finite-size crossover numbered theorem 2, Manuscript before coefficient attribution edits, Shared-source formula numbered theorem 1, Symmetric exposure ordering numbered proposition 2, Physica A cover letter, Physica A cover letter

### Community 19 - "Directional power calibration"
Cohesion: 0.29
Nodes (7): E6 directional test power PDF, E6 directional test power PNG, HOSE asymmetry and interval scale, Max-T power per true edge, E6 directional power, GARCH standardized innovations, Pairwise tail asymmetry tests

### Community 20 - "Checkpoint recovery tests"
Cohesion: 0.47
Nodes (4): folder(), square(), test_damaged_checkpoint_is_rejected(), test_resume_with_other_worker_count_keeps_results()

## Knowledge Gaps
- **91 isolated node(s):** `arch`, `joblib`, `matplotlib`, `numba`, `numpy` (+86 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 109 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **17 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `E1 internal LOO finite-size collapse PDF` connect `Leave-one-out and direction sensitivity` to `Crossover models and tests`, `Figures and reporting`, `Finite-size crossover theory`?**
  _High betweenness centrality (0.151) - this node is a cross-community bridge._
- **What connects `arch`, `joblib`, `matplotlib` to the rest of the system?**
  _91 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `Shared simulation utilities` be split into smaller, more focused modules?**
  _Cohesion score 0.11725550435227855 - nodes in this community are weakly interconnected._
- **Why does `Finite-size crossover theorem` connect `Finite-size crossover theory` to `EASE and archived proofs`, `Manuscript and robustness checks`, `Archived experiment design`, `Leave-one-out and direction sensitivity`, `Manuscript drafts and correspondence`?**
  _High betweenness centrality (0.097) - this node is a cross-community bridge._
- **Should `FEASE design and results` be split into smaller, more focused modules?**
  _Cohesion score 0.05493863237872589 - nodes in this community are weakly interconnected._
- **Why does `collapse()` connect `Figures and reporting` to `FEASE design and results`, `Tail dependence kernels`, `Crossover models and tests`, `Leave-one-out and direction sensitivity`?**
  _High betweenness centrality (0.088) - this node is a cross-community bridge._
- **Should `Crossover models and tests` be split into smaller, more focused modules?**
  _Cohesion score 0.1053763440860215 - nodes in this community are weakly interconnected._

## Token accounting

AST extraction used no model tokens. The agent interface did not expose token usage for semantic extraction, so its actual token cost is unavailable. A zero in the cost file denotes unavailable tracking for this run.

## Graph integrity

- dangling endpoint edges: 215
- undirected same endpoint collapsed edges: 58
