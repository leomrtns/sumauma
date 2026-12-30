# Research logbook

Keep durable choices and evidence here. The [handover](developer.md) records the present state and the next experiment. New entries can be organised by question without timestamps.

## Why start with pairwise alignment?

Alignment provides a direct test of whether a change in representation changes residue correspondence. A known pair removes candidate retrieval and clustering as potential sources of error. The small example in the [alignment guide](alignment.md) deliberately changes gap placement while holding the sequences and total identity score fixed. It demonstrates a difference between objectives. Biological accuracy requires independent reference alignments.

The first method used global alignment with explicit affine gap states. All three modes keep this convention. Forbidding a direct switch between opposite gaps means an unfavourable pair cannot simply be replaced by two adjacent gaps. Extending a gap and opening a new gap are separate decisions even when extension costs more than opening. This convention is important when comparing against other software.

## What belongs in the core?

Use a C library and command-line program so precomputed representations remain useful without external aligners or model runtimes. Python provides access to the same implementation and can host optional adapters. Following [Itauba](https://github.com/leomrtns/itauba), [Obuina](https://github.com/leomrtns/obuina) and [phyloSMC](https://github.com/leomrtns/phyloSMC), depend on Curupixá through its public CMake targets. Reuse the streaming sequence reader, recoverable error API and protein transition models. The model output is a probability matrix. Derive log odds explicitly at the specified distance before alignment. Reassess the boundary if a general alignment primitive becomes available upstream.

## Why use one representation at a time?

Amino acids, predicted 3Di and residue embeddings may all derive from the same input sequence. Adding their scores could count correlated information more than once. Separate baselines make it possible to estimate what each contributes. An eventual combined score will need a calibration set and an independent test set. Identity on 3Di symbols is a deliberately simple starting point.

## What has been checked?

For every pair of strings of lengths one to four over a two-letter alphabet, enumerate the permitted global alignments. Across four gap settings, all 3,600 cases returned an admissible path with the maximum enumerated score. This checks the recurrence and traceback for the identity objective, including zero costs and extension costs exceeding opening costs. Synthetic state and vector tests cover case preservation, shared gaps, dimensional consistency, cosine arithmetic and invalid inputs.

A further 3,468 local and semi-global cases compare exact paths, half-open coordinates and batch scores with exhaustive enumeration. They cover identity, asymmetric tables, free flanks and high extension costs. The C and CLI tests also passed under AddressSanitizer and UndefinedBehaviourSanitizer on Linux.

## Globin correspondences

The [four-globin example](alignment.md#globin-example) projects a structural alignment onto six pairs. The pooled results below use global alignment with gap costs 3 and 1, and LG at 0.5 expected substitutions per residue.

| Method | Shared / reference | Recall | Shared / predicted | Precision | Direct agreement with two-step mappings |
| --- | --- | --- | --- | --- | --- |
| Identity | 668 / 827 | 80.8% | 668 / 817 | 81.8% | 1,008 / 1,535 |
| LG | 662 / 827 | 80.0% | 662 / 803 | 82.4% | 999 / 1,499 |

The two objectives have different scales. These comparisons share sequences and sample a single family. Independent pairwise optima often disagree through a third protein. A multiple alignment must resolve those conflicts. The illustrative penalties provide no basis for ranking the methods.

Floating-point ties affect pair counts. With human beta globin and sperm whale myoglobin, two adjacent phenylalanines allow the same substitution and gap scores in different columns. An independent calculation using `log(P / π)` instead of `log(P) − log(π)` changed the pooled LG count by one. The latter expression reproduced all six native LG paths.

## Timing a panel of 1,024 targets

Run `PYTHONPATH=build/python python benchmarks/benchmark.py` after a Release build. Add `--biopython` for the optional Bio.Align comparison. The script generates deterministic inputs, checks scores against traceback and reports the median of three runs. It measures single-process wall time from Python, including conversion and result construction, excluding input generation. The synthetic vector rows reuse a pool of 256 distinct vectors. No model inference is timed.

Results on one Linux x86-64 cloud instance with an AMD EPYC 9V74, GCC 14.2, CPython 3.12 and Curupixá `03ef66d` follow. The previous build used the alignment code from `d296a20`. Baseline and current runs gave the same printed score sums.

| Global workload | Previous traceback | Current traceback | Current batch scores |
| --- | ---: | ---: | ---: |
| 160 letters per sequence | 364 ms | 110 ms | 57 ms |
| 96 positions × 128 coordinates, nested lists | 1,434 ms | 596 ms | 460 ms |
| Same vectors, contiguous float32 | unavailable | unmeasured | 295 ms |

On the same identity inputs, a Python loop calling Biopython 1.89 `PairwiseAligner.score` took 132 ms and produced the same scores. The comparison includes the cost of calling Python once per pair in the loop. It does not isolate native kernel speed. Neither wavefront alignment nor a large database search was timed.

The changes remove repeated case conversion in the inner loop, pack independent dot products for vectorisation and omit traceback when only scores are requested. Encoding the winning state with comparisons reduced full letter traceback from about 215 ms to 110 ms on this panel. A fresh scoring workspace needs a rolling row and input buffers. For these lengths the omitted traceback alone saves 25,921 bytes per active letter comparison. Workspaces retain their largest allocations. Longer vectors, other processors and different sequence distributions need separate measurements.

## Recomputing similarities after a merge

The [greedy experiment](greedy.md) uses the current global alignment score divided by the longer child length. This makes the denominator independent of traceback ties. Using descendant means in place of a consensus letter keeps conflicting observations and downweights sparse columns. Normalising those means again would erase the distinction between an invariant column and one with a single observation. Gaps contribute zero. This convention can also increase a negative dot product towards zero. Its effect on sequence-derived embeddings needs calibration.

Scores between untouched nodes remain valid. The first triangle requires `n(n−1)/2` comparisons. All new parent rows together require `(n−1)(n−2)/2`. This gives `(n−1)²` score evaluations plus `n−1` winning tracebacks. A thousand sequences would still require 998,001 scores. The independent Python oracle enumerates paths and recomputes every pair at each round, averaging over cross-child leaf pairs. Tests compare the order, scores, operations and final projection, including a pair that loses priority once its old neighbour is merged.

Run `python benchmarks/globins.py build/globins4.sto`. The greedy amino acid alignment recovered **692 of 827** structural pairs (83.7% recall) among **838** predicted pairs (82.6% precision). The identity and LG baselines above were unchanged. The 1,629 complete two-step mappings agreed by construction. The merge order was `('GLB5_PETMA',('MYG_PHYCA',('HBB_HUMAN','HBA_HUMAN')));`. These observations measure one family. They establish neither statistical superiority nor the correctness of a biological tree.

## FFT proposals and discrete codes

Run `PYTHONPATH=build/python python benchmarks/benchmark.py --features --biopython`. The following medians of three serial runs include Python conversion and result construction on an AMD EPYC 9V74 with GCC 14.2, CPython 3.12 and Curupixá `84d1355` in a Release build. The existing 1,024-target score sums were unchanged. Letter batch scoring took 55 ms and contiguous float32 vector batch scoring took 268 ms. These are throughput measurements for one query.

For candidate retrieval the script generates 512 pairs of length 160. Each position of the second member has probability 0.2 of replacement by a uniform amino acid, which may be the original one. Sampling 32 distinct 7-mers per sequence gave 513 candidates out of 523,776 pairs and recovered 511 planted pairs in 38 ms. Reducing to six groups recovered all 512 but proposed 20,676 candidates in 60 ms. These timings exclude encoding and downstream verification. The larger candidate set matters when following up with expensive vector alignments.

For local alignment the second input copies 2,048 synthetic vectors of width 128 after 71 unrelated positions, with an insertion halfway through. The cosine offset is 0.25. Three FFT proposals use a minimum overlap of 1,024 and a radius of 16. A signed sketch reduces only the proposal width. The codebook uses 64 centres fitted on the first 512 query rows in 16 ms, excluded from the times below. The code path includes encoding both inputs.

| Search | 8 inserted positions | Full pairs retained | 96 inserted positions | Full pairs retained |
| --- | ---: | ---: | ---: | ---: |
| Full cosine | 114.2 ms | 2,048 | 104.9 ms | 2,048 |
| FFT, width 128 | 29.6 ms | 2,048 | 26.2 ms | 1,024 |
| FFT, width 16 | 17.3 ms | 2,048 | 18.5 ms | 1,024 |
| FFT, width 16, bridge 128 | 19.8 ms | 2,048 | 17.5 ms | 2,048 |
| Discrete codes | 54.8 ms | 2,048 | 53.5 ms | 2,048 |

Separate bands could not span the longer insertion. Grouping peaks within 128 positions allowed the path to cross both diagonals. For the longer case, unrestricted traceback took 4,540,584 bytes and one radius-16 trace took 67,617 bytes. A bridged group spanning 96 positions needs a width of 129. These figures exclude matrices, score rows, FFT scratch and Python objects. The sequences deliberately share exact vectors. Path retention can change markedly with divergence, repeated domains and code boundaries.

A second diagnostic used synthetic noisy letter features on the four real globins. Using the same offset of 0.5 for the peak ranking and local scores initially favoured small terminal overlaps. None of the six local paths survived. With an unshifted FFT sum and a minimum overlap of half the shorter length, five of six exact paths survived (44 of 48 pairs). Discrete codes retained one of six paths (19 pairs). This motivated independent offsets and an explicit minimum overlap. These are development observations on synthetic inputs. Test the settings independently on real model outputs.

## Model and storage checks

The [store](store.md) round-trip tests exercise identifier lookup, cross-language agreement, source sequences, optional state tracks, checksums and incomplete writes. The optional inference tests check residue mapping and special tokens. Separate CPU runs with small randomly initialised ESM and T5 networks used the Transformers implementations, intermediate and final layers, constrained decoding and the globin inputs. The pretrained checkpoints could not be fetched from this environment. No biological performance is inferred from random model weights.

## Can Curupixá replace the private FFT?

Curupixá [`cae3de5`](https://github.com/leomrtns/curupixa/tree/cae3de50166f186f309c66209a2f6d45f7e893b8) exposes `crpx_cross_correlate` with the same lag convention. In a temporary copy of Sumaúma `4f685b2`, pass the two unit-row matrices to this routine with a null workspace and read lag `k` from index `m−1+k`, where `m` is the first length. Keep score clipping, overlap correction, ranking and suppression unchanged. All seven CTest suites passed on the baseline and the trial build. The trial also checked every lag against direct summation for additional shapes (17, 29, 3), (100, 23, 8) and (33, 65, 1). These exercise the FFT beyond the direct-summation thresholds.

For a separate check, fill contiguous double matrices in row order with successive draws from Python 3.12 `Random(26).uniform(-1, 1)`, first input then second, for shapes (11, 13, 16), (144, 153, 16), (2048, 2215, 16) and (2048, 2215, 128) in order. Across 8,843 lags, the maximum absolute change in cosine sum was 4.45 × 10⁻¹⁶ or less. The top three lags agreed for each pair. Timing varied by shape. This supports a compatibility trial, with no general speed or energy claim. This trial preceded the migration described below.

## What transfers from Bayesian imaging?

[Bayesian Anything Model](https://bayesian-anything-model.github.io/) learns to sample possible latent images given an observation, an instrument operator and a noise level. The [paper](https://arxiv.org/abs/2609.39660v1) concerns imaging inverse problems. The transferable idea is to specify how information was lost and quantify uncertainty in reconstructions. A learned image prior has no established validity for homologous residues or Raman spectra.

In alignment, many paths can explain the same observations. Begin with explicit transition and emission probabilities and sum over paths in a pair hidden Markov model. A cosine score or a softmax over greedy merge scores alone supplies no calibrated posterior. For Raman data a small learned spectral basis with a Gaussian prior on coefficients and a calibrated linear instrument model permits direct conditional means and covariances. Test the noise assumption on replicates and report failures under instrument changes. Narrow bands or strong smoothing can hide uncertainty by excluding real alternatives.

## Adoption of current Curupixá APIs

The implementation uses upstream `ed2d5fa2401c7949c4badfae1a42c54c36e7d6a9`. FFT, PCA, spherical centroids, minimisers and paired-count scores use public Core APIs. Sumaúma retains normalisation, overlap correction and band proposals. Protein model construction, transitions and SVD use current names.

Global vector and local alignment use upstream affine modes. Global letters retain the specialised kernel after a controlled benchmark of 256 targets, five repeats, GCC 14.2 Release and CPython 3.12. Retained traceback and scoring took 48.2 and 24.0 ms. Forced upstream separated global byte-table mode took 228.2 and 194.8 ms. Both produced score sum −25,543. Of 256 paths, 67 differed at ties. AAB against A with gap costs 1/1 scored zero with MDD versus DMD. The measured specialisation is retained.

Semi-global compatibility also matters. A against B with match 2, mismatch −5 and gaps 1/1 gives D and −1 in upstream FIT_SEPARATED, fitting an empty target interval. Sumaúma gives M and −5. No silent convention change was made.

## Four profile methods and structural summaries

The [profile guide](greedy.md#observations) records ten held-out simulated histories and HMMER/FoldMason comparisons. Refinement increased true pair recovery but reduced true-split recovery in the pooled simulations. In the FoldMason amino-acid example it improved its own score while reducing reference agreement. Evaluate alignment quality and topology independently.

Coordinate summaries use Kabsch rigid least squares through Curupixá SVD, retaining occupied means, fractions and trace variance along merge paths and rejecting rank-deficient fits. An average of aligned observed coordinates is descriptive. It has no evolutionary structure model or guarantee of foldability.

## Cheap operator-conditioned inference

Pair-HMM inference marginalises alignments and reuses Curupixá protein transitions at a supplied branch length. This is established probabilistic alignment, independent of BAM. The Gaussian inverse reuses a prepared gain for a known operator and noise and draws a joint posterior by affine transport of standard normals. A learned PCA basis reduces dimension. Conditional uncertainty excludes basis-fitting error and discarded components.

The [Raman experiment](models.md#raman-registration) fixes rank three with eight training acquisitions and four test acquisitions. The training mean beat the learned inverse, and conditional intervals undercovered the known test signal after simulated degradation. These failures are retained alongside the favourable smooth-basis example. The CC0 spectra and image are fetched on request. No energy or general accuracy claim is made.

## Development guidance and dependency reproducibility

Default FetchContent builds now select Curupixá `ed2d5fa2401c7949c4badfae1a42c54c36e7d6a9`, the revision used for version 0.4.0. `SUMAUMA_CURUPIXA_REF=origin/main` enables an explicit upstream comparison. Inspecting current upstream before development remains required. CMake documents its shallow Git option for branch and tag references. FetchContent therefore uses a full clone when selecting the tested commit hash. Existing source, installed-package and parent-target overrides are preserved. A fresh default build passed all eleven CTest suites. Explicit upstream selection and local-source and installed-package configuration were checked, alongside the installed C consumer.

Experimental methods can begin directly in C or Python, with validation appropriate to their assumptions. Neither a Python prototype nor a duplicate implementation is required before writing C. Documentation retains a mandatory shallow tree. Code can follow a balanced directed acyclic dependency graph with coherent responsibilities and explicit interfaces. Broad objectives may be grouped into sections and completed through reviewable changes. The handover preserves remaining ideas and next actions without imposing a fixed number of objectives per session.

## Branch-length-aware simulation

The new experimental [simulator](simulation.md) separates finite-state substitution, evolutionary block indels and observation deletion. Curupixá main was inspected before changes and still matched the pinned `ed2d5fa2401c7949c4badfae1a42c54c36e7d6a9`. Its public generator-copy and rooted Newick APIs supply model parameters and validated tree records. The event engine is Python, without a neural runtime or NumPy. Numerical labels are finite categories. Continuous-vector evolutionary models remain a separate proposal.

Uniformisation with ν = max_i(−Q_ii) gives proposal matrix I + Q/ν. Combining its νL rate with the insertion and deletion rates and restarting the exponential clock after each event implements the declared homogeneous continuous-time process. Only genuine state changes are recorded, although self proposals count towards the event resource bound. This avoids branchwise endpoint sampling that would lose substitution event histories.

The deletion boundary convention matters for matching INDELible. A proposed length k has L + k − 1 overlapping starts, including left and right overhangs. The total event rate is μ(L + E[K_D] − 1) for positive L. Each extant site lies in exactly k such starts. Its deletion hazard is therefore β = μE[K_D], including boundary sites. For insertions define α = λE[K_I]. The expected instantaneous length drift is (α − β)L + α. Thus E[L(t)] = L(0)exp((α − β)t) + α(exp((α − β)t) − 1)/(α − β), with limit L(0) + αt when α = β. The expected surviving fraction of root sites is exp(−βt). These identities also hold at empty length, where deletion cannot remove any sites and insertions can restart the sequence. Sampling deletion lengths from p_D without weighting their available starts would violate these identities near boundaries.

Tests independently replay histories and check homology ordering, zero branches, masking independence, reproducibility, invalid trees and generators, empty sequences and limits. JC69, equal-rate twenty-state and nonreversible two-state transition probabilities have analytical checks. A 40,000-site WAG sample checks the full joint state table against Curupixá transitions. Four indel regimes each use 360 independent replicates to check mean length and root survival. These tests detect errors in the implementation, without establishing biological adequacy.

The external reference is INDELible 1.03 from the Matsen-group fork at `658b700f4abcdae129ec305f35617f6af7343702`. It was compiled with GCC 14.2.0 using `-O3 -DNDEBUG -std=c++11`, as reproduced in the [guide](simulation.md#external-validation-and-timing). The executable SHA-256 was `c0c78d988f883b3d821052eeda1a1f5c42e5c11e5296f0358ed22fbb4abfabb0`. The local engine used CPython 3.12. Both ran serially on a Linux x86-64 cloud machine reporting AMD EPYC 9V74. Timings were single batch observations without affinity control, and no energy was measured. The reference's own GPL code was built outside this repository. No source implementation or binary is distributed here.

The fixed cases used tip times (0.05, 0.1) and (0.6, 1.0) without indels, (0.4, 0.7) with singleton insertions or deletions at rate 0.12, and (0.2, 0.35) with insertion 0.08 and deletion 0.10 under JC69 or WAG. Block lengths were geometric with requested mean 3, conditioned on 1–20. The benchmark writes an INDELible USER law from the same probabilities. A 300-replicate pilot at root length 200 passed with maximum absolute standardised mean difference 3.27. The following two larger runs used 1,000 independent families per case, root lengths 200 and 20, and base seeds 23091 and 90183. Local replicate seeds are base + 100000 × case index + replicate index. External seeds are base + case index. These are independent draws, without an expectation of identical histories.

| Case | Root length 200 local / external wall seconds | Largest absolute mean discrepancy in combined SE | Root length 20 local / external wall seconds | Largest absolute mean discrepancy in combined SE |
| --- | --- | --- | --- | --- |
| JC69 short | 0.635 / 0.316 | 0.699 | 0.123 / 0.115 | 1.226 |
| JC69 long | 1.803 / 0.265 | 0.859 | 0.226 / 0.215 | 0.469 |
| Singleton insertions | 1.700 / 0.315 | 1.051 | 0.262 / 0.216 | 1.760 |
| Singleton deletions | 1.586 / 0.216 | 2.276 | 0.195 / 0.215 | 1.801 |
| JC69 blocks | 1.157 / 0.216 | 1.081 | 0.188 / 0.215 | 1.549 |
| WAG blocks | 1.526 / 0.718 | 1.621 | 0.300 / 0.317 | 1.650 |

Each statistic compares independent-family means using the square root of the sum of their squared standard errors. The predeclared 4.5 combined-SE diagnostic passed for all statistics in both runs. The largest empirical two-sample CDF distance was 0.053. Metrics cover lengths, root survival, inherited-site mismatches, inserted sites, shared sites and alignment width. CDF distances are descriptive, and these multiple mean checks are diagnostics rather than formal distributional equivalence tests. For JC69 blocks at root length 200, mean tip-A lengths were 197.176 locally, 197.680 externally and 197.667 analytically. The corresponding short-sequence values were 19.690, 19.794 and 19.809. Agreement on the shorter case also exercises boundary overhangs more frequently relative to sequence length.

Local times include simulation and metric extraction without file output. External times include reference file output but exclude parsing. The Python engine was usually slower even under this asymmetric accounting. No general speed ranking follows from these batches. Full retained histories, list edits and linear anchor searches limit scale. The reproducible script emits machine-readable results and all reference controls to the chosen build directory. The summary and regeneration commands live here and in the guide so the evidence remains discoverable after that directory is removed.

Next use the new histories for a controlled greedy profile comparison, preserving the older Bernoulli experiment as frozen evidence. Keep alignment recovery and split recovery separate. Extend validation to deeper trees and additional laws before claiming broader model coverage. Rooted triplets join unrooted quartets on the roadmap. A triplet method must declare its rooting information, and incompatible local trees do not alone establish reticulation.

Verification passed all twelve CTest suites in static and shared builds. The core-only build passed its eleven suites, with simulator checks explicitly skipped because its required Curupixá component was omitted. A clean installed wheel passed 69 Python tests with two optional checks skipped, and its command-line simulator produced a WAG family with indels and missing data. Strict C17 warning checks passed for the native binding.

## Evaluation layout and provenance

Evaluation entry points moved from `examples/` to `benchmarks/` without changing scientific costs, random seeds or frozen results. Small API demonstrations and paired fixtures remain examples. Globin and Raman download pins moved into one catalogue and now use streamed checksum verification with accepted payloads published only after verification. Cached inputs retain sidecar provenance. The optional run recorder adds exact commands, source and executable identities, input fingerprints, logs and whole-workflow measurements, with explicit memory scope and missing-platform limitations. These measurements must not be mixed with earlier kernel timings. The [data guide](data.md) documents ownership, uncertainty in underlying globin redistribution terms and current scaling limits.

The citation had version 0.4.0 while both build declarations used 0.5.0. CMake is now the single editable source, Python packaging derives its metadata, and the citation is synchronised at 0.5.0 with UTF-8 naming. Its unverified release date was removed. A release helper preserves author metadata and requires an explicit actual date when recording a release. CI validates the CFF schema and consistency. Historical software and binary-format versions are unchanged.

Verification passed thirteen CTest suites in both static and shared builds, the installed C consumer and 73 installed-wheel Python tests with two optional checks skipped. The optional Raman I/O checks also passed in an environment with NumPy and h5py. Small runs of all five moved workflows completed through the provenance runner, including real globin and Raman input verification. New tests cover failed workflow reporting, cache corruption, rejected downloads, offline reuse and release-metadata synchronisation. Source-archive packaging was checked separately so version derivation does not depend on Git metadata.
