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

Run `PYTHONPATH=build/python python examples/benchmark.py` after a Release build. Add `--biopython` for the optional Bio.Align comparison. The script generates deterministic inputs, checks scores against traceback and reports the median of three runs. It measures single-process wall time from Python, including conversion and result construction, excluding input generation. The synthetic vector rows reuse a pool of 256 distinct vectors. No model inference is timed.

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

Run `python examples/globins.py build/globins4.sto`. The greedy amino acid alignment recovered **692 of 827** structural pairs (83.7% recall) among **838** predicted pairs (82.6% precision). The identity and LG baselines above were unchanged. The 1,629 complete two-step mappings agreed by construction. The merge order was `('GLB5_PETMA',('MYG_PHYCA',('HBB_HUMAN','HBA_HUMAN')));`. These observations measure one family. They establish neither statistical superiority nor the correctness of a biological tree.

## FFT proposals and discrete codes

Run `PYTHONPATH=build/python python examples/benchmark.py --features --biopython`. The following medians of three serial runs include Python conversion and result construction on an AMD EPYC 9V74 with GCC 14.2, CPython 3.12 and Curupixá `84d1355` in a Release build. The existing 1,024-target score sums were unchanged. Letter batch scoring took 55 ms and contiguous float32 vector batch scoring took 268 ms. These are throughput measurements for one query.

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
