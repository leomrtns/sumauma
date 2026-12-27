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
