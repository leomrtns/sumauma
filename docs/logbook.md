# Research logbook

Keep durable choices and evidence here. The [handover](developer.md) records the present state and the next experiment. New entries can be organised by question without timestamps.

## Why start with pairwise alignment?

Alignment provides a direct test of whether a change in representation changes residue correspondence. A known pair removes candidate retrieval and clustering as potential sources of error. The small example in the [alignment guide](alignment.md) deliberately changes gap placement while holding the sequences and total identity score fixed. It demonstrates a difference between objectives. Biological accuracy requires independent reference alignments.

The initial method is global with explicit affine gap states. Forbidding a direct switch between opposite gaps means an unfavourable pair cannot simply be replaced by two adjacent gaps. Extending a gap and opening a new gap are separate decisions even when extension costs more than opening. This convention is important when comparing against other software.

## What belongs in the core?

Use a C library and command-line program so precomputed representations remain useful without external aligners or model runtimes. Python provides access to the same implementation and can host optional adapters. Following [Itauba](https://github.com/leomrtns/itauba), [Obuina](https://github.com/leomrtns/obuina) and [phyloSMC](https://github.com/leomrtns/phyloSMC), depend on Curupixá through its public CMake targets. Reuse the streaming sequence reader and recoverable error API. Reassess the boundary if a general alignment primitive becomes available upstream.

## Why use one representation at a time?

Amino acids, predicted 3Di and residue embeddings may all derive from the same input sequence. Adding their scores could count correlated information more than once. Separate baselines make it possible to estimate what each contributes. An eventual combined score will need a calibration set and an independent test set. Identity on 3Di symbols is a deliberately simple starting point.

## What has been checked?

For every pair of strings of lengths one to four over a two-letter alphabet, enumerate the permitted global alignments. Across four gap settings, all 3,600 cases returned an admissible path with the maximum enumerated score. This checks the recurrence and traceback for the identity objective, including zero costs and extension costs exceeding opening costs. Synthetic state and vector tests cover case preservation, shared gaps, dimensional consistency, cosine arithmetic and invalid inputs. No benchmark on biological reference pairs has been run.
