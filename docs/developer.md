# Handover and roadmap

## Current state

The C engine computes global, local and semi-global paths and one-to-many scores. It operates on symbols, 3Di states and arbitrary sequences of vectors. The CPU implementation is serial. The [alignment guide](alignment.md) documents the supported representations, gap convention and examples. The [build guide](README.md) covers the installation modes. Read the [research logbook](logbook.md) before revisiting design decisions.

- Start in [alignment.h](../include/sumauma/alignment.h) and [alignment.c](../src/alignment.c). Curupixá supplies FASTA input and evolutionary models. The Python extension copies arrays and releases the interpreter lock for the C computation.
- [Greedy multiple alignment](greedy.md) scores all active pairs, caches unaffected similarities and computes each new parent's profile. [The independent reference](../tests/test_greedy.py) rescores every pair using the original descendant observations.
- [Features](features.md) covers FFT offsets, restricted local alignments, codebooks, reduced alphabets and candidate retrieval. [Stores](store.md) provide the common file format. [Models](models.md) describes the optional ESM-2 and ProstT5 adapters.
- [Native tests](../tests/test_alignment.c) exercise the C contract. [CLI tests](../tests/cli.cmake) cover FASTA pairing and failure cases. [Python tests](../tests/test_python.py) include exhaustive checks of short alignments and all three boundary conventions.
- Keep [genefam-dist](https://github.com/leomrtns/genefam-dist) operational independently. Its existing OMA script uses paired amino acid and 3Di FASTA files, Foldseek and FoldMason. The paired examples here exercise the file convention. They do not validate a full downstream analysis.

### Next experiment

Run the [globin example](alignment.md#stored-residue-vectors) with pretrained ESM-2 8M weights, then a larger checkpoint and ProstT5. The model host returned HTTP 403 during development. Real encoder and decoder classes were exercised with small randomly initialised networks. Keep the resolved revisions, layers, preprocessing and source of any 3Di states. Compare full paths, FFT proposals, quantised alignments and the greedy tree. The four globins check mechanics. Use held-out families to assess accuracy.

For the greedy experiment, compare with a fixed guide tree using the same profile scoring and gaps. Measure structural alignment accuracy and recovery of known splits separately. The merge tree has no statistical rooting or branch lengths. Compare retaining all columns with pruning weakly occupied ancestral columns while retaining their descendant coordinates. Test how much candidate screening changes early merges before using it for large families.

Study the distribution of cosine similarities between unrelated residues. Select the cosine offset and gap penalties on independent data before comparing local alignments against evolutionary tables. Evaluate whether contextual information recovers pairs missed by those tables. Check performance with [the benchmark](../examples/benchmark.py) before changing storage or arithmetic.

## Research roadmap

These are proposals. Revise the order in light of evidence and record the reasons in the logbook.

### Alignment and representation inputs

The store uses a fixed width and one row per residue. Measure cold and warm indexed reads against array archives. Investigate long-input chunking and interval metadata only with explicit tests of token boundaries, context loss and reconstruction of source coordinates.

Investigate bounded-memory traceback for long sequences. [Wavefront alignment](https://doi.org/10.1093/bioinformatics/btaa777) is a useful comparator for similar sequences with fixed edit costs. A single mismatch cost cannot express arbitrary position-dependent vector scores. Retain a dense reference for checking fast paths and state any restrictions on the objective.

Measure how often FFT bands exclude the optimal local path as insertion size, domain order and feature width change. Compare signed sketches with projections learned on training data. Use [the synthetic benchmark](../examples/benchmark.py) with `--features` as a reproducible control.

Compare identity, substitution matrices, cosine and learned scores. Evaluate joint amino acid, structural and embedding scores against the individual sources. Account for correlated predictions. Study how uncertainty in residue correspondence propagates through successive merges.

### Retrieval and calibration

Curupixá already exposes a [rolling hash](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h) over byte windows. Evaluate reduced alphabets and sampled k-mers as in [MMseqs2](https://doi.org/10.1038/nbt.3988) and [Linclust](https://doi.org/10.1038/s41467-018-04964-5) alongside discrete codes derived from learned vectors. Verify candidate hits after hashing. Measure recall and the number of exact comparisons avoided as family diversity changes. Timing a query against a thousand targets says little about the cost of constructing an all-pairs graph.

Compare pooled whole-protein retrieval with local or domain-level candidates followed by residue alignment. Examine false positives among unrelated proteins matched for length, composition and architecture. Keep raw scores independently available. Validate any significance estimates on held-out families.

Use appropriate reference sets from SCOPe, CATH, HOMSTRAD and BAliBASE. Separate model fitting, calibration and evaluation by family or higher-level grouping. Audit possible overlap with model pretraining. Compare retrieval, alignment accuracy, resource use and downstream tree recovery. Include external tools as optional benchmarks and record versions and parameters.

### Multiple alignment and gene families

Use the globin consistency statistic to identify incompatible pairwise paths. The reference projection stores insertions as separate query intervals. Compare with the reference-free merge paths. Compare progressive profile alignment and partial order graphs for merging compatible blocks. Evaluate reference sensitivity and keep orientation and block order separate for genomes with rearrangements. A single monotone path cannot describe a rearrangement.

Study domain-aware graphs, representative selection and refinement of candidate clusters. Test explicitly whether multidomain fusions bridge unrelated groups. Compare inferred families with independent evidence and distinguish orthology from local homology. Evaluate exports for genefam-dist and guenomu while preserving the existing workflows.

### Evolutionary inference

Investigate substitution processes for 3Di and restricted joint amino acid and 3Di models. Compare states derived from coordinates with sequence predictions. Test whether distances between aligned embeddings are additive on trees, saturate with divergence or require a correction that depends on structural context.

Explore reduced-rank covariance models, Brownian motion and Ornstein–Uhlenbeck processes with [Obuina](https://github.com/leomrtns/obuina) as a comparative reference. Test model adequacy on simulated data and quantify how contextual embeddings couple sites. Longer-term questions include ancestral reconstruction, context-dependent substitution models and whether sequential Monte Carlo can accommodate those dependencies.

### Longer sequences

Representations tied to intervals may eventually support genomic models, strands, reverse complements, variable token lengths and synteny. Resolve protein use cases first. The current API assumes one row per residue.
