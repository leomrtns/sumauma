# Handover and roadmap

## Current state

The C engine computes global, local and semi-global paths and one-to-many scores. It operates on symbols, 3Di states and arbitrary sequences of vectors. The CPU implementation is serial. The [alignment guide](alignment.md) documents the supported representations, gap convention and examples. The [build guide](README.md) covers the installation modes. Read the [research logbook](logbook.md) before revisiting design decisions.

- Start in [alignment.h](../include/sumauma/alignment.h) and [alignment.c](../src/alignment.c). Curupixá supplies FASTA input and evolutionary models. The Python extension copies arrays and releases the interpreter lock for the C computation.
- [Greedy multiple alignment](greedy.md) scores all active pairs, caches unaffected similarities and computes each new parent's profile. [The independent reference](../tests/test_greedy.py) rescores every pair using the original descendant observations.
- [Features](features.md) covers FFT offsets, restricted local alignments, codebooks, reduced alphabets and candidate retrieval. [Stores](store.md) provide the common file format. [Models](models.md) describes the optional ESM-2 and ProstT5 adapters.
- [Native tests](../tests/test_alignment.c) exercise the C contract. [CLI tests](../tests/cli.cmake) cover FASTA pairing and failure cases. [Python tests](../tests/test_python.py) include exhaustive checks of short alignments and all three boundary conventions.
- Keep [genefam-dist](https://github.com/leomrtns/genefam-dist) operational independently. Its existing OMA script uses paired amino acid and 3Di FASTA files, Foldseek and FoldMason. The paired examples here exercise the file convention. They do not validate a full downstream analysis.

## Current experiments and next work

The development round built against Curupixá `ed2d5fa2401c7949c4badfae1a42c54c36e7d6a9`, after reading its current headers and naming guidance. Cross-correlation, centroids, PCA, minimisers, paired-count score tables, packed profile products and most affine recurrences now supply the numerical work. Global letters and stricter semi-global endpoints remain for measured speed and compatibility. See the [logbook](logbook.md).

The [four methods](greedy.md) and [experiment](../examples/profiles.py) compare fixed average-linkage guides, greedy rescoring, occupancy/variance shrinkage and objective-checked refinement. Coordinate summaries rigidly superpose aligned Cα observations. These describe extant structures conditional on correspondence. No evolutionary folding model makes them inferred ancestral folds.

[Context models](features.md) fit a common PCA basis and discrete alphabet on training units. Metadata separates a domain interval, isoform and gene. Validate these alternatives on matched datasets before choosing a universal unit. Gene-level and pangenome graphs still need domain architecture, exon boundaries and rearrangement blocks.

[Structural adapters](store.md#paired-structure-files) import FoldMason paths and Foldseek hits and run external tools. [Database downloads](store.md#downloading-databases) are explicit and produce manifests. Code licences and dataset terms are tracked separately. Independent implementations of published ideas remain possible under MIT. No downloaded reference database is bundled.

[Probabilistic inference](inference.md) distinguishes substitution-state uncertainty at a given branch length from uncertainty over indel paths. Protein emissions reuse Curupixá LG/WAG. Gap parameters are illustrative. Fit and validate them on independent families before constructing expected profiles from uncertain correspondences. Current profile shrinkage has no posterior calibration.

The [Raman experiment](models.md#raman-registration) uses checksum-pinned CC0 spectra and a spatial image. It tests shifts and synthetic degradation with a known operator. A learned basis conditions a small Gaussian inverse on instrument and noise. This application of operator conditioning and conditional transport addresses the inexpensive BAM question. A general neural flow remains a research extension, requiring measured gains over the exact Gaussian reference.

Pretrained ESM-2 and ProstT5 inference remains blocked by HTTP 403 at official weight endpoints. Adapters, offline stores and external ProstT5/ModernProst command construction are available. Real coordinate-derived 3Di was tested with Foldseek and FoldMason. The tested Foldseek release lacks ModernProst, which capability detection rejects. Run pretrained comparisons when weights and a compatible executable are accessible.

Next select independent families, train representations separately, freeze preprocessing and compare retrieval, alignment and true splits where available. Repeat at gene, isoform and domain scope. Calibrate indels and emissions before propagating probabilities. Measure preprocessing, transfer, storage and analysis separately at a stated thread count. Report measured energy or state the assumptions of an estimate.

## Research roadmap

These are proposals. Revise their order using the experiments above.

### Alignment and representation inputs

The store uses a fixed width and one row per residue. Measure cold and warm indexed reads against array archives. Investigate long-input chunking and interval metadata only with explicit tests of token boundaries, context loss and reconstruction of source coordinates.

Investigate bounded-memory traceback for long sequences. [Wavefront alignment](https://doi.org/10.1093/bioinformatics/btaa777) is a useful comparator for similar sequences with fixed edit costs. A single mismatch cost cannot express arbitrary position-dependent vector scores. Retain a dense reference for checking fast paths and state any restrictions on the objective.

Measure how often FFT bands exclude the optimal local path as insertion size, domain order and feature width change. Compare signed sketches with projections learned on training data. Use [the synthetic benchmark](../examples/benchmark.py) with `--features` as a reproducible control.

Estimate background cosine distributions on unrelated residues. Choose offsets and gap costs on independent data. Compare identity, substitution matrices, cosine and learned scores. Evaluate joint amino acid, structural and embedding scores against the individual sources. Account for correlated predictions. Study how uncertainty in residue correspondence propagates through successive merges.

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
