# Handover and roadmap

## Current state

The C engine computes global, local and semi-global paths and one-to-many scores. It operates on symbols, 3Di states and arbitrary sequences of vectors. The CPU implementation is serial. The [alignment guide](alignment.md) documents the supported representations, gap convention and examples. The [build guide](README.md) covers the installation modes. Read the [research logbook](logbook.md) before revisiting design decisions.

- Start in [alignment.h](../include/sumauma/alignment.h) and [alignment.c](../src/alignment.c). Curupixá supplies FASTA input and evolutionary models. The Python extension copies arrays and releases the interpreter lock for the C computation.
- [Greedy multiple alignment](greedy.md) scores all active pairs, caches unaffected similarities and computes each new parent's profile. [The independent reference](../tests/test_greedy.py) rescores every pair using the original descendant observations.
- [Features](features.md) covers FFT offsets, restricted local alignments, codebooks, reduced alphabets and candidate retrieval. [Stores](store.md) provide the common file format. [Models](models.md) describes the optional ESM-2 and ProstT5 adapters.
- [Native tests](../tests/test_alignment.c) exercise the C contract. [CLI tests](../tests/cli.cmake) cover FASTA pairing and failure cases. [Python tests](../tests/test_python.py) include exhaustive checks of short alignments and all three boundary conventions.
- Keep [genefam-dist](https://github.com/leomrtns/genefam-dist) operational independently. Its existing OMA script uses paired amino acid and 3Di FASTA files, Foldseek and FoldMason. The paired examples here exercise the file convention. They do not validate a full downstream analysis.

## Resuming in a new session

This file is the durable handover and backlog. Read it with [AGENTS.md](../AGENTS.md) and the relevant component guide. The [logbook](logbook.md) retains scientific reasoning and frozen results. A fresh session can reconstruct the work from these files and Git without the conversation or previous cloud filesystem. Download caches, model weights, installed tools and uncommitted edits may be absent. Recheck access and tool versions when they become relevant.

No numerical experiment is currently active. The latest completed implementation is version 0.4.0, ending at commit `2ebf38a`. This update records proposals and the remaining work. The recommended next scientific slice is a small independent-family comparison of the four profile methods, with a declared family split and fixed parameters. Start from [examples/profiles.py](../examples/profiles.py) and [its methods and results](greedy.md#four-comparisons). Select and document independent structural references and their data terms before extending the single-family evidence. Keep the dependency-policy proposal below as a separate decision.

A broad objective can require several successive changes. Keep each change focused on a question that can be reviewed and tested independently. At a useful stopping point, record what was answered, the evidence, unresolved issues and the next concrete action here. Record newly suggested ideas before setting them aside. Retain their motivation when priorities change. Finishing a prototype does not close the scientific question.

### Original nine priorities

The numbers preserve the original implementation order and allow a new session to identify unfinished work. The table describes the recorded state of version 0.4.0. It does not make every row an active task.

| Priority and scientific question | Recorded implementation and evidence | Next bounded action |
| --- | --- | --- |
| 1. Reuse current Curupixá numerics | Cross-correlation, PCA, centroids, minimisers, paired-count scores and most affine work use `ed2d5fa`. Measured global-letter speed and semi-global endpoints justify retained code. | Decide the dependency-policy proposal below. If adopted, pin and test that revision, preserve overrides and test an explicit upstream-main option. |
| 2. Interoperate with Foldseek and FoldMason | Paired tracks, local hit coordinates, guide import, optional commands and database manifests exist. Real extraction and alignment ran on three globins. | Add a reproducible small multi-family structural reference download and conversion example with exact source checksums and dataset terms. Keep third-party databases outside Git. |
| 3. Improve ancestral profiles | Occupancy, trace variance and rigid coordinate summaries exist. Coordinate averaging is conditional on an alignment and supplies no evolutionary folding model. | On one simulated family, distinguish gap occupancy, observation uncertainty and related-leaf weighting. Check profile quantities against known histories before changing merge decisions. |
| 4. Learn evolutionarily informative local context | Shared PCA, spherical codebooks, paired-code scores and local minimisers exist. Unit metadata records genes, isoforms and domain intervals. | Compare domain and whole-protein units on the same held-out families, then isoforms where annotations permit. Fit the basis, codebook and scores on separate families. Preserve source intervals and avoid counting related isoforms as independent evidence. |
| 5. Compare the four alignment/tree approaches | Fixed guides, greedy rescoring, variance shrinkage and refinement were compared on 30 simulations and small globin references. Better pair recovery sometimes reduced split recovery. | Run the recommended independent-family benchmark, reporting pair, gap and tree measures separately, plus input-order and block-resampling sensitivity. Freeze parameters before evaluating the test families. |
| 6. Quantify alignment uncertainty | Log-space pair-HMM correspondence and Curupixá protein emissions at a supplied branch length exist. Gap parameters are illustrative. | Fit gap and emission parameters on a training split. Measure posterior calibration on independent simulated histories, including sensitivity to the supplied branch length. Then assess expected profiles from uncertain correspondences. |
| 7. Transfer methods to Raman measurements | Checksum-pinned CC0 spectra and a spatial image, shift registration and controlled inverse examples run on a CPU. | Evaluate a second independent sample or instrument with a declared measurement model. Check peak locations, areas, reconstruction error, residuals and interval coverage. Keep spatial coordinates separate from spectral correspondence. |
| 8. Assess ESM, T5 and related models | Adapters and cached-feature workflows exist. Official ESM/ProstT5 weight downloads returned HTTP 403. The tested Foldseek release lacks ModernProst. These are access/version limits from the previous environment. | Recheck official access or use an authorised cache. Run a fixed small ESM-2 8M panel first. Compare compact features against the same uncompressed outputs before evaluating a larger model. Record exact revisions, layers, token mapping and resource costs. |
| 9. Investigate inexpensive BAM-related inference | A learned PCA basis and exact Gaussian conditional transport provide a small operator-conditioned reference. The Raman held-out test lost to the training mean and undercovered. No general neural flow was implemented. | First test whether discarded basis variation explains undercoverage. Compare full and truncated Gaussian models on a held-out instrument. Introduce a small learned surrogate only for a specified case where the prepared analytic reference has a measured cost or modelling limitation. |

The longer roadmap below retains additional ideas, including rearrangements, family graphs, orthology, pangenomes, learned-state substitution processes and continuous evolutionary models. Their presence here keeps them available when selecting a later objective.

## Proposed AGENTS.md changes

These are proposals for discussion. The active [AGENTS.md](../AGENTS.md) and build configuration are unchanged. Old passages are quoted from `2ebf38a`. Unquoted neighbouring requirements would remain in force.

### Dependency revisions

Old excerpt from Implementation and dependencies.

> Track the current `origin/main` with FetchContent by default.

Proposed replacement.

> Before development, inspect the relevant headers and guides on Curupixá’s current main and compare them with the revision used by Sumaúma. Default builds use an exact tested Curupixá commit recorded in the build configuration. Update that revision explicitly with compatibility tests and a record of relevant API or scientific changes. Provide an opt-in build against upstream main. Preserve local-source, installed-package and parent-target overrides, and never modify a caller’s checkout.

This separates inspecting upstream improvements from reproducing a particular build. Adoption would require a separate CMake change and corresponding build-guide update.

### Experimental implementations

Old paragraph from Implementation and dependencies.

> Keep the computational library and command-line interface in portable C17. Expose the same scientific capabilities through a small Python API. Use Python where it simplifies optional model or external software integration, or for independent validation. Keep precomputed inputs usable without a model runtime, downloaded weights or external aligners.

Proposed replacement.

> Keep the production computational library and command-line interface in portable C17, with a small Python API. Experimental methods may start as readable Python implementations with optional dependencies. Document their assumptions, limitations and experimental status. Establish scientific value and measure bottlenecks before promoting them into the C library. Retain a useful independent reference when it helps verify the C implementation. Keep ordinary analysis of precomputed inputs usable without model runtimes or external aligners.

The existing paragraph already allows independent Python validation. This makes room for exploratory methods without promising a production C API before their scientific value is understood.

### Repository structure

Old excerpt from Documentation and comments.

> Give each concept one primary home. Prefer a short, shallow tree to a graph of scattered notes. Extend the existing guide, source, example or test before creating another file or directory.

Proposed replacement.

> Give each concept one primary home and keep paths easy to discover. Prefer a shallow structure while keeping each file focused on a coherent responsibility. Extend an existing file when the material belongs with its contents. Split a file or introduce a small subdirectory when that makes an independent capability easier to understand, test or change. Judge structure by discoverability and dependency clarity. Avoid both scattered duplicate explanations and files that accumulate unrelated responsibilities.

The current rule expresses a preference, with no hard file-count limit. This clarification should prevent treating that preference as a reason to grow an unwieldy file.

### Durable handover and reviewable changes

Old paragraph near the beginning of the file.

> Read [the handover and roadmap](developer.md), the relevant headers, implementation and tests before editing. Consult [the research logbook](logbook.md) for previous decisions. Update the handover when the next task or a known limitation changes. Record scientific decisions, evidence and open questions in the logbook without requiring timestamps. Keep this context out of the public README.

The original AGENTS.md links use `docs/developer.md` and `docs/logbook.md`. The links in this quotation are adjusted for reading on this page.

Proposed replacement.

> Read the handover and roadmap, relevant code and tests before editing. Keep the active question, remaining ideas, known blockers and next concrete action in docs/developer.md so a new session can resume without chat history or a retained cloud machine. Record scientific decisions and evidence in docs/logbook.md. Break broad objectives into focused, independently reviewable changes and preserve unfinished ideas in the roadmap. Update the handover at useful stopping points. Keep stable documentation in its existing primary home and avoid separate session reports.

The naming and commenting principles remain. In applying them, let names and contracts explain straightforward code and use comments to preserve assumptions, invariants and reasoning that would otherwise be lost. More comments alone do not make code easier to maintain.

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
