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

The latest implementation adds the experimental [branch-length-aware simulator](simulation.md), with explicit generating histories, finite-state generators and block indels. Two INDELible comparisons covering 12,000 families passed the declared diagnostics. See the [logbook](logbook.md#branch-length-aware-simulation). The old Bernoulli generator in `benchmarks/profiles.py` remains frozen as a software stress test, and its earlier inference results must not be presented as branch-length-aware simulation results. Next run the greedy profile methods on new simulator histories, reporting pair, gap and split recovery separately. Check the leaf-count weighting and occupancy invariants on those same histories before changing the merge objective. Independent-family biological comparisons remain on the backlog. Keep refinement optional.

A broad objective can require several successive changes. Keep each change focused on a question that can be reviewed and tested independently. At a useful stopping point, record what was answered, the evidence, unresolved issues and the next concrete action here. Record newly suggested ideas before setting them aside. Retain their motivation when priorities change. Finishing a prototype does not close the scientific question.

### Original nine priorities

The numbers preserve the original implementation order and allow a new session to identify unfinished work. The table describes the recorded state of version 0.4.0. It does not make every row an active task.

| Priority and scientific question | Recorded implementation and evidence | Next bounded action |
| --- | --- | --- |
| 1. Reuse current Curupixá numerics | Cross-correlation, PCA, centroids, minimisers, paired-count scores and most affine work use `ed2d5fa`. Measured global-letter speed and semi-global endpoints justify retained code. | The tested revision is now pinned, with an explicit upstream-main option. Before a future update, compare the relevant current APIs and run compatibility checks. |
| 2. Interoperate with Foldseek and FoldMason | Paired tracks, local hit coordinates, guide import, optional commands and database manifests exist. Real extraction and alignment ran on three globins. | Add a reproducible small multi-family structural reference download and conversion example with exact source checksums and dataset terms. Keep third-party databases outside Git. |
| 3. Improve ancestral profiles | Occupancy, trace variance and rigid coordinate summaries exist. Coordinate averaging is conditional on an alignment and supplies no evolutionary folding model. | On one simulated family, distinguish gap occupancy, observation uncertainty and related-leaf weighting. Check profile quantities against known histories before changing merge decisions. |
| 4. Learn evolutionarily informative local context | Shared PCA, spherical codebooks, paired-code scores and local minimisers exist. Unit metadata records genes, isoforms and domain intervals. | Compare domain and whole-protein units on the same held-out families, then isoforms where annotations permit. Fit the basis, codebook and scores on separate families. Preserve source intervals and avoid counting related isoforms as independent evidence. |
| 5. Compare the four alignment/tree approaches | Fixed guides, greedy rescoring, variance shrinkage and refinement were compared on 30 simulations and small globin references. Better pair recovery sometimes reduced split recovery. | Run the recommended independent-family benchmark, reporting pair, gap and tree measures separately, plus input-order and block-resampling sensitivity. Freeze parameters before evaluating the test families. |
| 6. Quantify alignment uncertainty | Log-space pair-HMM correspondence and Curupixá protein emissions at a supplied branch length exist. Gap parameters are illustrative. | Fit gap and emission parameters on a training split. Measure posterior calibration on independent simulated histories, including sensitivity to the supplied branch length. Then assess expected profiles from uncertain correspondences. |
| 7. Transfer methods to Raman measurements | Checksum-pinned CC0 spectra and a spatial image, shift registration and controlled inverse examples run on a CPU. | Evaluate a second independent sample or instrument with a declared measurement model. Check peak locations, areas, reconstruction error, residuals and interval coverage. Keep spatial coordinates separate from spectral correspondence. |
| 8. Assess ESM, T5 and related models | Adapters and cached-feature workflows exist. Official ESM/ProstT5 weight downloads returned HTTP 403. The tested Foldseek release lacks ModernProst. These are access/version limits from the previous environment. | Recheck official access or use an authorised cache. Run a fixed small ESM-2 8M panel first. Compare compact features against the same uncompressed outputs before evaluating a larger model. Record exact revisions, layers, token mapping and resource costs. |
| 9. Investigate inexpensive BAM-related inference | A learned PCA basis and exact Gaussian conditional transport provide a small operator-conditioned reference. The Raman held-out test lost to the training mean and undercovered. No general neural flow was implemented. | First test whether discarded basis variation explains undercoverage. Compare full and truncated Gaussian models on a held-out instrument. Introduce a small learned surrogate only for a specified case where the prepared analytic reference has a measured cost or modelling limitation. |

The longer roadmap below retains additional ideas, including rearrangements, family graphs, orthology, pangenomes, learned-state substitution processes and continuous evolutionary models. Their presence here keeps them available when selecting a later objective.

## Greedy profiles, quartet evidence and simulation

The intended primary inference is a fast greedy construction of a tree and position mappings, followed by at most a bounded correction pass. Calling its repeated child merges progressive alignment does not imply a fixed guide tree or a pre-existing MSA. Existing refinement is a separate experiment that enumerates neighbouring topologies and rebuilds every internal profile for each candidate. It is more expensive than one traversal and is not the main development target.

A partial profile should retain sufficient statistics per site. For categorical states, retain counts or weighted counts. For numerical observations, retain weighted sums, observed weight and total descendant weight separately. Then combine children by addition and derive the observed mean and occupancy independently. With all descendants present, 100 observations averaging 0.1 and two averaging 10 give a parent mean of 30/102. The current vector path normalises each leaf vector before accumulating, so it preserves direction rather than that raw-magnitude example. A future raw-valued mode must separate the accumulated representation from any normalisation used to compare profiles. Retain merge paths so differently sized child profiles can be projected without rebuilding every leaf row at each step. Partial profiles are descendant summaries, with no implicit claim of a likelihood or a reconstructed physical ancestor.

Explore quartet inference independently of the main greedy algorithm. For four distinct representatives retain all three unrooted topology scores and their two topology-specific internal profiles. These six summaries depend on topology and alignment and have no biological ancestral orientation without a root. Sample informative quartets within candidate families, collapse identical sequences while retaining multiplicities and taxon identities, cache repeated pair merges and preserve alternatives and score margins. All quartets scale as the fourth power of the number of inputs. Weighted quartet amalgamation and split-network summaries are separate tasks. Incompatible quartets can arise from limited signal or alignment error as well as reticulation.

Explore rooted triplets alongside unrooted quartets. Retain the three alternatives `ab|c`, `ac|b` and `bc|a`, their topology-specific partial profiles and score margins. Triplets require an explicit rooting assumption or external root information. Three observed sequences alone do not identify a biological root. Sample informative triplets and combine their evidence with quartets only under a consistent rooting policy, retaining conflicts and duplicate multiplicities. Rooted-triplet amalgamation and mixed network summaries remain separate experiments.

Bookmark breakpoint inference along homologous source intervals. Compare quartet support across regions and retain a mapping from every inferred boundary to each original sequence. Domain boundaries, recombination, rate changes and correspondence errors can all change regional scores. Evaluate false boundaries before interpreting conflicts as distinct genealogies. A domain boundary alone does not establish a different evolutionary tree.

The finite-state simulation slice is complete for homogeneous generators and finite block-length laws. The [guide](simulation.md) defines branch units, boundary deletion rates, truth and observation masks. Continuous-vector models remain unimplemented. Add Brownian or Ornstein–Uhlenbeck evolution as a separate slice with analytical moment tests, without assuming that relabelling DNA states validates continuous embeddings. Broader benchmarks should include deeper trees, heterogeneous models, long blocks and correlated missing data. Keep each extension independently testable.

The next DNA-model change should expose Curupixá HKY through the simulator, make it the biological DNA default and record the transition/transversion parameter, base frequencies and rate normalisation. Validate unequal frequencies and transition bias against analytical or independent reference results, including INDELible. The current simulator DNA default is still equal-rate JC69 and must be migrated explicitly. Keep existing JC69 experiments frozen and labelled as controlled validation cases. Never silently substitute JC69 for unavailable HKY.

Production scalability is a separate next implementation slice. Keep the current Python simulator as a readable reference and implement the production event engine in C, reusing or extending Curupixá where the primitives are generic. Provide native library and CLI access with optional Python bindings that delegate substantial computation to native batch APIs. Plan bounded working memory and streamed or chunked inputs, avoiding quadratic all-pairs storage in scalable paths. Replace per-site objects and linear global anchor searches with appropriate compact structures. Make history retention optional and support streamed outputs, while retaining full truth for validation runs. Check native results against analytical cases, the Python reference and INDELible without requiring identical seeded histories. Benchmark peak memory and runtime across sequence count, length and feature width. Millions of sequences and megabase-length inputs are design targets, not demonstrated capabilities. The current greedy all-pairs initialisation also needs candidate reduction independently of language choice.

The repository now separates small API demonstrations in `examples/` from evaluation workflows in `benchmarks/`. The [data guide](data.md) is the primary home for the workflow index, catalogue, streamed verified downloads and run manifests. Keep new datasets in that catalogue rather than adding independent download constants. User-supplied database and model snapshots still need their own manifests. The catalogue does not establish redistribution rights or scientific validity by itself. Full external process-tree memory measurement, portable environment locking and archived large-panel results remain future extensions. No large-scale capability is implied by moving a Python experiment.

CMake is now the authoritative software version. Python packaging derives its version, the committed citation is synchronised through `cmake/release.py`, and CI checks citation consistency and schema validity. Do not rewrite historical version statements. See the [build guide](README.md#version-and-citation-metadata).

## Development guidance

The accepted rules live in [AGENTS.md](../AGENTS.md). Production C and optional experimental Python are both available, with no requirement to implement a method in both languages. Documentation uses a shallow tree. Code can use a balanced acyclic dependency graph organised around coherent responsibilities. Broad objectives can be grouped into sections, including groups of four and five, while individual changes remain reviewable. The original wording and proposals remain in Git history.

Default FetchContent builds now select the previously tested Curupixá commit `ed2d5fa2401c7949c4badfae1a42c54c36e7d6a9`. The [build guide](README.md#selecting-curupixá) explains the explicit upstream-main option and existing overrides. Inspect current upstream before development without silently changing a reproducible build.

## Current experiments and next work

The development round built against Curupixá `ed2d5fa2401c7949c4badfae1a42c54c36e7d6a9`, after reading its current headers and naming guidance. Cross-correlation, centroids, PCA, minimisers, paired-count score tables, packed profile products and most affine recurrences now supply the numerical work. Global letters and stricter semi-global endpoints remain for measured speed and compatibility. See the [logbook](logbook.md).

The [four methods](greedy.md) and [experiment](../benchmarks/profiles.py) compare fixed average-linkage guides, greedy rescoring, occupancy/variance shrinkage and objective-checked refinement. Coordinate summaries rigidly superpose aligned Cα observations. These describe extant structures conditional on correspondence. No evolutionary folding model makes them inferred ancestral folds.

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

Measure how often FFT bands exclude the optimal local path as insertion size, domain order and feature width change. Compare signed sketches with projections learned on training data. Use [the synthetic benchmark](../benchmarks/benchmark.py) with `--features` as a reproducible control.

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

### general algorithms to explore
k-mer/syncmer/minimisers, genomics embedding, with a view towards evolutionary modelling. 
