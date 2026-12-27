# Handover and roadmap

## Current state

The first implementation aligns a single pair globally in C. The [alignment guide](alignment.md) documents the supported representations, gap convention and examples. The [build guide](README.md) covers the installation modes. Read the [research logbook](logbook.md) before revisiting design decisions.

- Start in [alignment.h](../include/sumauma/alignment.h) and [alignment.c](../src/alignment.c). The CLI uses Curupixá for FASTA input. The Python extension calls the same alignment function after converting numeric rows.
- [Native tests](../tests/test_alignment.c) exercise the C contract. [CLI tests](../tests/cli.cmake) cover FASTA pairing and failure cases. [Python tests](../tests/test_python.py) include an exhaustive oracle for short identity alignments.
- Keep [genefam-dist](https://github.com/leomrtns/genefam-dist) operational independently. Its existing OMA script uses paired amino acid and 3Di FASTA files, Foldseek and FoldMason. The paired examples here exercise the file convention. They do not validate a full downstream analysis.

### Next experiment

Compare the three scoring rules on the same set of reference protein pairs. Select related proteins of comparable length and preserve the reference alignment separately. Record the data source and provenance of each representation. Count correctly recovered residue pairs and report both the fraction of reference pairs recovered and the fraction of predicted pairs supported. Keep gap selection separate from evaluation and report uncertainty across families.

A useful next implementation is a caller-supplied substitution table with explicit alphabet and unknown-state handling. This would permit amino acid and 3Di matrix baselines without an external aligner. Check licence terms before bundling any published tables. Verify both scores and traceback paths on small examples before benchmarking. The choice of gap costs for cosine scores remains open.

## Research roadmap

These are proposals. Revise the order in light of evidence and record the reasons in the logbook.

### Alignment and representation inputs

Develop a reusable representation store with sequence identifiers, residue or token intervals, checksums, model revision, layer, preprocessing and origin of structural states. Compare memory-mapped arrays with portable exchange formats. Keep model execution optional and isolate Python adapters for models such as ESM, ProtT5 or [ProstT5](https://github.com/mheinzinger/ProstT5). Track length limits, chunk boundaries, padding, licensing and resource requirements. Preserve a route for importing existing representations on clusters without model runtimes.

Investigate local alignment for shared domains, score-only evaluation for screening, and bounded-memory traceback for long sequences. Compare identity, substitution matrices, cosine and learned scores. Evaluate joint amino acid, structural and embedding scores against the individual sources. Account for correlated predictions. Study uncertainty in residue correspondence before extending the method to multiple sequences.

### Retrieval and calibration

Compare pooled whole-protein retrieval with local or domain-level candidates followed by residue alignment. Examine false positives among unrelated proteins matched for length, composition and architecture. Keep raw scores independently available. Validate any significance estimates on held-out families.

Use appropriate reference sets from SCOPe, CATH, HOMSTRAD and BAliBASE. Separate model fitting, calibration and evaluation by family or higher-level grouping. Audit possible overlap with model pretraining. Compare retrieval, alignment accuracy, resource use and downstream tree recovery. Include external tools as optional benchmarks and record versions and parameters.

### Gene families

Study domain-aware graphs, representative selection and refinement of candidate clusters. Test explicitly whether multidomain fusions bridge unrelated groups. Compare inferred families with independent evidence and distinguish orthology from local homology. Evaluate exports for genefam-dist and guenomu while preserving the existing workflows.

### Evolutionary inference

Investigate substitution processes for 3Di and restricted joint amino acid and 3Di models. Compare states derived from coordinates with sequence predictions. Test whether distances between aligned embeddings are additive on trees, saturate with divergence or require a correction that depends on structural context.

Explore reduced-rank covariance models, Brownian motion and Ornstein–Uhlenbeck processes with [Obuina](https://github.com/leomrtns/obuina) as a comparative reference. Test model adequacy on simulated data and quantify how contextual embeddings couple sites. Longer-term questions include ancestral reconstruction, context-dependent substitution models and whether sequential Monte Carlo can accommodate those dependencies.

### Longer sequences

Representations tied to intervals may eventually support genomic models, strands, reverse complements, variable token lengths and synteny. Resolve protein use cases first. The current API assumes one row per residue.
