# Sequence simulation

The experimental Python simulator evolves a sequence of finite-state observations along a supplied rooted tree. It retains ancestral states, homology and event times so alignment and tree methods can be evaluated against generating truth. The ordinary Python build needs neither NumPy nor a model checkpoint. It uses Curupixá for Newick validation and substitution generators, so builds with both the CLI and protein-model component disabled omit this capability. The [implementation](../python/sumauma/simulation.py) and [tests](../tests/test_simulation.py) define the executable contract.

## Inputs and terminology

A sequence is an ordered collection of observations. A multivariate sequence has a vector at each position. “Discrete-indexed signal” expresses discrete positions without implying discrete-valued measurements. Categorical, ordinal and numerical describe observations, whereas genomic describes their source. The current alignment engine accepts letter labels, byte codes and numerical vectors. Its vector profiles normalise leaf vectors and therefore summarise directions. See [partial profiles](developer.md#greedy-profiles-quartet-evidence-and-simulation) before interpreting magnitudes.

This simulator supports 1–256 distinct finite states. DNA, amino acids, 3Di codes, nominal labels and a finite set of numerical labels can use the same event engine. Numerical labels remain categories unless their generator explicitly encodes another relationship. The implementation does not simulate continuous embeddings, coordinates, Brownian motion, context-dependent residues or a learned structure process. Agreement for DNA and proteins validates the common finite-state machinery. It does not validate those additional evolutionary models.

Every non-root Newick edge must have a finite nonnegative branch length. Zero lengths and multifurcations are allowed. The caller declares rooted context by using this API, and an explicit `[&U]` annotation is rejected. A root stem is allowed only if zero. Tip labels must be unique and nonempty. No branch lengths or resolutions are invented.

HKY is the intended default for biological DNA simulation. The current implementation still maps the CLI `dna` option and the omitted API model to equal-rate JC69. Exposing and validating Curupixá HKY, with explicit base frequencies and transition/transversion parameter, is the next DNA-model task. JC69 examples and recorded comparisons are controlled validation cases, without a recommendation to use JC69 for biological analyses.

## Generate a family

Build with `-DSUMAUMA_BUILD_PYTHON=ON` or install the Python package as described in the [build guide](README.md).

```sh
PYTHONPATH=build/python python3 -m sumauma.simulation \
  '((a:0.1,b:0.2):0.05,c:0.3);' build/simulated \
  --model wag --length 200 --seed 42 --missing 0.05
```

The output directory must be new. `true.fasta` contains ungapped tips, and `true_aligned.fasta` contains their generating alignment. `observed.fasta` and `observed_aligned.fasta` additionally apply independent missing-data masks. `truth.json` retains the supplied tree, generator, root probabilities, node states, event history, column IDs, masks, seed and resource limits. State indices in histories refer to the recorded alphabet. No timestamp is required. General JSON-serialisable categorical alphabets produce JSON only. FASTA is emitted only for single ASCII letters, and whitespace in tip names causes an explicit error after JSON has been written.

```python
from sumauma.simulation import StateModel, LengthModel, simulate

model = StateModel.equal("ACGT")
family = simulate("((a:.1,b:.2):.05,c:.3);", model=model,
                  root_length=200, seed=42,
                  insertion_rate=.02, deletion_rate=.02,
                  insertion_lengths=LengthModel.geometric(mean=3, maximum=30),
                  missing_probability=.05)
true_alignment = family.alignment()       # Alphabet labels, None for a gap.
observed_alignment = family.alignment(observed=True)
family.write("build/simulated-api")
```

`root=` can supply exact root labels instead of sampling `root_length` states. `StateModel.equal(alphabet)` uses equal rates, giving JC69 for four DNA states and the equal-rate protein model for twenty states. `StateModel.protein("wag")` and `StateModel.protein("lg")` use Curupixá matrices in `ARNDCQEGHILKMFPSTWYV` order. A caller-supplied `StateModel(alphabet, rates, frequencies)` accepts a finite continuous-time Markov generator, including nonreversible generators, and its root/inserted-state distribution. Off-diagonal rates must be nonnegative and rows must sum to zero. The supplied generator scale is retained.

## Evolution and observation models

For the built-in nontrivial models, branch time is measured in expected substitutions per site at stationarity. A custom generator Q defines its own inverse-rate units. Indel rates are in those same time units. Root and inserted states are drawn independently from the supplied frequencies. Each branch has the same substitution and indel model, without among-site rate variation.

Substitutions use uniformisation. At proposal rate ν per extant site, where ν is the largest exit rate in Q, choose a state from I + Q/ν. Self transitions consume time without recording a substitution. This samples the specified finite CTMC in continuous time, up to floating-point and random-number resolution. A zero generator simply disables substitutions. The combined event clock also includes length-dependent insertion and deletion rates, which are recalculated after each event.

For current length L, insertion events occur at rate λ(L + 1). Choose one of the L + 1 links uniformly, then draw a positive block length from the insertion law. Insertion remains possible in an empty sequence. Default λ and μ are both 0.02. Default block lengths are geometric with requested mean 3, conditioned on lengths 1–30. Conditioning changes the mean slightly. `LengthModel.mean` reports the actual mean. A `LengthModel((p1, p2, ...))` supplies an arbitrary finite law, and insertion and deletion laws may differ.

Deletion uses the overlapping-boundary convention of INDELible. A proposed length k has starts 1 − k through L − 1 in zero-based coordinates. Each start has rate μ p_D(k). Delete the overlap with the extant sequence, including proposals overhanging either boundary. Thus the total deletion rate is μ(L + E[K_D] − 1) when L is positive, and zero when empty. Sample k in proportion to p_D(k)(L + k − 1), then sample a start. Sampling k directly from p_D would give the wrong boundary process. This is a declared finite block-indel model, without a claim that it captures all biological indels.

The `missing_probability` option is a separate Bernoulli observation deletion applied to tip sites after evolution. Gaps in the observed alignment represent these missing observations as well as evolutionary deletions. Under a fixed seed, changing this option leaves all generating histories unchanged. To use missing data without evolutionary indels, set both indel rates to zero and choose a positive missing probability. This simple mask has no inherited or contiguous missing-data model.

## Truth and resource limits

A site receives a globally unique identifier at birth and keeps it through substitutions and inheritance. Event records identify the affected branch, branch-relative time, pre-event position, proposed block length and before/after states. Deletion positions may be negative because of overhang. Node snapshots include the root and all internal nodes. The tests replay every recorded event to recover each child from its parent and independently check source order and homology.

`family.columns` contains sites present in at least one true tip. The default alignment excludes sites extinct in all tips. `alignment(include_extinct=True)` projects onto all historical sites in `family.order`. Observation masks preserve the true coordinate set and may create all-gap observed columns. Ordering between unrelated insertions is one valid bookkeeping order, with no assertion of homology between them. Column order follows branch traversal for such ties, so changing sibling order may change seeded draws and these arbitrary ties.

`max_events` bounds all uniformisation and indel proposals, including self transitions, across the tree. `max_sites` bounds all sites ever born, including root sites, rather than the largest extant sequence. Both default to one million. Exceeding either bound raises an error without returning a truncated simulation. Overflow and an event clock unable to advance are also errors. Writing uses a fresh directory and may leave partial files on an I/O or format error. The API does not overwrite an existing result.

The Python engine is intended for small reference experiments. It stores full histories and uses lists for site edits and global insertion ordering. An edit or anchor search can cost linear time in historical sequence length. It is not a high-throughput replacement for INDELible. Production simulation is planned as a native C implementation with optional history retention, streamed outputs and independently measured time and memory limits. Python will remain available as a readable reference. Continuous-vector models and more efficient history data structures remain independent future work.

## External validation and timing

The [benchmark](../benchmarks/simulator.py) optionally compares matching configurations against INDELible. It records model matrices, parameters, replicate seeds, reference revision, executable checksum, control-file checksums, wall time and local CPU time in `results.json`. It leaves the external controls, length laws and outputs in the selected directory. The reference remains an optional external dependency. No INDELible source, binary or dataset is included in Sumaúma.

To reproduce the tested reference build outside this repository, use a C++ compiler and Git. The pinned fork identifies the reference source used, without implying that later forks or releases are equivalent.

```sh
git clone https://github.com/matsengrp/indelible.git /tmp/indelible-reference
git -C /tmp/indelible-reference checkout 658b700f4abcdae129ec305f35617f6af7343702
c++ -O3 -DNDEBUG -std=c++11 \
  /tmp/indelible-reference/src/control.cpp \
  /tmp/indelible-reference/src/indelible.cpp \
  /tmp/indelible-reference/src/models.cpp \
  /tmp/indelible-reference/src/paml.cpp \
  /tmp/indelible-reference/src/randoms.cpp \
  -o /tmp/indelible-reference/indelible-o3
PYTHONPATH=build/python python3 benchmarks/simulator.py build/simulator-main \
  --indelible /tmp/indelible-reference/indelible-o3 \
  --reference-revision 658b700f4abcdae129ec305f35617f6af7343702 \
  --replicates 1000 --length 200 --seed 23091
PYTHONPATH=build/python python3 benchmarks/simulator.py build/simulator-short \
  --indelible /tmp/indelible-reference/indelible-o3 \
  --reference-revision 658b700f4abcdae129ec305f35617f6af7343702 \
  --replicates 1000 --length 20 --seed 90183
```

Six cases cover JC69 at short and long branches, single-site insertions alone, single-site deletions alone, JC69 block indels and WAG block indels. Each replicate has two tips with declared branch lengths. Statistics include tip lengths, root-site survival, substitutions among inherited sites, inserted sites, shared sites and true alignment width. Standard errors are calculated across independent families, allowing correlation between sites affected by one indel. Seeded draws need not match between implementations.

Both runs passed the predeclared mean-discrepancy diagnostic of 4.5 combined standard errors for every statistic. Across 12,000 families, the largest absolute standardised discrepancy was 2.28 and the largest empirical two-sample CDF distance was 0.053. CDF distances are descriptive, and the mean threshold is an error-detection diagnostic rather than a formal equivalence test. The [logbook](logbook.md#branch-length-aware-simulation) retains configurations and timings. Analytical CTMC probabilities, WAG joint-state frequencies, expected lengths and root survival provide independent checks beyond the external comparison. These results support the implemented configurations and invariants, without proving correctness for every possible generator or indel law.

## References

- Fletcher, W. and Yang, Z. (2009). [INDELible](https://doi.org/10.1093/molbev/msp098). Continuous-time substitution and indel simulation, including the overlapping-boundary convention used for the external reference.
- Jukes, T. H. and Cantor, C. R. (1969). Evolution of protein molecules. The four-state equal-rate transition probabilities used as an analytical test.
- Whelan, S. and Goldman, N. (2001). [WAG](https://doi.org/10.1093/molbev/18.5.691). An empirical protein substitution model used in the external and joint-frequency checks.
- Le, S. Q. and Gascuel, O. (2008). [LG](https://doi.org/10.1093/molbev/msn067). An available empirical protein model supplied through Curupixá. External comparisons in this round used WAG rather than LG.
