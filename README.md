<img align="right" src="assets/logo-sumauma.round-dark-04.png" alt="Sumaúma logo" width="128" height="128">

# Sumaúma

Sumaúma provides evolutionary genomics signal processing using learned representations. 
The name comes from the Brazilian Amazon rainforest tree Sumaúma (*Ceiba pentandra*).

This is still a prototype, based on discrete-indexed finite-state and continuous biological signals across time.
It aligns biological sequences and ordered vectors, including structural alphabets, compact contextual features and residue embeddings. Ordinary analysis runs on a CPU. Use the same C engine to compare amino acids, 3Di structural states and learned representations. Python can pass numerical arrays directly. Precomputed inputs need no model runtime or external aligner.

An experimental [greedy multiple alignment](docs/greedy.md) builds a rooted merge tree while aligning a family. Each new parent is compared with all surviving profiles. The method can retain differently sized ancestral profiles and propagates gaps back to the leaves. The tree records merge order, without estimates of branch lengths or biological rooting.

Choose global alignment for whole sequences, local alignment for shared regions or semi-global alignment to fit the first sequence into the second. Score a query against many targets and recover full paths only for selected pairs.

## Try the example

Use a C17 compiler, CMake 3.21 or later and Git. The first configuration fetches [Curupixá](https://github.com/leomrtns/curupixa) at the tested revision recorded in CMake.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
build/sumauma align examples/pair.faa
build/sumauma align --3di examples/pair.3di.fasta examples/pair.faa
```

In this small example, residue identity aligns `MT` as `M-T` against `MKT`. Structural state identity places the gap at the end, giving `MT-`. Each command writes aligned FASTA to standard output and the score to standard error. The two scores use different representations and have no statistical calibration.

## Compare a family

The [globin example](benchmarks/globins.py) downloads four sequences from a published structural alignment, verifies the file and caches it locally. Compare the first sequence with the other three under the LG model at 0.5 expected substitutions per residue.

```sh
python3 benchmarks/globins.py --fasta external/globins4.sto > build/globins.faa
build/sumauma score --model lg --distance 0.5 build/globins.faa
build/sumauma greedy build/globins.faa > build/aligned.faa 2> build/tree.nwk
```

With the Python package installed, run `python3 benchmarks/globins.py external/globins4.sto` to evaluate all six pairs. The [worked example](docs/alignment.md#globin-example) also accepts precomputed embeddings and checks whether residue correspondences agree through a third sequence.

## Work with residue embeddings

The optional [ESM-2 and ProstT5 adapters](docs/models.md) write an [indexed store](docs/store.md). The first run needs access to the checkpoint. ProstT5 can also predict 3Di states. For precomputed inputs, install the base package and skip inference.

```sh
python3 -m pip install '.[models]'
python3 -m sumauma.models build/globins.faa build/globins.sma --model esm2-8m
build/sumauma peaks build/globins.sma HBB_HUMAN HBA_HUMAN
build/sumauma greedy --store build/globins.sma > build/vector-aligned.faa 2> build/vector-tree.nwk
python3 benchmarks/globins.py external/globins4.sto --store build/globins.sma --fft --quantised
```

The example compares [FFT-selected bands and discrete codes](docs/features.md) with full local alignment. It reports how many aligned pairs each approximation retains. Both can miss correspondences. Use the unrestricted engine to verify conclusions.

## Compact representations and uncertainty

[Local context models](docs/features.md) learn a shared basis and discrete alphabet on training families. Each evolutionary unit retains gene, isoform and domain coordinates. The [profile experiment](docs/greedy.md) compares a fixed guide, greedy rescoring, variance-aware profiles and refinement, with optional rigid summaries of aligned coordinates.

[Probabilistic inference](docs/inference.md) supplies pair-HMM correspondence probabilities, reuses Curupixá protein transitions at a given branch length and prepares small Gaussian inverse models. The [Raman example](docs/models.md#raman-registration) downloads checksum-verified CC0 spectra and a spatial image on request.

```sh
PYTHONPATH=build/python python3 benchmarks/profiles.py --globins external/globins4.sto --simulations 3
python3 -m pip install '.[raman]'
PYTHONPATH=build/python python3 benchmarks/raman.py external/raman --download
```

An experimental [sequence simulator](docs/simulation.md) uses supplied branch lengths, continuous-time substitutions and block indels. It preserves ancestral sequences, generating alignments and event histories, with a separate missing-data mask. Finite-state configurations were compared with INDELible across 12,000 families.

## Interfaces

- The [pairwise C API](include/sumauma/alignment.h) uses Curupixá for diagnostics and optional evolutionary models. The [C example](examples/api.c) reuses a workspace to screen vectors and align the best candidate.
- The other C headers cover [multiple alignment](include/sumauma/greedy.h), [FFT, quantisation and k-mers](include/sumauma/features.h) and [representation stores](include/sumauma/store.h).
- The [FASTA command](docs/alignment.md#command-line) adds `curupixa::phylogenetics` for sequence input.
- The [Python package](docs/alignment.md#python) builds the C library and a CPython extension with `python -m pip install .`.

See the [manual](docs/README.md) for offline builds, installation and worked examples, and the [benchmark](benchmarks/benchmark.py) for reproducible timings. Distributed under the [MIT licence](LICENSE).

## Repository map

Start with the [manual](docs/README.md) for installation and APIs, or [benchmarks and data provenance](docs/data.md) to reproduce an evaluation.

| Path | Responsibility |
| --- | --- |
| `include/sumauma/` | Public C interfaces and calling contracts |
| `src/` | Native library implementations, private helpers and CLI |
| `python/sumauma/` | Python interfaces, native bindings and experimental methods |
| `examples/` | Installed C API demonstration, its CMake consumer and tiny paired FASTA fixtures |
| `tests/` | Automated correctness, validation and integration checks |
| `benchmarks/` | Reproducible evaluations, shared input catalogue, downloader and run recorder |
| `docs/` | Shallow manual, benchmark interpretation, roadmap and research logbook |
| `assets/` | Logo and documentation backgrounds, attributed below |
| `cmake/` | Installed-package configuration and release-metadata helper |
| `.github/` | Build, packaging and citation-validation workflows |
| `CMakeLists.txt` | Native build, dependencies, tests and authoritative software version |
| `pyproject.toml` | Python packaging and optional dependencies; version is read from CMake |
| `CITATION.cff` | Machine-readable software citation |
| `LICENSE` | MIT terms for this project's code |
| `AGENTS.md` | User-maintained instructions for coding agents |
| `README.md`, `.gitignore` | Repository entry point and exclusions for local artefacts |
| `build*/`, `dist/`, `.venv/` | Ignored builds, distributions and local Python environment |
| `external/`, `generated/` | Ignored downloaded inputs and generated evaluation outputs |

Use [the workflow index](docs/data.md#find-a-workflow) to choose an evaluation. The catalogue records input provenance, while a run report records the specific execution. Benchmark location does not imply that an experimental method has production-scale validation.

## Citation and version

Use [CITATION.cff](CITATION.cff) and include the software version and development commit you used. CMake is the single editable version source. Python packaging reads it automatically, and `python3 cmake/release.py --write` synchronises the citation. The [release instructions](docs/README.md#version-and-citation-metadata) explain dates and consistency checks. Historical benchmark versions and independent file-format versions are preserved.

## Artwork

The logo and manual backgrounds draw on two public-domain images from the British Library. Page numbers refer to the scans.

- The contours in both designs take inspiration from Guilelmus Wernicke’s Latin dissertation [*Disquisitiones de systematibus curvarum isothermarum*](https://www.flickr.com/photos/britishlibrary/11065193693/in/album-72157648088610908) (Berolini, 1863), page 31, shelfmark `Digital Store 10006.g.5`.
- The backgrounds also draw on [*Our Earth and its Story: a popular treatise on physical geography*](https://www.flickr.com/photos/britishlibrary/11221960155/in/album-72157648088610908), edited by Robert Brown (London, 1893), page 592, shelfmark `Digital Store 10006.ff.6`.
