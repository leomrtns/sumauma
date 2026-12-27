<img align="right" src="assets/logo-sumauma.round-dark-04.png" alt="Sumaúma logo" width="128" height="128">

# Sumaúma

Sumaúma aligns biological sequences and ordered vectors, including residue embeddings from protein language models. Use the same C engine to compare amino acids, 3Di structural states and learned representations. Python can pass numerical arrays directly. Precomputed inputs need no model runtime or external aligner.

Choose global alignment for whole sequences, local alignment for shared regions or semi-global alignment to fit the first sequence into the second. Score a query against many targets and recover full paths only for selected pairs.

## Try the example

Use a C17 compiler, CMake 3.21 or later and Git. The first configuration fetches [Curupixá](https://github.com/leomrtns/curupixa) from its main branch.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
build/sumauma align examples/pair.faa
build/sumauma align --3di examples/pair.3di.fasta examples/pair.faa
```

In this small example, residue identity aligns `MT` as `M-T` against `MKT`. Structural state identity places the gap at the end, giving `MT-`. Each command writes aligned FASTA to standard output and the score to standard error. The two scores use different representations and have no statistical calibration.

## Compare a family

The [globin example](examples/globins.py) downloads four sequences from a published structural alignment, verifies the file and caches it locally. Compare the first sequence with the other three under the LG model at 0.5 expected substitutions per residue.

```sh
python3 examples/globins.py --fasta build/globins4.sto > build/globins.faa
build/sumauma score --model lg --distance 0.5 build/globins.faa
```

With the Python package installed, run `python3 examples/globins.py build/globins4.sto` to evaluate all six pairs. The [worked example](docs/alignment.md#globin-example) also accepts precomputed embeddings and checks whether residue correspondences agree through a third sequence.

## Interfaces

- The [C API](include/sumauma/alignment.h) uses Curupixá for diagnostics and optional evolutionary models. The [C example](examples/api.c) reuses a workspace to screen vectors and align the best candidate.
- The [FASTA command](docs/alignment.md#command-line) adds `curupixa::phylogenetics` for sequence input.
- The [Python package](docs/alignment.md#python) builds the C library and a CPython extension with `python -m pip install .`.

See the [manual](docs/README.md) for offline builds, installation and worked examples, and the [benchmark](examples/benchmark.py) for reproducible timings. Distributed under the [MIT licence](LICENSE).

## Artwork

The logo and manual backgrounds draw on two public-domain images from the British Library. Page numbers refer to the scans.

- The contours in both designs take inspiration from Guilelmus Wernicke’s Latin dissertation [*Disquisitiones de systematibus curvarum isothermarum*](https://www.flickr.com/photos/britishlibrary/11065193693/in/album-72157648088610908) (Berolini, 1863), page 31, shelfmark `Digital Store 10006.g.5`.
- The backgrounds also draw on [*Our Earth and its Story: a popular treatise on physical geography*](https://www.flickr.com/photos/britishlibrary/11221960155/in/album-72157648088610908), edited by Robert Brown (London, 1893), page 592, shelfmark `Digital Store 10006.ff.6`.
