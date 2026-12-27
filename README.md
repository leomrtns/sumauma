# Sumaúma

Sumaúma aligns a pair of proteins using amino acid identity, 3Di state identity or cosine similarity between precomputed residue embeddings. The C library and command-line program run without a language model or an external aligner. The optional Python interface calls the same C implementation.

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

## Interfaces

- The [C API](include/sumauma/alignment.h) links to `curupixa::core`. The [C example](examples/api.c) aligns two matrices of residue embeddings.
- The [FASTA command](docs/alignment.md#command-line) adds `curupixa::phylogenetics` for sequence input.
- The [Python package](docs/alignment.md#python) builds the C library and a CPython extension with `python -m pip install .`.

See the [manual](docs/README.md) for offline builds, installation and worked examples. Distributed under the [MIT licence](LICENSE).
