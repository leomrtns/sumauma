# Build and installation

Sumaúma aligns pairs and scores batches of symbol or vector sequences. Read [Pairwise alignment](alignment.md) for the scoring rules, C interface, FASTA command and Python examples. The [greedy method](greedy.md) constructs a multiple alignment and a merge tree. Both methods use the same pairwise kernel.

- [FFT, quantisation and candidates](features.md) covers proposals for local paths and screening large panels.
- [Representation stores](store.md) explains how to share precomputed embeddings and 3Di states between C, the CLI and Python.
- [Probabilistic inference](inference.md) describes alignment uncertainty and compact Gaussian inverse models.
- [ESM-2 and ProstT5](models.md) describes optional inference. Install with `python -m pip install '.[models]'` only when generating representations.

The installed headers are [alignment.h](../include/sumauma/alignment.h), [greedy.h](../include/sumauma/greedy.h), [features.h](../include/sumauma/features.h), [store.h](../include/sumauma/store.h) and [inference.h](../include/sumauma/inference.h).

## Native build

Use a C17 compiler, CMake 3.21 or newer and a build tool such as Make or Ninja. Run the commands from the repository root. The default build includes the library, CLI and CTest tests. Git and network access are needed when CMake fetches Curupixá.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
cmake --install build --prefix "$PWD/build/prefix"
build/prefix/bin/sumauma align examples/pair.faa
```

The output should contain `MKT` and `M-T` with a score of 1. For multi-configuration generators, select `--config Release` for build and install, and `-C Release` for CTest. Add `-DBUILD_SHARED_LIBS=ON` when configuring for shared libraries. Use `-DSUMAUMA_BUILD_CLI=OFF` for the core library alone.

### Selecting Curupixá

The library uses `curupixa::core` for status handling, hashing and rolling byte windows. Both the CLI and the built-in protein models need `curupixa::phylogenetics`. CLI builds always provide protein models. Without the CLI, `SUMAUMA_PROTEIN_MODELS` defaults to the value of `SUMAUMA_BUILD_PYTHON` on first configuration. Set both `-DSUMAUMA_BUILD_CLI=OFF` and `-DSUMAUMA_PROTEIN_MODELS=OFF` to use only Curupixá core while retaining custom matrices, vector scoring and optional Python support. This core-only configuration omits the simulator and built-in substitution models. The build supports four ways to supply these targets.

- By default, CMake fetches the exact tested [Curupixá](https://github.com/leomrtns/curupixa) revision recorded in `SUMAUMA_CURUPIXA_REF` in the root CMake file. To evaluate upstream main, configure a separate build with `-DSUMAUMA_CURUPIXA_REF=origin/main`. An existing build cache keeps its selected revision. Record `git -C build/_deps/curupixa-src rev-parse HEAD` with experiments. The reference option affects FetchContent only. Source overrides, installed packages and parent-provided targets retain their own revision choices.
- Use `-DFETCHCONTENT_SOURCE_DIR_CURUPIXA=/absolute/path/to/curupixa` for an existing checkout. This allows offline compilation against a chosen revision.
- Use `-DCURUPIXA_USE_SYSTEM=ON -DCMAKE_PREFIX_PATH=/path/to/prefix` for an installed CMake package. Use a separate build directory when changing the dependency source. Curupixá 0.6.0 was used for the first build.
- A parent project can provide the targets before `add_subdirectory(sumauma)`. The CLI, Python and installation rules are off by default in this case.

### Linking from C

The installed package exports `sumauma::sumauma`. Build the [standalone example](../examples/api.c) against the prefix above.

```sh
cmake -S examples -B build/consumer -DCMAKE_PREFIX_PATH="$PWD/build/prefix"
cmake --build build/consumer
build/consumer/example
```

The program prints `MKT`, `MT-`, a score of 1.5 and the path `MMD`. The [example build file](../examples/CMakeLists.txt) shows the two CMake calls that discover the library and propagate its dependency. With an external Curupixá installation, include both prefixes in `CMAKE_PREFIX_PATH`.

## Python build

Use CPython 3.10 or later with development headers. In a virtual environment, run `python -m pip install .` to build the extension. If Python names an unavailable compiler, set `CC` to the installed compiler, for example `CC=cc python -m pip install .`. The wheel includes the alignment engine, protein models and experimental [sequence simulator](simulation.md), with native dependencies linked statically and their licence notices included. It does not install the CLI. To use a local Curupixá checkout with pip, run `python -m pip install . -Ccmake.define.FETCHCONTENT_SOURCE_DIR_CURUPIXA=/absolute/path/to/curupixa`.

For development, enable the extension and its tests in the native build. CTest sets the module search path for the test process.

```sh
cmake -S . -B build -DSUMAUMA_BUILD_PYTHON=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
PYTHONPATH=build/python python -c 'import sumauma; print(sumauma.align("MKT", "MT"))'
```

A normal CMake prefix installation with Python enabled places the package under `lib/pythonX.Y/site-packages`, subject to the platform library directory. Use the matching interpreter and add that directory to `PYTHONPATH` if needed.

## Working on the project

The [handover and roadmap](developer.md) describe the current scope and next experiments. The [research logbook](logbook.md) records decisions and evidence. The manual is readable as Markdown or through Docsify. To serve it locally, run `python -m http.server --directory docs` from the repository root. Rendering the Docsify site requires access to jsDelivr.

## Version and citation metadata

`project(sumauma VERSION ...)` in `CMakeLists.txt` is the authoritative software version. Scikit-build reads it directly to produce Python package metadata, including wheels built from a source archive without Git. The committed citation is a synchronised derivative so GitHub can display it. CFF's `cff-version` describes its metadata schema and must not follow software releases. Binary-format versions and historical benchmark versions are also independent.

After editing the CMake version, synchronise and check the citation.

```sh
python3 cmake/release.py --write
python3 cmake/release.py --check
```

For an actual release, supply its real date and verify the intended tag before committing the metadata. The helper neither creates the tag nor publishes anything.

```sh
python3 cmake/release.py --write --date YYYY-MM-DD
python3 cmake/release.py --check --tag vMAJOR.MINOR.PATCH
```

Replace the placeholders with the actual date and version. When the version changes without a supplied release date, the helper removes the previous date rather than carrying it into a new development snapshot. The present citation deliberately has no release date because no matching formal GitHub release has been recorded. Author identity and other human-authored citation fields are preserved. CI checks version agreement and validates the CFF schema, and validates tag agreement for tag builds. Documentation links to this metadata rather than repeating a current version throughout the manual. Historical results remain labelled with the software and dependency revisions actually tested.
