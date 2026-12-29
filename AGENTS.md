# Working on Sumaúma

Keep this as the only agent-instruction file. Adapted from [Curupixá’s development guidance](https://github.com/leomrtns/curupixa/blob/main/AGENTS.md). Be concise and improve existing files before adding guides, audits or checklists. Keep paths simple and organise documentation by public headers and build targets.

Read [the handover and roadmap](docs/developer.md), the relevant headers, implementation and tests before editing. Consult the [research logbook](docs/logbook.md) for previous decisions. Update the handover when the next task or a known limitation changes. Record scientific decisions, evidence and open questions in the logbook without requiring timestamps. Keep this context out of the public README.

Use **Sumaúma** in UTF-8 prose and **sumauma** in plain ASCII, paths, identifiers, commands and package names. Use UK English in documentation and comments. Follow the surrounding conventions, including two-space C indentation and roughly 120 columns.

## Purpose and computing budget

Sumaúma is for **evolutionary genomics signal processing using learned representations**. A representation can be a structural alphabet, a small fitted basis, a codebook or a contextual vector. Language models are one possible source. Use evolutionary reasoning to ask which signals survive divergence, where order changes and which correspondences are uncertain. Useful outcomes include family retrieval, pangenome comparisons and alignment of ordered signals outside genomics. Tree estimation is optional.

Design the ordinary analysis for a laptop CPU without a GPU, a large checkpoint or a remote service. Keep a small reproducible baseline. Reuse precomputed features where useful and account separately for their generation, transfer, storage and repeated analysis. Compare quality, wall time, CPU time, peak memory and bytes stored at a stated thread count. Report energy only when measured or explicitly modelled, with assumptions.

## Implementation and dependencies

Keep the computational library and command-line interface in portable C17. Expose the same scientific capabilities through a small Python API. Use Python where it simplifies optional model or external software integration, or for independent validation. Keep precomputed inputs usable without a model runtime, downloaded weights or external aligners.

Before changing Sumaúma, check the relevant public headers and guides on Curupixá’s current `main`. Record the revision used for comparisons. Reuse its numerical routines and CMake targets. Keep representation-specific logic here. Document any missing semantics or measured benefit that justifies a specialised implementation, and compare against the upstream routine on identical inputs. Track the current `origin/main` with FetchContent by default. Preserve `FETCHCONTENT_SOURCE_DIR_CURUPIXA`, `CURUPIXA_USE_SYSTEM` and parent-provided targets. Never modify a caller’s checkout during a build. Rebuild dependent binaries after an ABI change.

Function names must identify the object, operation and distinguishing method or input. Review names against the current Curupixá API before adding a wrapper. Give variables names that explain their scientific role. Use short mathematical names only in a small scope with definitions nearby. Distinguish a fitted parameter from an observation, a score from a probability and a source coordinate from an alignment column. Avoid new/old and fast/slow API suffixes.

Use consistent, interpretable names across the library. Give the same operation the same verb. Distinguish scoring fixed inputs from searching alternatives. Name what varies and explain any choice driven by input metadata. Use `*_new()` and `*_free()` for owned object lifetimes and `*_init()` for in-place initialisation. Update callers, examples, tests and guides together when changing an API. Document migration and preserve frozen experiments.

Keep execution portable and serial by default. Prefer compiler-friendly loops, reusable workspaces and batch APIs. Make parallelism explicit and caller-controlled. Respect downstream thread budgets and reproducibility. Each worker owns mutable scratch and its random stream. Share immutable preparations only as documented. Require measured gains before adding hardware-specific paths.

Expose scientific operations through public APIs and keep implementation details private. Use recoverable Curupixá statuses and diagnostics. Never exit or abort in the library. Check dimensions and allocation arithmetic, and make ownership and error paths explicit.

## Scientific invariants

Keep residue identifiers, order, coordinates and gap placement consistent across representations. Validate paired inputs before scoring. Document alphabet and ambiguity policies, terminal gaps, tie breaking, score units and numerical limits. Distinguish coordinate-derived 3Di from predicted states. Record the model, revision, layer, token mapping and preprocessing for experimental data. Account for correlation when combining evidence derived from the same sequence.

Distinguish heuristics, bounds and exact results. Keep scoring, optimisation and statistical significance independently callable. Distinguish candidate similarity, evidence for homology, inferred family membership and orthology. For evolutionary work, honour biological rootedness, branch-length units and availability, and multifurcations. Never silently invent lengths or resolve polytomies.

## Documentation and comments

Comment code for the maintainer returning years later. Explain each function’s purpose, assumptions and result near its definition. For non-obvious calls, name what the arguments represent, their units, coordinate conventions, ownership and any special values. Explain what each substantive loop accumulates or preserves, why the traversal order matters and why a simpler approach would change correctness, numerical behaviour or cost. For example, explain that a gap counts in the profile denominator to preserve occupancy. Avoid narrating syntax or restating a loop counter. Update comments with the code.

Document the public API in headers and in `docs/`. Headers must support correct calls. Guides should explain prerequisites, inputs, outputs, ownership, errors and examples alongside the scientific methods. Keep implementation contracts beside the relevant code. Explain non-obvious decisions and departures from published algorithms in comments.

Describe the purpose, assumptions, definitions, algorithm, complexity, exactness and limitations of each method. Itemise references with a short account of what each supports. Preserve derivations, rejected alternatives, figures and benchmark evidence where readers need them to extend the work. Keep uploaded papers, model weights, private data and material without redistribution rights outside the repository. Preserve licence notices and provenance.

Write for downstream developers who know their subject but are new to the implementation. Start with the problem, inputs and interpretation. Explain technical terms and define the units, denominator and scope of scores. Use precise academic prose, one Markdown source line per paragraph and short headings. Preserve scientific substance when simplifying the manual.

Give each concept one primary home. Prefer a short, shallow tree to a graph of scattered notes. Extend the existing guide, source, example or test before creating another file or directory. Mirror the guide structure in the Docsify sidebar, linking each page once. Keep internal headings on their page. Link the actual headers and component guides from the entry points. Avoid generated header copies or extra regeneration duties. Keep practical instructions, a tested example and references together.

## Verification

Build with `cmake -S . -B build -DSUMAUMA_BUILD_PYTHON=ON`, then `cmake --build build --parallel 4` and `ctest --test-dir build --output-on-failure`. Check the affected C, CLI and Python paths. For alignment changes, compare both scores and returned paths against an independent reference. Include malformed input, boundaries, ties and numerical extremes.

For dependency or packaging changes, check fetched, local-source and installed Curupixá builds, static and shared libraries as applicable, the [installed C consumer](examples/api.c) and a clean wheel installation. Follow [the build guide](docs/README.md). Measure performance against saved inputs and baseline outputs. Record correctness, timings, memory and limitations alongside significant experiments. Keep benchmark dependencies optional.

Ask before system-wide changes, showing the command. Summarise outcomes without creating another report unless requested.
