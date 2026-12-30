# Contributing to cellid

## Principles

- **`src/` is the reference.** It is Cell-ID 1.5.0 as used by rcell2. Any change that alters
  results is a scientific decision: discuss it first, document it, and update the golden
  reference in the same pull request.
- **Documentation first, changes later.** Documenting `src/` must not change the compiled
  code. Check it with `make check-unchanged`. When functions move between files (the
  reorganization by module), check it function by function with `make check-moved`.
- **Every change goes through a branch and a pull request**, with the CI green before merging.
- **Every finding goes to `docs/behavior.md`**: bugs (`B`), characterized behaviour (`C`), open
  questions (`Q`) and proposed improvements (`M`), each with the evidence that supports it.
  Known-bug tests quote the identifier in their `xfail` reason.

## Versions and releases

Version numbers follow [Semantic Versioning](https://semver.org/), applied to **Cell-ID's
results** (`out_all`, the masks and the other outputs), not to the files:

| Change | Version | Examples |
| --- | --- | --- |
| Outputs unchanged for valid inputs | Patch (1.5.**x**) | Tests, documentation, examples, benchmarks, CI; fixing crashes (B07, B15); clear error messages (B04, B05) |
| New features, default outputs unchanged | Minor (1.**x**.0) | Hard-coded constants turned into parameters with the current values as defaults (M07) |
| Default outputs change | Major (**x**.0.0) | Fixing `neighboring_points()` (B01) or the threshold precision (B08) |

**The golden references are the contract.** A patch or minor release must pass the
golden tests unchanged. Only a major release regenerates them
(`python -m pytest --update-golden`), and its changelog explains what changed in the results
and why.

**A fixed bug is not a change of the default outputs.** When a bug catalogued in
`docs/behavior.md` gave a wrong output (a crash, a hang, a read of invalid memory, or a result
the code did not mean to give), its fix may go in a patch or minor release, provided that the
golden references pass unchanged, a test that fails with the old code pins the fix, and the
**Results** line of the changelog lists each output that changes and in which case (as in
1.6.0). A fix that changes results that users may rely on, agreed as such in the catalogue
(the proposed improvements of `docs/behavior.md`, such as M13), waits for a major release.

Every release:

1. Updates `CHANGELOG.md`: moves *Unreleased* to the new version with its date, with its
   **Results** line (unchanged, or what changed), and what is deprecated.
2. Updates the version number in `docs/conf.py`, `Doxyfile`, `CITATION.cff`
   (`version`, `date-released`) and `.zenodo.json` (`version`, `publication_date`), and
   the authors in both files if they changed.
3. Keeps `docs/behavior.md` in step: fixed bugs lose their `xfail` mark and say in which
   version they were fixed.
4. Is merged with the CI green on Linux, macOS and Windows. macOS does not run on pull
   requests, only after each merge to `main` and by hand (*Run workflow*): check that its
   last run on `main` is green, and run it by hand on a pull request that touches the
   `Makefile`, the reading or writing of TIFF files, or numeric types.
5. Is tagged on `main` and published as a GitHub release, with the notes from the
   changelog:

   ```bash
   git checkout main && git pull
   git tag -a v1.5.0 -m "cellid 1.5.0"
   git push origin v1.5.0
   ```

6. On Read the Docs, the version (`v1.5.0`) is active in **both** projects, `cellid` and its
   Spanish translation `cellid-es`, so its documentation stays available as published;
   `stable` follows the latest release and `latest` follows `main`. Read the Docs activates
   and builds a new tag greater than `stable` by itself when the project receives GitHub's
   webhook. If a version is missing, activate it by hand at
   `https://app.readthedocs.org/dashboard/<project>/version/<tag>/edit/` (the dashboard may
   not list inactive versions).

Packages that use Cell-ID (pyCellID, rcell2) pin a release and move to a new one when they
decide to; a new cellid release never changes their results by itself.

The first release, **1.5.0**, keeps the number of the Cell-ID version it reproduces.
Before releasing, check that `src/` still compiles to the same code as the reference
(`rcell2-cellid`, commit `93e7f09`), file by file:

```bash
git clone https://github.com/darksideoftheshmoo/rcell2-cellid.git /tmp/rc2
git -C /tmp/rc2 checkout 93e7f09
for f in src/*.c; do
  n=$(basename "$f" .c)
  gcc -O2 -g0 -w -ffp-contract=off -c "/tmp/rc2/src/cellID/$n.c" -o "/tmp/$n.ref.o"
  gcc -O2 -g0 -w -ffp-contract=off -c "$f" -o "/tmp/$n.new.o"
  cmp -s "/tmp/$n.ref.o" "/tmp/$n.new.o" && echo "same     $n.c" || echo "CHANGED  $n.c"
done
```

A major release is expected to change it; patch and minor releases are not.

## Code organization

The C code comes from Cell-ID 1.5.0, where it was 14 files, one of them (`segment.c`) with
more than 7000 lines, and most functions communicating through global variables. Since
1.6.0 it is organized in one folder per **module** under `src/` (`src/<module>/`, with its
header `<module>.h`); the global variables shared by several modules are in
`src/core/state.c`, and the parameters that do not change during a run are a structure,
`struct parameters` in `src/core/parameters.h`, passed as `const` to the functions that
read them. The images of the current time point and their size are becoming another,
`struct images` in `src/core/images.h`, module by module. The measurements of the cells go
into one structure per module that produces them, defined in that module's header (the
first, `struct cell_fluorescence` in `src/measurements/measurements.h`, `struct cell_shape`
in `src/geometry/geometry.h`, `struct found_cells` in `src/segmentation/segmentation.h`,
`struct time_background` and `struct cell_history`). `include/cellid.h` is the public interface of the future library; for
now it has `cellid_status`, the status that functions return instead of calling `exit()`,
with the exit codes as values. The Doxygen comments group the functions the same way
(`@ingroup`; one page per module in the manual):

| Module | Responsibility |
| --- | --- |
| `core` | The pipeline: configuration, the loop over the images, the order of the steps |
| `io` | TIFF images, dates and exposure times |
| `segmentation` | Threshold, contours, splitting |
| `regions` | Connected regions of pixels (connected-component labelling) |
| `geometry` | Lists of points, radii, perimeter, circularity, volumes, overlaps |
| `measurements` | Fluorescence, annuli, nucleus, vacuole, background |
| `tracking` | Tracking between time points, recombination |
| `corrections` | Illumination, dark and flat images, alignment |
| `output` | out_all, masks, PAW, individual cells, annotated images |
| `fret` | Split images |
| `legacy` | Unused code |

**Plan.** From 1.6.0 on, the code is reorganized along these modules: one folder and one
header per module,
`core` being the only one that knows the order of the steps, the other modules receiving
their data as arguments instead of global variables, and the modules built as a library
that the `cell` program calls. The aims are code that can be read, tested and extended
module by module, and a library that pyCellID and rcell2 can call. It is done in stages,
one module per pull request: first moving the functions verbatim, then giving each module
its own data, its error statuses and its tests. Results do not change (a minor version,
1.6.0). It does not wait for rcell2: 1.5.1 is the last release with the file structure of
Cell-ID 1.5.0, and rcell2 can take its C code from it or join a later release. The design,
with the reasons and the sources behind each decision, is in
`docs/developer/reorganization.md` ("Reorganizing the code by module" in the developer
guide).

New functions go to their module from the start, with a Doxygen comment and its `@ingroup`.

## Deprecation policy

Removing a feature never surprises anyone:

1. **It is announced** in a minor or patch release: the changelog lists it under
   *Deprecated*, its Doxygen comment gets `@deprecated` (the manual lists them on their own
   page) and, when possible, Cell-ID prints a warning when it is used.
2. **It is removed** only in the next major release, never before.

Code that nothing calls (module `legacy`) can be removed in the next major release without
a warning, since no input can reach it. In 1.5.0 nothing is deprecated yet: the candidates
(for example the PAW output, or pairing by acquisition time as the default) are decided
before the release.

## Authorship

The authors of cellid follow the Research Software Alliance's guidance on research
software authorship (2026) and the FORCE11 software citation principles (2016):

- **Authors** made a substantial contribution to the software itself: its conception, its
  code, documentation, tests or build, its maintenance, or its sustainability (direction,
  funding). As a derivative of Cell-ID, cellid keeps the authors of the code it comes from:
  Andrew Gordon (Cell-ID) and the authors declared by rcell2.cellid.
- **Contributors** helped without reaching that threshold, or in a role such as leading the
  project; Zenodo lists them with their role.
- **Articles are cited, not added as authors**: co-authors of papers about Cell-ID who did
  not work on the code are credited through the references of `CITATION.cff`.
- **Everyone listed agreed to be listed.** A new author is added after a substantial
  contribution, with their agreement, in the next release.

Authors are listed in `CITATION.cff` and, with the contributors, in `.zenodo.json`, which
Zenodo reads instead of `CITATION.cff` when it archives a release: **keep both in step**.

### Use of AI tools

Part of the build, tests and documentation of cellid was written with the assistance of an
AI tool (Claude, by Anthropic), reviewed and applied by the maintainers. AI tools are not
authors.

## Language

Code, comments and documentation in `src/` and `tests/` are in English. The exercises
(`ejercicios/`) are learning material and are written in Spanish.

## Documentation (Doxygen)

Document functions with Doxygen comments (`/** ... */`). Public functions are documented in
their header (`.h`); `static` helpers in the `.c` file.

```c
/**
 * @brief One-line summary.
 *
 * Longer description, if needed.
 *
 * @param name  Meaning of the parameter.
 * @return      Meaning of the return value.
 * @bug         Known problem (it appears in the "Bug List" page of the manual).
 */
```

Build the Doxygen manual with `make docs` (`docs/build/html/index.html`), or the whole
documentation site with `make site` (`docs/_build/html/index.html`; needs
`pip install -r docs/requirements.txt`). The site has a user guide (`docs/user/`) and a
developer guide (`docs/developer/`); Read the Docs builds it from `.readthedocs.yaml`.
Pages are Markdown (MyST). Write user pages for biologists: what to do and what to expect,
with the catalogue codes (B, C, P) as evidence.

The home page and the user guide are also published in Spanish, from the translation
files in `docs/locale/es/LC_MESSAGES` (one `.po` file per page; the developer guide stays
in English). When you change an English page:

1. `make translations` updates the `.po` files: each new or changed paragraph appears
   with an empty or `fuzzy` translation, and stays in English on the Spanish site until
   it is translated.
2. Translate those entries (`msgstr`) and remove the `fuzzy` mark. The Spanish pages are
   written in a neutral, impersonal register ("conviene revisar el log").
3. `make site-es` builds the Spanish site (`docs/_build/html-es/index.html`) to check it.

Read the Docs builds the Spanish site as a translation project (`/es/`, project
`cellid-es`), from the same `.readthedocs.yaml`. Each of the two projects needs its own
webhook in GitHub (repository *Settings → Webhooks*, with push and tag events), whose URL
comes from the project's *Admin → Integrations* (*GitHub incoming webhook*), and its
default branch set to `main`. On `cellid-es` the dashboard shows *"Unable to attach
webhook"*: Read the Docs could not create the webhook itself, so it was added by hand in
GitHub; a delivery with status 200 there means it works.

## Code style (new code)

- C11 (`-std=c11`), compiled with `-Wall -Wextra` and no warnings.
- Never remove `-ffp-contract=off` (`FP_FLAGS` in the `Makefile`): without it, compilers
  that fuse multiply-add operations change Cell-ID's results (C81).
- Formatting with `clang-format` (`.clang-format` at the root); check with `make format-check`.
  `src/` is excluded: the original code keeps its format so that its history stays readable.
  New modules are not: `src/memory/` is checked.
- Initialise every variable when it is declared.
- Use `const` for anything a function does not modify, and `static` for internal helpers.
- No global variables in new code: everything a function needs comes in as a parameter.
- Always use braces, even for one-line `if`, `for` and `while` bodies.
- No magic numbers: give constants a name (`#define` or `static const`).
- Check everything that can fail: return values of `malloc` and `fopen`, array bounds.
- Return statements: a function may return early while it holds no resources (an argument
  that fails a check, a lookup that finds what it searches). Once it has allocated memory
  or opened a file, it has a single exit at the end, where those are freed or closed.

## Tests

The test suite runs the `cell` executable from the outside, with pytest. Install its
dependencies once (`pip install --group test`, pip >= 25.1), then run `make test`. Modules
that receive their data as arguments also have a test of their own, in C (see "Tests of a
module" below); pytest runs those too.

### Layout

| Path | Contents |
| --- | --- |
| `tests/cellid_testing/synth.py` | Synthetic images with known ground truth (cells, bright field, fluorescence) |
| `tests/cellid_testing/runner.py` | Writes images, lists and parameters, runs `cell`, returns a `Run` |
| `tests/cellid_testing/outputs.py` | Readers for `out_all`, `out_bf_fl_mapping`, masks and the log |
| `tests/cellid_testing/compare.py` | Table comparison with a numeric tolerance |
| `tests/cellid_testing/matching.py` | Pairs found cells with synthetic cells |
| `tests/conftest.py` | Fixtures: the `cell` binary (`$CELLID_BIN` or `./cell`) and `run` |
| `tests/test_*.py` | The tests, one file per topic |
| `tests/c/test_<module>.c` | Tests of one module, in C; `tests/test_modules.py` compiles and runs them |
| `tests/data/` | Stored reference images and the golden `out_all` |

Every run happens in a temporary directory: tests never write into `tests/data`.

### Kinds of tests

- **Ground truth**: synthetic images where the right answer is known (number of cells,
  areas, exact fluorescence on flat images, tracking of shifted cells).
- **Characterization**: document current behaviour that is surprising but not decided to
  be wrong (for example, regions under 75 pixels are never found). Their docstring says why.
- **Known bugs**: `@pytest.mark.xfail(strict=True, reason="Known bug: ...")`. They assert
  the *correct* behaviour, so they fail today. `strict=True` makes them fail loudly if
  they start passing: when a bug is fixed, remove the mark.
- **Regression (golden)**: `out_all` on the stored images must match
  `tests/data/expected/out_all`, numbers within a relative tolerance of 1e-5 (the same
  binary can print a different last digit on different CPUs). If a change to `src/` is
  meant to change results, run `python -m pytest --update-golden` and explain why in the
  commit message.

### Coverage

`make coverage` builds an instrumented `cell` in `build-cov/`, runs the suite and writes
`build-cov/coverage.html` (needs `pip install --group coverage`). The CI publishes the
report as an artifact.

### Memory checks

`make sanitize` builds `cell` with AddressSanitizer and UndefinedBehaviorSanitizer in
`build-asan/` and runs the suite with it: a memory error or undefined behaviour stops
Cell-ID, and the test that ran it fails. Tests that expect a crash today check
`result.crashed`, which also recognises sanitizer reports. The CI runs it in its own job.

### Benchmarks

`make bench` measures the time and the peak memory of Cell-ID on three workloads: the real
time course, one large image (1024 × 1536) and a series of 30 time points. Each workload
runs five times and the median time is shown. Before a change to `src/` that could affect
speed or memory, run it on your machine before and after, and mention the result in the
pull request. Times are only comparable on the same machine; the CI shows them on each
run as a rough reference.

### Tests of a module

`tests/c/test_<module>.c` is a C program compiled together with `src/<module>/*.c` only, and
the modules it uses (`DEPENDENCIES` in `tests/test_modules.py`), so it also checks that the
module needs nothing else to link. A function of another module can be replaced by a simple
version in the program itself (`test_fret.c` defines `point_malloc()`). It builds small inputs by hand,
calls the module's functions and prints one line per check (`ok` or `FAIL`), returning 1
if any check fails. No test library: a `check()` function of a few lines is enough.
`tests/test_modules.py` compiles each program with `$CC` and `$CELLID_TEST_CFLAGS` (plus
`-ffp-contract=off`, `$CPPFLAGS`, `$LDFLAGS` and the libraries of Cell-ID, as the Makefile)
and runs it in a temporary folder, where it can write files; `make sanitize` compiles them
with the sanitizers. A module gets its program when its data come through arguments (stage
2 of docs/developer/reorganization.md). The code follows `.clang-format`
(`make format-check`).

### Writing a new test

1. Build the input with `synth` (or load an image from `tests/data`).
2. Run it with the `run` fixture: `result = run(images, bf_list, fl_list)`.
3. Read the outputs with `outputs` and assert one property per test.
4. Name the test after the behaviour it checks: `test_cells_touching_the_image_edge_are_discarded`.
