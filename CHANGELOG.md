# Changelog

All notable changes to cellid. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow the policy in
`CONTRIBUTING.md` ("Versions and releases"): what decides the version number is whether
**Cell-ID's results** change.

Every release states its **Results** status: whether `out_all` and the other outputs can
differ from the previous release for the same inputs and parameters.

## [Unreleased]

### Changed

- The DOI of 1.6.0 (10.5281/zenodo.25770297) is in `CITATION.cff` and the README.

## [1.6.0] - 2026-12-29

**Results:** unchanged for bright-field images (`image_type brightfield`), the usual
workflow: the golden references pass unchanged. Every output that changes is a catalogued
bug fixed (`CONTRIBUTING.md`, "Versions and releases"), in these cases:

- FRET split images over time stopped at the second time point and now give results (B31).
- With `image_type metamorph_deconvolution`: an image that is not square, with a zero border,
  no longer keeps a cell cut by the bottom border (taller images) and no longer reads past
  the image (wider ones) (B52); an image where no region has the size of a cell no longer
  takes its cut from memory never set (B50); an image without very small regions gives no
  cells, with a warning, instead of running for ever (B47).
- With `do_recombination` and a mask option (`-l`, `-i`, `-m`), the `COMBINE_` image encodes
  the contours with the cellID (B48), and with more than one bright field every `COMBINE_`
  image is written (B45).
- With a FRET split image and `third_image vacuole_label`, the third image's `.out.tif` no
  longer draws the nucleus in the cells of one half only (B53).
- With `do_recombination` and `-t`, a bud merged into its mother has no rows of its own in
  `out_all_masks.tsv.gz`: its pixels are in the mother's. Its rows followed the mother's
  contour and invalid memory (B49).

The other fixes turn a crash, a hang or a read of invalid memory into an exit code or a
warning.

### Changed

- First step of the reorganization by module (`docs/developer/reorganization.md`):
  `fit.c` and `oif.c`, with their headers, moved verbatim to `src/legacy/` (code nothing
  calls). The Makefile builds `src/*/*.c` too, Doxygen reads `src/` recursively, and
  `make check-unchanged` recognises files moved to a module folder. The compiled code is
  the same.
- The other 16 functions of `legacy` moved verbatim from `segment.c`, `fl_dist.c` and
  `nums.c` to `src/legacy/legacy.c`. The variables and functions they use are declared in
  the headers of those files, marked as transitional. The build adds `-Isrc`. The compiled
  code of every function that stays is the same.
- Module `fret` moved to `src/fret/`: `split_and_overlap.c`, its header (now `fret.h`) and
  `copy_cell_for_split_regions()` from `segment.c`, with the four variables of the split
  line. `make check-moved` compares with inlining turned off, since a move across files
  changes what the compiler can inline.
- Module `regions` moved to `src/regions/`: `contiguous.c` and its header (now
  `regions.h`). Its functions have their own page in the C reference, apart from
  segmentation.
- Module `io` moved to `src/io/`: `date_and_time.c`, `tif.c`, and the functions of `nums.c`
  that write numbers and dates as text (now `format.c`). One header, `io.h`, replaces
  `tif_routines.h` and `date_and_time.h`. `read_image_list()` is documented under `core`.
- Module `corrections` moved to `src/corrections/`: `flatten.c`, `align_image.c` and the
  alignment of cells to the fluorescence image from `segment.c` (now `corrections.c`).
  One header, `corrections.h`, replaces `flatten.h` and `align_image.h`.
- Module `output` moved to `src/output/`: `nums.c` and the functions of `segment.c` that
  write out_all, the masks, the individual cells and the annotated images (now
  `output.c`). One header, `output.h`, replaces `nums.h`.
- Module `tracking` moved to `src/tracking/`: following cells between time points and
  recombining buds, with the variables only it uses (now `tracking.c`, `tracking.h`).
- Module `measurements` moved to `src/measurements/`: `fl_dist.c` and the functions of
  `segment.c` that measure fluorescence, annuli, nucleus, vacuole and background (now
  `measurements.c`). One header, `measurements.h`, replaces `fl_dist.h`.
- Module `geometry` moved to `src/geometry/`: `fft.c`, `fft_stats.c` and the functions of
  `segment.c` on contours and lists of points, `find_interior_points()` included (now
  `geometry.c`). One header, `geometry.h`, replaces `fft.h` and `fft_stats.h`. `make
  check-moved` turns off gcc's analyses across functions, which changed the code of
  functions whose callees moved to another file.
- The shared state moved to `src/core/`: the global variables that several modules use and
  `load_global_arrays()`, which reserves them (now `state.c`), and their declarations
  (`segment.h`, now `state.h`).
- Module `segmentation`: what was left of `segment.c`, moved whole to
  `src/segmentation/segmentation.c`, with its header `segmentation.h`. This completes the
  first stage of the reorganization: every function is in its module's folder.
- Module `fret` no longer ends the program: its two internal errors return a status,
  `cellid_status` (new `include/cellid.h`, whose values are the exit codes), and `cell`
  still ends with exit code 9. Neither error can happen with images of 200 rows or more.
- The 8 parameters that do not change during a run are no longer global variables: they
  are `struct parameters` (`src/core/parameters.h`, with the constants of `image_type.h`),
  which `main()` fills and passes as `const` to the functions that read them.
  `parameters.h` and `image_type.h` are removed.
- The images of the current time point and their size start to be passed as a structure,
  `struct images` (`src/core/images.h`), filled by `load_global_arrays()`: modules
  `output`, `measurements`, `tracking`, `corrections` and `segmentation` read it instead of
  the global variables. The global `d` and `third_image` are removed; the size stays for
  `geometry`, and `c` and `fl` for two functions of `legacy` (M16).
- What module `measurements` measures in each cell (fluorescence, areas, nucleus, vacuole,
  local background: 23 arrays) is a structure, `struct cell_fluorescence`, instead of
  global variables; module `tracking` reads it as `const`.
- The FRET split regions (`fret_labels`) are part of `struct images` instead of a global
  variable.
- What module `geometry` measures in each cell (centre, axes, volumes, perimeter, surface,
  FFT ratio: 18 arrays) is a structure, `struct cell_shape`, instead of global variables.
- The map of marked pixels used to compare cells (`over`, `overlap_value`) is a structure,
  `struct overlap_map`, passed to the 15 functions that use it, instead of global
  variables; `legacy` has its own.
- The cells found in each image (contours, rings, counts and the FRET copies) are a
  structure, `struct found_cells`, instead of global variables.
- The background of each time point is a structure, `struct time_background`, instead of
  global variables.
- The cells followed over time (`cs`, `n_known`) are a structure, `struct cell_history`,
  instead of global variables: no data of the cells is a global variable any more.
- The threshold cuts of segmentation (`cut`, `cut_high`, `cut_low`) are private to
  `segmentation.c` (`static`).
- `recalculate_internal` is a local variable of `main()` passed to
  `internal_structure()`, instead of a global variable.
- The split cuts of each image (`max_d_over_s_cut`, `max_split_d_over_minor`) are local
  variables of `main()` passed to `find_cells()` by value, instead of global variables.
- Segmentation and geometry each have their own scratch array (`work_array`) instead of
  sharing a global one; the map of marked pixels knows its size, and the functions of
  geometry that need the size receive `struct images`. Only `legacy` reads the global size.

### Fixed

- FRET split images over time: at the second time point Cell-ID stopped with *"Cell with
  ID 1000 exceeds the max amount in FRET type images"* and exit code 1, because tracking
  compared the cells with their copies in the other half (numbered from 1000). The copies
  are skipped again, as in the original code; the cells keep their numbers over time
  (B31).
- Images Cell-ID cannot read are refused with exit code 4 instead of being read wrongly:
  more than one sample per pixel (a 16-bit RGB image wrote outside memory, an 8-bit one
  gave mixed rows, B35), more pixels than an `int` counts (B36) and tiled images (read as
  uninitialized memory, B37). The TIFF reader checks its memory reservations.
- Damaged TIFF files no longer stop Cell-ID when pairing by time: a tag directory without
  tags made it crash and one pointing back to an earlier directory made it loop for ever
  (B38); the time of that image is then missing, as for a file without DateTime. Reading
  the exposure no longer writes outside memory when `Exposure: ` is not followed by a space
  (B33). A small memory leak for each image whose tags were read is gone.
- A FRET split image of fewer than 200 rows stops Cell-ID with exit code 4 and a message,
  instead of writing outside memory (B34).
- When the measurements cannot be written (`out_all`, or a file of `paw_output`), Cell-ID
  stops with exit code 7 instead of ending with 0 without them; the message names the
  file that failed (B40).
- With `do_recombination`, images in a folder and more than one bright field, every
  `COMBINE_` image is written next to its bright field; only the last one was (B45).
- A flat (`-F`) that cannot be opened, or has another size than the images, stops
  Cell-ID with exit code 4 or 6; the next image of its channel crashed (B46).
- With a mask option (`-l`, `-i`, `-m`) and `do_recombination`, the `COMBINE_` image encodes
  the contours with the cellID, as the bright-field `.out.tif` does: one contour for a mother
  and its merged bud, with the mother's cellID. They were drawn with one value (B48).
- With `image_type hexagonal_grid`, an image that is not square with a side that is a power of 2
  stops Cell-ID with exit code 6 and a message; it crashed. On a square image with such a side,
  the image is now copied for the Fourier transform: a typo in the loop copied nothing (B44).
- With `image_type metamorph_deconvolution`, an image without very small regions (one without
  noise, for instance) no longer makes the search of the cut run for ever: it gives no cells,
  with a warning (B47). When no region has the size of a cell, the cut no longer uses a value
  never set; nine cells of about 1500 pixels, missed before, are found (B50).
- The log line *"Cut-max=…, Cut-min=…"* is printed only for `image_type hexagonal_grid`, the only
  type that sets those values; for the others it printed whatever was in memory (B39).
- With `image_type hexagonal_grid`, the memory of the Fourier transform (16 bytes per pixel) is
  freed after each bright field; it was lost (B51).
- With `image_type metamorph_deconvolution` and an image that is not square, the search for a
  zero border no longer reads past the image (wider images) or skips its lower rows (taller
  images, where a cell cut by the bottom border was kept); square images are not affected (B52).
- When the masks file of `-t` (`out_all_masks.tsv.gz`) cannot be written, Cell-ID says so and ends
  with exit code 7; the masks were lost without a message and it ended with 0 (B41).
- With a FRET split image, the copy of each cell in the other half gets the nucleus drawn in the
  third image's `.out.tif` in the same case as the cell itself, only with
  `third_image nuclear_label`; with `vacuole_label` one half was drawn and the other not (B53).
- With `do_recombination` and `-t`, writing the masks file no longer follows the contour of a
  merged bud, part of it freed and part joined to the mother's: the bud got rows from the
  mother's contour and from invalid memory, and under valgrind Cell-ID crashed. The merged bud
  now has no rows of its own (B49).
- Cell-ID without arguments shows its help and ends with exit code 0; it looked for
  `parameters.txt` and stopped with exit code 7 (B42).
- `--param=name` reads the parameters file `name`; it read `aram=name` (B43). `--param name`
  and `-p name` worked already.

### Added

- Design of the reorganization of the code by module for 1.6.0
  (`docs/developer/reorganization.md`): modules and layout, data, the library interface,
  errors, tests per module and security. CONTRIBUTING points to it.
- `make check-moved` (`tests/check_functions_unchanged.py`): compares the compiled code of
  `src/` with `main` function by function, so that moving functions between files can be
  checked. It compares gcc's intermediate code before optimization (GIMPLE, as gcc reads
  each function), which depends only on the function's own text and declarations, not on
  the rest of the file; moved functions must have the same code too.
- Tests of a single module, in C (`tests/c/test_<module>.c`, run by
  `tests/test_modules.py`), compiled with the files of that module only. The first one is
  for `regions`. `make sanitize` builds them with the sanitizers.
- Test program of module `io` (`tests/c/test_io.c`): dates and times, TIFF images written
  and read back, exposure. The module tests are linked with libtiff and run in a
  temporary folder. Two bugs found and documented (B32, B33).
- Test program of module `fret` (`tests/c/test_fret.c`), compiled with `regions`. One bug
  found and documented (B34).
- Exit code 5, which was in no document: a flat image (`-F`) without acquisition time when
  pairing by time. Now in the exit codes of the manual (English and Spanish), in C06, in
  `cellid_status` (`CELLID_ERR_TIME`) and in a test; open question Q08 on whether a flat
  needs a time (processed flats may lose their metadata).
- `SECURITY.md`: what counts as a vulnerability, how to report it privately, and which
  versions get fixes.
- First tests of FRET split images, on a synthetic split image (`test_fret.py`): how the
  copies are numbered (C101) and tracking over time (B31). Q07 updated.

- `.zenodo.json` gave Zenodo version 1.5.0 and the date of 1.5.0 for the 1.5.1 record. It no
  longer sets a version or a date: Zenodo takes them from each release. The DOI of 1.5.1
  (10.5281/zenodo.25169764) is in `CITATION.cff` and the README.

The suite has 311 tests: 294 pass and 17 are expected failures (known bugs).

### Deprecated

- Nothing.

## [1.5.1] - 2026-12-11

**Results:** unchanged for valid inputs: the golden references pass unchanged. The fixes
are listed under *Fixed*. What changes is how Cell-ID ends on invalid inputs: it stops
with a message and an exit code where it used to crash, go on silently or exit with 0.
New exit codes: 2 invalid parameters file, 8 a list or a name beyond Cell-ID's limits,
9 internal error (see "How Cell-ID runs").

pyCellID 0.5.0 and earlier accept only Cell-ID 1.5.0; use pyCellID 0.5.1 or later with
this version.

This is the last release with the file structure of Cell-ID 1.5.0; from 1.6.0 on, the code
is reorganized by module (`CONTRIBUTING.md`). rcell2 can take its C code from this release.

### Added

- DOI of the software on Zenodo: 10.5281/zenodo.24765091 for all versions,
  10.5281/zenodo.24765092 for 1.5.0; badge in the README and `doi` in `CITATION.cff`.
- Parameter reference for the eight basic parameters (user guide), with examples on the test
  images, and tests of how `parameters.txt` is read (B21-B23, P10-P12).
- Parameter reference for the nucleus parameters (radii, `force_nucleus_in_center`,
  `third_image`), verified on the nucleus example (P13, P14, B24); Q04 resolved (C55).
- Parameter reference for the alignment parameters, verified on the real time course
  (C47, C48, P15-P17, B25): `align_individual_cells` moves contours of cells that did not
  move and makes cells lose their number.
- Parameter reference for the recombination parameters, verified on the nucleus example
  (C96-C98, P18, P19, B26): the order of `recombination_all_new_cells` and
  `recombination_fl_per_a_nucleus` changes the result.
- Parameter reference for the outputs and the other parameters (C99, P20-P22, B27, B28),
  which completes the reference of the 31 parameters.
- User guide: "How Cell-ID runs" (options, steps with their log lines, exit codes) and,
  in "Reading the results", every output file, `out_bf_fl_mapping` and the column groups
  of `out_all`. B29: an annotated image that cannot be written crashes Cell-ID, which
  makes recombination crash with images in a folder.
- Column reference of `out_all` in "Reading the results", with the shape, volume and
  local-background columns verified on synthetic cells of known size (C35-C38).
- Spanish translation of the home page and the user guide (`docs/locale/es`), published
  by Read the Docs under `/es/`; `make translations` and `make site-es`.
- Developer guide: "Where each value comes from", the function that computes each column
  of `out_all`, the image it is measured on, its catalogue entries and its tests. The
  Doxygen comment of each of those functions names the columns it produces
  ("Columns of out_all").
- Catalogue: B30, `f.bg` is written as -1000000 when the histogram of the background has
  no clear peak (uniform noise, two levels), with only a message in the log; xfail test
  and a note in "Reading the results".
- Catalogue: C100, saturated pixels in the bright field. Scattered ones move the
  thresholds a little; a saturated region of cell size (an artifact) is found as one more
  round cell. Tests and a point in the checklist.
- Contributing: the rule for return statements (early returns while a function holds no
  resources, a single exit once it holds memory or files). M16, removing the code that
  nothing calls (19 functions, about 1,750 lines), is planned for 2.0.0, as the
  deprecation policy says.

### Fixed

- `parameters.txt` is read strictly (M27, M02): every line must be a known name with the
  values it takes, an optional note after `#`. Misspelt names (B04), unreadable values
  (B22), whole numbers that are not decimal (B21) and unknown words in `image_type`
  (B23), `bf_fl_mapping` (P12), `third_image` (P14) and `fret` are listed with their line,
  and Cell-ID stops with the new exit code 2; a missing parameters file stops it with exit
  code 7 (B05). A cut with one number (P18) and `append_output` without its number (P20)
  are errors too. **Results:** unchanged for valid files; the golden tests pass unchanged.
- When the output files cannot be opened, the message printed a buffer that was never
  written (*"Couldn't open X output files: …"*); it now names the files.
- An annotated image that cannot be written no longer crashes Cell-ID: the log says so and
  the run goes on (B29, M32). With `do_recombination`, the `COMBINE_` image is written next
  to the bright-field image, so recombination works with images in a folder; before, it
  always crashed there. **Results:** unchanged; only the place of `COMBINE_` images with a
  folder changes.
- `metamorph_deconvolution` no longer writes past the end of the stack of the region search
  (B20, M26): the stack was one place short when a region covers the whole image. Cell-ID
  no longer aborts in this mode, and the sanitizers report no memory error in the test
  suite. **Results:** unchanged where Cell-ID ran normally.
- The image lists and the `-o` name are checked against Cell-ID's limits (M05): more than
  1000 images in a list (B07), a name longer than 499 characters (B15) or a TIFF image
  given instead of a list, e.g. to `-D` (B06), stop Cell-ID before reading any image, with
  the new exit code 8. Before, they overflowed fixed buffers. The buffers for the names
  built from them (`.out.tif`, `COMBINE_`, the `-o` tables) have room for their
  suffixes, and the help says that `-D` and `-F` take lists. **Results:** unchanged for
  lists within the limits.
- A bright-field image whose thresholds are not finite (very bright and nearly uniform,
  B18, or black) is still skipped, but the log now says so. The crash that B18 described came from B20,
  fixed above. **Results:** unchanged.
- Exit codes and messages (M14, M18, M25, M31):
  - a negative `append_output` is an error of the parameters file, exit code 2 (B27);
  - a third-image list (`-g`) of another length than the fluorescence list stops Cell-ID
    with exit code 3, before reading any image (B19);
  - internal errors exit with the new code 9 instead of 0 (B16);
  - the help says that `-l` is off by default (B13).

  **Results:** unchanged.
- Tutorial: the first analysis subtracts `f.bg`, as "Reading the results" advises; without
  it the two channels looked alike. "How Cell-ID runs" says that the shape columns come from
  the bright field. C95 names the recombination cuts, not the placement of the nucleus.
- Catalogue (P07) and parameter reference: the size limits compare `num.pix`, not
  `a.tot` (equal in practice, C38); the test is now `test_size_limits_apply_to_num_pix`.
- Catalogue and code comments: `f.nucl` is the disc of `nucleus_radius_3` (not a fixed
  4 pixels), and `third_image vacuole_label` does not leave the vacuole out of the sums.
- The C reference lists the four functions that use `struct complex` with their signatures;
  the documentation site builds without warnings.
- The deconvolution test no longer fails on systems where B20 makes Cell-ID abort; it is an
  expected failure there.
- Changelog of 1.5.0: four items of *Added* had been listed under *Deprecated*.

The suite has 232 tests: 215 pass and 17 are expected failures (known bugs).

### Deprecated

- Nothing.

## [1.5.0] - 2026-12-02

First release of cellid: the C code of Cell-ID 1.5.0, with a build, a test suite, a
behaviour catalogue and documentation.

**Results:** identical to Cell-ID 1.5.0 as distributed with rcell2
(`rcell2-cellid`, commit `93e7f09`). The C code in `src/` has not changed; only comments
were added. Verified on Linux x86-64 with gcc 13:

- the 33 source files are the same set; the 19 headers are byte-for-byte identical, and the
  11 `.c` files that differ in text compile to identical object code (each file compiled
  from both trees with `-O2 -ffp-contract=off`);
- rcell2-cellid built with its own Makefile and this repository's `cell` write
  byte-for-byte identical `out_all` (and masks) on the three example data sets: the
  synthetic images, the real time course and the nucleus example.

### Added

- Build with `make`, always with `-ffp-contract=off` so results are identical on every
  platform (C81); continuous integration on GitHub Actions.
- Test suite (pytest) that runs the `cell` executable from the outside: synthetic images
  with known ground truth, real time-course images, golden references of `out_all`,
  known bugs as `xfail` tests, and the effect of the main parameters.
- Coverage of `src/` (gcovr) shown on every CI run; tests under AddressSanitizer and
  UndefinedBehaviorSanitizer.
- Behaviour catalogue (`docs/behavior.md`): known bugs (B), characterized behaviour (C),
  parameters (P), open questions (Q) and proposed improvements (M), each with its evidence.
- Documentation site (https://cellid.readthedocs.io): user guide, developer guide, C
  reference from the Doxygen comments and the full Doxygen manual.
- Doxygen comments for all 103 functions, grouped by module (core, io, segmentation,
  geometry, measurements, tracking, corrections, output, fret, legacy); the C reference of
  the documentation follows those modules. 20 functions that nothing calls are listed under
  `legacy`.
- Code organization plan, deprecation policy and authorship policy (`CONTRIBUTING.md`);
  authors and contributors in `CITATION.cff` and `.zenodo.json`.
- Tutorial (from images to a first analysis) with build instructions for Linux, macOS
  (Homebrew) and Windows (WSL or MSYS2); CI jobs on macOS and Windows.
- Nucleus example (`tests/data/nucleus`: bright field, a histone marker and two other
  channels) with tests that validate the nucleus on real images, and a user guide page on
  measuring the nucleus.
- Benchmarks of time and peak memory (`make bench`), shown on every CI run.
- C exercises for learning (`ejercicios/`), formatting rules (`.clang-format`),
  `CONTRIBUTING.md`, `CITATION.cff`.

### Known issues

- The 20 known bugs are listed in `docs/behavior.md` (B01-B20), each with its test or
  evidence; none is fixed in this release, so results stay identical to rcell2's.
- **B20** is the only memory error the sanitizers report: the region search overflows its
  stack in `metamorph_deconvolution` mode.

### Not covered by the tests

- **FRET split images** (module `fret`): no example images; a first synthetic attempt did
  not give cells (Q07).
- **Olympus `.oif` files**: Cell-ID contains a reader, but nothing calls it (C08).
- **Unused code** (module `legacy`, 20 functions): it cannot be executed.
- Open questions Q02 to Q07 in `docs/behavior.md`.

The suite has 128 tests: 112 pass and 16 are expected failures (known bugs).

### Deprecated

- Nothing.

[Unreleased]: https://github.com/pyCellID/cellid/compare/v1.6.0...HEAD
[1.6.0]: https://github.com/pyCellID/cellid/compare/v1.5.1...v1.6.0
[1.5.1]: https://github.com/pyCellID/cellid/compare/v1.5.0...v1.5.1
[1.5.0]: https://github.com/pyCellID/cellid/releases/tag/v1.5.0
