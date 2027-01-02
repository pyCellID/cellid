# Reorganizing the code by module (design, 1.6.0)

**Status:** agreed on 2026-12-15, before any code moves. Each step below is its own pull
request; this page is updated when a decision changes.

From 1.6.0 on, the C code is reorganized by **module**, so that it can be read, tested and
extended one module at a time, and so that other programs (pyCellID, rcell2) can use it as a
library. **Results do not change**: the test suite, the golden references and the
sanitizers check every step, and `out_all` stays what 1.5.1 writes, within the tolerance of
the golden references (bug fixes apart, each with its catalogue entry).

## Where the code was (1.5.1)

Before the reorganization, `src/` held the files of Cell-ID 1.5.0: 16,766 lines in 14 `.c` and 19 `.h` files.
`segment.c` alone had 8,773 lines and functions of seven modules. The modules existed only
in the Doxygen comments (`@ingroup`, one page per module in the manual):

| Module | Functions | Files today |
| --- | --- | --- |
| `core` | 6 | `cell.c` 5, `segment.c` 1 |
| `io` | 12 | `date_and_time.c` 6, `nums.c` 3, `tif.c` 2, `cell.c` 1 |
| `segmentation` | 16 | `contiguous.c` 9, `segment.c` 7 |
| `geometry` | 22 | `segment.c` 17, `fft.c` 3, `fft_stats.c` 2 |
| `measurements` | 5 | `segment.c` 3, `fl_dist.c` 2 |
| `tracking` | 7 | `segment.c` 7 |
| `corrections` | 8 | `flatten.c` 4, `align_image.c` 2, `segment.c` 2 |
| `output` | 8 | `segment.c` 7, `nums.c` 1 |
| `fret` | 4 | `split_and_overlap.c` 3, `segment.c` 1 |
| `legacy` | 20 | `segment.c` 14, `fit.c` 2, `fl_dist.c` 2, `nums.c` 1, `oif.c` 1 |

Measured on `main` after 1.5.1 (the call graph and the use of global variables were read
from clang's syntax tree, `clang -Xclang -ast-dump=json`; `legacy` excluded):

- **Calls go mostly down**, to `geometry` and `io`. Six call sites go up or sideways:
  `find_cells()` calls the FRET functions and `flatten_image()`; the shape statistics and
  the recombination call `find_interior_points()`; `find_vacuole()` and
  `find_split_regions()` call `do_contiguous_search()`.
- **The real coupling is data.** Of 186 global variables used by live code, 37 are used by
  a single function (they can become local), 58 by a single module (they can stay private
  to it) and **91 by two or more modules**. Those 91 are: 58 arrays describing the cells of
  the current image (one array per measurement, indexed by cell), 12 configuration values,
  8 describing the current image, 5 the cells over time, 4 work arrays and 4 the FRET split.

So ordering the code is, above all, giving each module its own data.

## Modules

The modules of the table stay, with two changes decided by what the code does:

- **`regions`, a new module**: `contiguous.c` (`do_contiguous_search()` and its helpers,
  9 functions). It groups the neighbouring pixels of an image that meet a criterion
  (connected-component labelling, Rosenfeld and Pfaltz 1966). It depends on no other file
  of Cell-ID, and segmentation, the vacuole and FRET use it, so it is not part of
  segmentation.
- **`find_interior_points()` moves to `geometry`**: it turns a contour into the pixels
  inside it, an operation on contours, like the rest of `geometry`.

`core` is the only module that knows the order of the steps. Today `find_cells()` also
directs steps (it calls FRET and the flattening); that part moves to `core`.

## Target layout

```text
include/
  cellid.h       the public interface of the library
src/
  core/          main loop, options, parameters file, image lists, the order of the steps
  io/            TIFF, dates and exposure times, number formatting
  regions/       connected regions of pixels
  memory/        cellid_malloc(): every reservation of memory (since 1.6.0, after the release)
  geometry/      contours and lists of points, interior, radii, perimeter, volumes, FFT
  segmentation/  threshold, finding and splitting cells, overlaps
  corrections/   flattening, dark and flat images, alignment
  measurements/  fluorescence, annuli, nucleus, vacuole, background
  tracking/      tracking between time points, recombination
  output/        out_all, masks, PAW, individual cells, annotated images
  fret/          split images
  legacy/        code nothing calls (removed in 2.0.0, M16)
  cell.c         the program: options in, exit code out
```

- One folder per module (the "merged header" variant of the Pitchfork layout): each folder
  has its `.c` files and one header, `<module>.h`, with the functions other modules may
  call. Large modules keep several files; small ones have one.
- A module includes only the headers of the modules it uses, so the `#include` lines show
  the dependencies. **Dependencies only go down:** clients → `cellid.h` → `core` → domain
  modules (`fret`, `corrections`, `segmentation`, `measurements`, `tracking`, `output`) →
  base modules (`geometry`, `regions`, `io`, `memory`). No module calls one above it;
  `memory` depends on nothing, since every module, the base ones included, reserves
  memory.
- **A library and a program.** The modules build `libcellid`; `cell` is a short program
  that reads the options, calls the library and returns its status as the exit code. The
  program, its options and its outputs do not change. The Makefile stays.

## Data

### What a cell is

Today `struct blob` (80 fields) is one row of `out_all`: one cell, at one time point,
measured in one channel. Its fields come from three places:

| Fields | What they are | Where they come from |
| --- | --- | --- |
| 7 | identity and time: number, channel, time, link to the same cell at the previous time point | `tracking` |
| 21 | **the cell at a time point**: position, area, perimeter, circularity, axes, volumes, surface (plus the contour and the interior pixels) | the bright field: `segmentation` and `geometry`, once per bright-field image |
| 52 | **the measurement of a channel**: fluorescence and annuli, local background, nucleus, vacuole, comparison with the previous image | each fluorescence image: `measurements`, once per channel |

The shape is computed once per bright-field image and **copied** into the row of each
channel (the contour and the interior are shared pointers, not copies). The design keeps
the cell and its measurements apart:

```text
cell 1, time 0   (shape, contour, interior pixels)
 ├─ measurement, channel 0
 └─ measurement, channel 1
```

`out_all` is assembled when it is written, one row per measurement, so the file does not
change. Each datum has one representation (Wilson et al. 2014), and the use cases of the
library become combinations of the same two pieces. Seven fields of `struct blob` are never
written to any table (nucleus slots 7–8 and `i_over_u`).

### Where the shared variables go

| Group (shared variables) | Today | Design |
| --- | --- | --- |
| Cells of the current image (58) | parallel arrays filled by segmentation, geometry and measurements, copied into `struct blob` by tracking | a cell structure filled by each step |
| Configuration (12) | written by `core` when reading `parameters.txt` | a read-only structure passed by `core` |
| Current image (8) | pixels, labels, size | an image structure passed as an argument |
| Cells over time (5) | the history (`cs`) and the background of each time point | private to `tracking`; others read them through functions |
| Work arrays (4) | overlap comparison, scratch | each with its owner (first idea: private to `geometry`; see "Work arrays" in Stage 2) |
| FRET split (4) | how the two halves overlap | private to `fret`, returned by the function that computes it |

**Parameters and state are separated.** Two values that look like configuration change
during a run: `max_d_over_s_cut` (changed for the first image if asked, and disabled by
segmentation in `hexagonal_grid`) and `recalculate_internal` (a state flag). Parameters stay
fixed; state lives with the module that changes it.

## The public interface (`include/cellid.h`)

The file exists since 1.6.0, with `cellid_status` only (see "Errors and memory").

Use cases first, the interface after (Bloch 2006). In order of priority:

1. **The whole run**, as `cell` does today. By far the most used: the first version of
   `cellid.h` offers only this.
2. Masks only, without measurements.
3. Masks with their interior pixels.
4. Measure given cells.

Exploring parameters uses 2 and 4: the segmentation parameters need only the bright field,
and the measurement parameters do not change the cells, so they could be explored without
segmenting again. Cases 2 to 4 are added when they are needed, not before: a function can
be added to an interface, not removed.

## Errors and memory

A library must not end the program that calls it: `exit()` inside a function would end a
whole Python or R session (`R CMD check` warns about it for compiled code).

- **Today:** errors in the inputs (exit codes 2 to 8) already return up to `main()` as
  values. Before stage 2 there were eleven `exit(9)` for internal errors (`segment.c` 7,
  `fl_dist.c` 3, `split_and_overlap.c` 1), plus one inside commented code; in 1.6.0 eight
  remain (`segmentation.c` 3, `fl_dist.c` 2, and one each in `tracking.c`,
  `measurements.c` and `core/state.c`), listed below in "The `exit(9)` that remain".
- **Design:** one policy for all the code (SEI CERT C, ERR00-C). Functions return a status
  whose values are **the exit codes of today**, so `cell` ends exactly as now and the table
  in [Running Cell-ID](../user/running.md) is its definition:

  ```c
  typedef enum {
    CELLID_OK = 0,
    CELLID_ERR_PARAMETERS = 2,
    /* 3 to 8 as today */
    CELLID_ERR_INTERNAL = 9
  } cellid_status;
  ```

- When a function fails halfway, it frees what it reserved, in reverse order (SEI CERT C,
  MEM12-C), and every allocation is checked (in 1.6.0, 5 of the 59 allocations of the live
  code are).
- Stage 2 did it for the inputs and for `fret`. **The rest is a block of its own after
  1.6.0** (decided on 2026-12-29): the eight `exit(9)` and the allocation checks together,
  since a failed allocation returns `CELLID_ERR_INTERNAL` too. One pull request per module,
  in the order of stage 2; `point_malloc()`, which reserves every point of every contour,
  and the functions that build point lists are a step of their own. The golden references
  do not change.
- **Except in `io`** (decided on 2026-12-31): `io` reads and writes files, and since 1.5.1
  it answers a failed allocation as a file it cannot read (exit code 4) or write (exit code
  7), with a message that names the lack of memory. That stays: for the user it is an
  image that could not be read or an output that could not be written, and those codes are
  documented and tested. `CELLID_ERR_INTERNAL` is for the allocations of the modules that
  do not handle files.
- **The eight `exit(9)` are assertions** (McConnell 2004, §8.2): they check states that
  valid inputs cannot reach, not errors to expect. They become statuses all the same,
  because in a library even a failed assertion has to return to its caller.
- **How a failed allocation is tested.** Every allocation goes through one function,
  `cellid_malloc()` (and `cellid_calloc()`, `cellid_realloc()` if needed; `free()` stays).
  The program links its plain version, which only calls `malloc()`; the C test programs
  link another one that fails at the N-th allocation, so a test can make each allocation
  of a function fail in turn and check the status it returns. It is a link seam (Feathers
  2004), like `unittest.mock.patch` in Python, with no test flag inside the program. The
  first pull request of the block only adds `cellid_malloc()` and its test.
  `ejercicios/03_memoria` (`make ejercicio3`) shows the technique on a small example.
  Discarded: the linker option `--wrap=malloc`, which the macOS linker does not have (the C
  test programs run on Linux, macOS and Windows) and which also counts the allocations of
  libtiff and zlib; limiting the memory of the process (`setrlimit`), which cannot choose
  which allocation fails; and no automated test, the weakest evidence for code that
  otherwise never runs.

## Tests

The 234 tests run the whole `cell` and read its outputs. They are characterization tests
(Feathers 2004): they fix what the code does, and the golden references are the contract.
They do not say which module failed.

- **A test program per module**, in C: it is compiled with the files of its module only
  (the link seam, Feathers 2004), runs a table of cases and returns 0 or 1. pytest runs it,
  as it runs `cell`. No new library; the sanitizers work as today.
- A module can be tested alone when what it receives comes through arguments, not through
  global variables written by other modules. Inputs through shared globals today: `io` 0,
  `fret` 4, `geometry` 9, `corrections` 16, `segmentation` 16, `measurements` 23,
  `tracking` 41. Files that already link alone: `contiguous.c`, `nums.c`, `tif.c`,
  `date_and_time.c`, `fft.c`, `flatten.c`, `align_image.c`; `fl_dist.c` and
  `split_and_overlap.c` need only `do_contiguous_search()`.
- So each module gets its tests when its stage 2 ends: `regions` and `io` first, `tracking`
  last. The first one is `tests/c/test_regions.c`, run by `tests/test_modules.py`
  (CONTRIBUTING, "Tests of a module").
- Calling the library from Python (`ctypes`) waits until `cellid.h` offers cases 2 and 4.

## Security

Cell-ID does not use the network and runs with the permissions of whoever runs it. The risk
is in its **inputs**: TIFF images, the parameters file and the lists, which may come from
other people or be damaged. In C, an input nobody expected can write outside the memory
reserved for it: Cell-ID may crash or, worse, go on and give wrong results without a
warning. As a library loaded by other programs, the same error affects the whole process.
Out-of-bounds writes and reads, unchecked copies, NULL dereferences and poor input
validation are among the most dangerous weaknesses of 2025 (MITRE CWE Top 25).

- **Already in place:** sanitizers on the whole suite in CI; a strict parameters reader;
  limits on file names and bounded reads of the lists; no `sprintf` or `gets`; TIFF decoded
  by libtiff.
- **Measured on `main`:** 43 `strcpy` and 33 `strcat` into fixed buffers; about 54 of 60
  allocations unchecked; `gcc -fanalyzer` reports 91 warnings (31 possible NULL
  dereferences, 18 uninitialized values, 17 memory leaks, 15 file leaks, 8 possibly NULL
  arguments, 1 out-of-bounds read that looks like a false alarm), to be reviewed one by one;
  image sizes computed with `int` (`xmax*ymax`), not yet tried with a TIFF that declares
  huge dimensions.
- **By design:** inputs are validated at the border (`io`, `core`) and trusted inside;
  every array that crosses modules travels with its size (`size_t`); every allocation is
  checked and failures return `cellid_status`.
- **When:** stage 2 reviews, module by module, the copies, the allocations and the
  analyzer's warnings, and tries the huge-image case (a crash becomes a catalogue entry).
  Later: the hardening options of the OpenSSF guide for the distributed binary (checking
  that the golden references do not change), and fuzzing `io` (libFuzzer, part of clang)
  once it can be tested alone.

## Stages

**1. Move (one PR per module).** Functions move verbatim to their module's folder: the same
text, with only `#include` lines, declarations and `@ingroup` changed. Global variables
move with the module that owns them and are declared `extern` in its header for the others.
Nothing is rewritten. Each PR shows a diff where the moved code appears as moved (`git diff
--color-moved`), and the suite, the golden references and the sanitizers pass unchanged.

**2. Own data (one PR per module, after the moves).** The global variables a module shares
are replaced by arguments or structures passed explicitly; `exit()` becomes a returned
status; allocations are checked; the module gets its test program and its security review.
This stage changes code, so each PR is checked with the golden references.

**3. Small functions.** Inside each module, long functions (`find_cells()` has about 1,100
lines) are split into named steps, only once the module has its own data and its tests.

Separating the stages keeps every PR reviewable: a move is checked by eye as a move, a
rewrite is small and has its own tests.

### Order of the moves

1. `legacy`: 20 functions nothing calls; about 1,750 lines leave the other files, and
   removing them in 2.0.0 becomes deleting a folder.
2. `fret`: 4 functions, almost alone in its own file.
3. `regions`, `io` and `corrections`: functions already in their own files.
4. `output`, `tracking`, `measurements`: out of `segment.c`.
5. `geometry` and `segmentation`: the core of `segment.c`, used by everything else.
6. `core`: what remains of `cell.c` and `segment.c`.

## Progress

| Step | Pull request | Checked with |
| --- | --- | --- |
| `legacy`, whole files: `fit.c`, `fit.h`, `oif.c`, `oif.h` to `src/legacy/`; `cell.c` and `segment.c` no longer include their headers | 1.6.0 | `make check-unchanged`: same compiled code, file by file |
| `legacy`, functions inside other files: 13 in `segment.c`, 2 in `fl_dist.c`, 1 in `nums.c`, to `src/legacy/legacy.c` (1,754 lines with the licence header); their declarations to `src/legacy/legacy.h` | 1.6.0 | `make check-moved`: every function that stays has the same code, and 9 of the 16 moved too; tests, golden references and sanitizers unchanged |
| `fret`: `split_and_overlap.c` to `src/fret/`, its header renamed `fret.h`; `copy_cell_for_split_regions()` from `segment.c` to `src/fret/fret.c`, with the four variables of the split line (`fret_mx`, `fret_bx`, `fret_my`, `fret_by`), declared in `fret.h` | 1.6.0 | `make check-moved`: every function that stays has the same code; tests, golden references and sanitizers unchanged |
| `regions`: `contiguous.c` to `src/regions/`, its header renamed `regions.h`; its 9 functions change from `@ingroup segmentation` to `regions` | 1.6.0 | `make check-moved`: the same code for every function |
| `io`: `date_and_time.c` and `tif.c` to `src/io/`; their headers (`date_and_time.h`, `tif_routines.h`) joined in `io.h`; `digits_to_string()`, `date_stamp()` and `time_stamp()` from `nums.c` to `src/io/format.c`. `nums.c` keeps `add_numbers_to_data()`, which belongs to `output`. `read_image_list()` stays in `cell.c` and changes from `@ingroup io` to `core`, which reads the lists | 1.6.0 | `make check-moved`: the same code for every function |
| `corrections`: `flatten.c` and `align_image.c` to `src/corrections/`, their headers joined in `corrections.h`; `align_found_cells_to_fl()` and `re_align_cell()` from `segment.c` to `src/corrections/corrections.c`, with the shifts they save (`save_realign_offset_x`, `_y`), which only they use. `max_cells` and the contour arrays they read are declared in `segment.h` (transitional) | 1.6.0 | `make check-moved`: every function that stays has the same code |
| `output`: `nums.c` (drawing numbers into images) to `src/output/`; 7 functions from `segment.c` (out_all, masks, individual cells, annotated images) to `src/output/output.c`, with the two mask_mod lists only they use; one header, `output.h`, replaces `nums.h`. `struct blob`, the history `cs`, `n_known` and the background arrays are declared in `segment.h` (transitional) | 1.6.0 | `make check-moved`: the same code for every function |
| `tracking`: its 7 functions from `segment.c` to `src/tracking/tracking.c`, with the 16 variables only they use (the location of each cell in the history, the next number, the previous fluorescence image…); their declarations to `tracking.h`. The arrays of measurements they copy into `struct blob` are declared in `segment.h` (transitional), with `max_time` and `nucleus_distribution_types` | 1.6.0 | `make check-moved`: every function that stays has the same code |
| `measurements`: `fl_dist.c` to `src/measurements/`; `internal_structure()`, `background_level()` and `calculate_fluorescence_with_r_info()` from `segment.c` to `src/measurements/measurements.c`, with the two variables only they use (`back_cur`, `p_nuclear_center`); one header, `measurements.h`, replaces `fl_dist.h` | 1.6.0 | `make check-moved`: every function that stays has the same code |
| `geometry`: `fft.c`, `fft_stats.c` and `complex.h` to `src/geometry/`; 18 functions from `segment.c` to `src/geometry/geometry.c`, `find_interior_points()` among them (its `@ingroup` changes from segmentation to geometry, as decided); one header, `geometry.h`, replaces `fft.h` and `fft_stats.h`. Move with the module: the pool of points (`struct point_mem`, `mem_blocks`, `pmem_cur`, `pmem_start`, `next_block`), the radii by angle (`r_vs_theta`), the Gaussian integral table, `over_array_max` | 1.6.0 | `make check-moved`, with gcc's analyses across functions turned off: every function that stays has the same code, and the 23 moved too |
| `core`, shared state: the 88 variables of `segment.c` used by other modules or reserved by `load_global_arrays()`, and that function, to `src/core/state.c`; `segment.h` renamed `src/core/state.h` (`git mv`). The line `float cut,cut_high,cut_low,mid;` is split: `mid`, used only by `calculate_cut()`, stays in `segment.c`. Done before `segmentation`, so that `segment.c` can then be moved whole and keep its history | 1.6.0 | `make check-moved` (gcc's code before optimization): the 107 functions have the same code |
| `segmentation`: what was left of `segment.c` (its 6 functions, `find_cells()` among them, and the variables only they use) moved whole to `src/segmentation/segmentation.c` (`git mv`, so `git log --follow` keeps the history); its two public functions declared in `segmentation.h`. Three declarations of `segment.h` for functions that were never defined go to `legacy.h`. **Stage 1 is complete** | 1.6.0 | `make check-moved`: the 107 functions have the same code; the object file is the same as `segment.o` but for the file name it records |

The build compiles `src/*.c` and `src/*/*.c` with `-Isrc`, so a moved file keeps its
`#include` lines; Doxygen reads `src/` recursively.

**Checking a move.** `make check-unchanged` compares each file's compiled code and
recognises a whole file moved to a module folder. When functions are taken out of a file,
`make check-moved` compares the code function by function (decided with the second
`legacy` move). It compares gcc's intermediate code right after reading each function,
before any optimization (GIMPLE, `-fdump-tree-gimple`): macros are expanded, constants
folded and types resolved there, so a changed constant, type or call shows, but nothing
depends on the rest of the file. Every function, moved or not, must have the same code.

It took four tries to get there, each one comparing a later stage and stumbling on
something that depends on the rest of the file without being a change to the function:
inlining (`fret`), the registers and the order of instructions in the assembly (`output`,
`tracking`), and gcc's optimized code reading a global variable again after a call once the
callee or the variable's definition was in another file (`geometry`, the shared state).
With the early stage, all the moves made so far compare equal, moved functions included.
The moved text itself is also visible in the diff (`git diff --color-moved`).

**Transitional declarations.** Code moved out of a file may use that file's global
variables and functions. They are declared, marked as transitional, in the header of the
file that defines them (`segment.h`, `fl_dist.h`, `nums.h`), which that file includes, so
the compiler checks that declaration and definition agree (SEI CERT C, DCL40-C). Each one
goes to the header of the module that owns it when that module moves. Private constants
(`#define`) are copied, with the same text, into the moved file: putting them in a shared
header would clash with other files (`fft.c` defines its own `twopi`).

**Shared state.** The variables that several modules use (the arrays of the cells of the
current image, the images, the parameters read from the file, the history of cells) are
defined in `src/core/state.c` and declared in `src/core/state.h` (formerly `segment.h`),
with `load_global_arrays()`, which reserves them. They stay there until stage 2 turns them
into arguments and structures. Nine variables of `segment.c` are used by no function
(`pixels_for_background_x`, `_y`, `med_fl`, `mad_fl`, `mcd_fl`, `mcd_rms_fl`,
`nucleus_offset_x`, `_y`, `nucleus_n_offset`): they stay where they are, to be removed
with the rest of the unused code in 2.0.0.

### Stage 2

Where it starts, from who writes and who reads each of the 88 variables of
`core/state.c` after stage 1 (clang's syntax tree, module by module):

| Group | Variables | Written by | Only read by |
| --- | --- | --- | --- |
| Parameters | 11 | `cell.c` (reading the file); segmentation changes one, measurements one | segmentation, tracking, measurements, output |
| Current image (`c`, `fl`, `d`, `xmax`, `over`...) | 10 | core, segmentation, geometry... | almost every module |
| Threshold (`cut`, `cut_high`, `cut_low`) | 3 | segmentation | nobody else |
| History (`cs`, `n_known`, backgrounds) | 5 | tracking, measurements | output |
| FRET | 4 | segmentation, core | measurements, tracking, output |
| Cells of the current image | 55 | measurements, geometry, segmentation | tracking (43), measurements, geometry, corrections |

`regions`, `io` and `fret` use none of them. Order agreed: first the test programs of
those three modules (and `fret`'s `exit(9)` becomes a returned status); then the
parameters as a read-only structure, with those that change kept apart as state; then the
image, one module at a time (`struct images`); the cells last, in one structure per
producer (fluorescence, shape, contours, history), `static` because of their size; the FRET
variables join the image and the contours, by producer. There are three that
change, not two as first thought:
`max_split_d_over_minor` also does, because `main()` sets both cuts for each bright field
(the `_t0` values for the first one).

| Step | Pull request | Checked with |
| --- | --- | --- |
| `regions`: its test program, `tests/c/test_regions.c` (four neighbours, strict thresholds, scan order and first pixel (C20), labels, starting points, a region filling the image (B20), size change, unknown criterion) | 1.6.0 | the program, also under the sanitizers: with the stack one place short, as before 1.5.1, AddressSanitizer reports the overflow |
| `io`: its test program, `tests/c/test_io.c` (zero padding, seconds to hh:mm:ss (B32), the DateTime tag (B10, B11), 16-bit and 8-bit images written and read back, dark and inversion, mask labels (C70, C72), files that cannot be read or written (B29), exposure (C04)). `tests/test_modules.py` links with libtiff and runs each program in a temporary folder. Found: B32, B33 | 1.6.0 | the program, also under the sanitizers; B33 confirmed with AddressSanitizer on a separate program |
| `fret`: its two `exit(9)` become a returned `cellid_status`, defined in `include/cellid.h` (the build adds `-Iinclude`). `find_split_regions()` and `copy_cell_for_split_regions()` return the status and give their result through an argument; on error they free what they reserved. `main()` returns the status as the exit code; `find_cells()` cannot return one yet, so `copy_cell_or_exit()` in `segmentation.c` keeps its `exit(9)` until stage 2 reaches segmentation. An unknown flag of `copy_cell_for_split_regions()` (no caller passes one) is now an error instead of a silent NULL. Neither error can happen today: the copied list always has a point, and the middle region cannot be at row 0 with 200 rows or more; with fewer, the function writes outside its array first (B34). Test program `tests/c/test_fret.c` (split regions, copying a contour both ways, no contour, unknown flag), compiled with `regions` | 1.6.0 | `make check-moved`: 103 functions the same; the four changed (`main`, `find_cells`, `find_split_regions`, `copy_cell_for_split_regions`) differ only where intended, `find_cells` only in the five calls; the program, also under the sanitizers and without leaks |
| Parameters: the 8 that do not change during a run (`image_type`, `third_image_type`, `overall_id_offset`, `nucleus_radii`, `min_pixels_per_cell`, `max_pixels_per_cell`, `background_reject_factor`, `I_over_U_for_match`) become `struct parameters`, in the new `src/core/parameters.h`, with the constants of `image_type.h`, which is removed. `main()` fills a local one and passes `const struct parameters *` to the 7 functions that read them (`find_cells`, `calculate_cut`, `update_list_of_found_cells`, `internal_structure`, `add_cell_number_to_the_data`, `add_cell_mask_data`, which passes it on, and `main` itself). `src/parameters.h` is removed too; the three that change (`max_d_over_s_cut`, `max_split_d_over_minor`, `recalculate_internal`) stay global, declared in `core/state.h` | 1.6.0 | `make check-moved`: 101 functions the same; the 7 changed differ in reading `parameters->` instead of a global (and in the numbering of temporaries); the same compiler warnings as before |
| Images, module `output`: `struct images` (new `src/core/images.h`: size `xmax`, `ymax`, `xmax_ymax`, and the arrays `c`, `fl`, `third_image`, `d`). `load_global_arrays()` fills it as well as the global variables, so both hold the same values while modules are converted one by one (output, measurements, tracking, corrections, segmentation; geometry goes with the work arrays). `main()` passes `const struct images *` to the 4 functions of output that read them and to `add_cell_mask_data()`, which passes it on. With `const` a function cannot change which array a field points to, but it can write the pixels | 1.6.0 | `make check-moved`: 101 functions the same; the 7 changed (the 5 of output, `load_global_arrays`, `main`) differ in reading `images->` instead of a global, in the new arguments and in the numbering of temporaries; the same compiler warnings as before |
| Images, module `measurements`: `background_level()`, `calculate_fluorescence_with_r_info()` and `internal_structure()` read `const struct images *`, which `main()` passes. They call functions of geometry that still read the global variables, with the same values, until geometry's turn. `internal_structure()` writes labels into `images->d` (`cell_nucleus`): the pointer is read only, the pixels are not | 1.6.0 | `make check-moved`: 104 functions the same; the 4 changed (the 3 of measurements and `main`) differ in reading `images->`, in the new argument and in the numbering of temporaries; the same compiler warnings as before |
| Images, module `tracking`: `next_prev_fl_comparison()` and `diff_fl_prev()`, `recombination_check()` and `combine_cells_in_cs_array()` read `const struct images *` (only the size and `fl`); `main()` passes it to the first of each pair, which passes it to the second. `combine_cells_in_cs_array()` has a local variable `d`, which stays as it is | 1.6.0 | `make check-moved`: 103 functions the same; the 5 changed (the 4 of tracking and `main`) differ in reading `images->`, in the new argument and in the numbering of temporaries; the same compiler warnings as before; `make coverage`: the suite runs the 4 functions (90% to 100% of their lines; recombination through `tests/test_recombination.py`) |
| Images, module `corrections`: `re_align_cell()` reads `const struct images *` (the size and `fl`); `align_found_cells_to_fl()`, which `main()` calls three times, passes it on | 1.6.0 | `make check-moved`: 105 functions the same; the 3 changed (the 2 of corrections and `main`) differ in reading `images->`, in the new argument and in the numbering of temporaries; the same compiler warnings as before; `make coverage`: the suite runs both functions (99% and 100% of their lines) |
| Images, module `segmentation`: `find_cells()` (size, `c`, `fl`, `d`), `calculate_cut()` (`c`, `xmax_ymax`), `make_boundary_list()` and `neighboring_points()` (size, `d`) read `const struct images *`; `main()` passes it to `find_cells()`, which passes it to the other three. After this, no function reads the global `c`, `fl`, `third_image` or `d`; only geometry reads the global size | 1.6.0 | `make check-moved`: 103 functions the same; the 5 changed (the 4 of segmentation and `main`). In the source, each of the 100 changed lines of the body only adds `images->`; the other 11 are the declarations, definitions and calls with the new argument (checked with a script). The suite runs 68% of the lines of `find_cells()` and `calculate_cut()`: the rest are the branches of other image types (`hexagonal_grid`, `metamorph_deconvolution`, `confocal_transmission`), checked only by `check-moved`; the same compiler warnings as before |
| Images: the global variables `d` and `third_image` are removed (nothing reads them). `c` and `fl` stay, because two functions of `legacy` use them (`get_data_from_text_file()` writes `c`, `sort_list_by_fl()` reads `fl`); they go with `legacy` in 2.0.0. `load_global_arrays()` still fills them, and the size, which geometry reads. Nothing calls those functions: the linker, asked to drop what `main()` cannot reach (`-ffunction-sections -Wl,--gc-sections -Wl,--print-gc-sections`), drops 20 functions: the 19 of `legacy` and `circumference_of_cell()` of geometry, which only `legacy` calls (its other three calls are commented out); now in M16. rcell2-cellid, the only one of the R packages (rcell2, rcell2-magick, rcell2-cellid) with Cell-ID's C code, runs the program `cell` with `system2()`, as pyCellID does: no package calls functions of Cell-ID | 1.6.0 | the compiler: removing a variable that some function still used would not compile; `make check-moved`: 107 functions the same, only `load_global_arrays` changed; the same compiler warnings as before |
| Cells, fluorescence: the 23 arrays that measurements writes (fluorescence, areas, nucleus, vacuole, local background) become `struct cell_fluorescence`, defined in `measurements/measurements.h` (its producer). `calculate_fluorescence_with_r_info()` and `internal_structure()` write it; `update_list_of_found_cells()` reads it through `const`. One structure per producer, indexed by the cell: the cell `i` is the same in all of them. The instance is `static` in `cell.c`, not a local variable of `main()`, because it is about 30 MB. `max_cells` and `nucleus_distribution_types` move to the new `core/limits.h`, so that a header can define arrays without including `core/state.h` | 1.6.0 | `make check-moved`: 104 functions the same; the 4 changed (the 3 that use it and `main`): each changed body line only adds `cell_fl->` (75 lines, checked by script); the static memory of `cell` (`size`, bss) is the same, 83,009,440 bytes; the same compiler warnings as before |
| Cells, FRET: the four FRET variables have different producers, so they do not make a structure of their own. `fret_labels` (the half of each pixel of a split image) is an image: it becomes `images->fret_labels`, filled by `load_global_arrays()`, and the global is removed; the 4 functions that read it already received `images`. `n_before_fret_copy`, `fret_copy_type` and `have_fret_image` are written by `find_cells()`, so they go with the contours (`struct found_cells`). `have_fret_image` could be computed from `parameters->image_type`, but today it is 0 until the first call to `find_cells()`: that change waits until it is shown that nothing reads it before | 1.6.0 | `make check-moved`: 103 functions the same; the 5 changed (`find_cells`, `calculate_cut`, `background_level`, `calculate_fluorescence_with_r_info`, `load_global_arrays`): each of the 15 changed body lines only adds `images->`; the same compiler warnings as before |
| Cells, shape: the 18 arrays that geometry writes (centre `mean_x`, `mean_y`, axes, 9 volumes, perimeter, surface, FFT ratio) become `struct cell_shape`, defined in `geometry/geometry.h` (inside its own include guard: that header has none). Its only writer, `calculate_global_stats_from_interior_and_boundary()`, called once from `find_cells()`, receives it; `find_cells()` passes it on. `update_list_of_found_cells()`, `next_prev_fl_comparison()` and `internal_structure()` read it through `const`. `static` in `cell.c` (about 14 MB). The work arrays are not private to geometry, as first thought: `over` and `overlap_value` (a map of which cell each pixel belongs to, with a counter that saves clearing it) are read or written directly by `find_cells`, `recombination_check`, `background_level`, `calculate_fluorescence_with_r_info`, `re_align_cell` and `align_found_cells_to_fl`, and `work_array` by segmentation; `legacy` uses them and the global size too. Their design is the next decision | 1.6.0 | `make check-moved`: 102 functions the same; the 6 changed (the writer, `find_cells`, the 3 readers, `main`): each of the 45 changed body lines only adds `shape->`; the uses left in `measurements.c` and `segmentation.c` are inside commented-out code (the build, with the globals removed, says so); `size cell`: the same static memory (bss 83,009,440 bytes); the same compiler warnings as before |
| Work arrays, the map of marked pixels: `over` and `overlap_value` become `struct overlap_map` (in `geometry/geometry.h`), with the same field names. A pixel is marked when it holds the current mark; `update_overlap_value()` raises the mark instead of clearing the array. Being changed all the time, the mark cannot live in two copies, so the 15 functions that use it changed at once: the 4 of geometry (`update_overlap_value`, `fill_overlap_array_with_point_list`, its `_offset` version, `overlap`), `find_cells` and `remove_overlaps`, `recombination_check`, `update_list_of_found_cells` and `total_overlap_of_all_cells`, `background_level` and `calculate_fluorescence_with_r_info`, `re_align_cell` and `align_found_cells_to_fl`, `load_global_arrays` (which reserves it) and `main` (which has it). `overlap()`, `total_overlap_of_all_cells()` and `re_align_cell()` only read it (`const`). `legacy` used the globals and calls these functions: it has its own `static struct overlap_map`, so the global variables are removed and a use left unconverted would not compile. Stage 3: hide the mark behind functions (mark a set, mark a pixel, is it marked, count the marked points), since segmentation, tracking, measurements and corrections read and write `over` directly and corrections and tracking rely on how the mark works (setting it to 0 to unmark, saving the previous one) | 1.6.0 | the build, with the global variables removed; `make check-moved`: 88 functions the same; the 20 changed are the 15 above and 5 of `legacy`; each of the 129 changed body lines only adds the map (`map->`, `map,`, `&legacy_map`...), the rest are signatures, declarations and comments (checked by script); the same compiler warnings as before |
| Cells, contours: `boundary`, `interior`, their 10 rings, `n_points`, `n_found` and the three FRET variables (`n_before_fret_copy`, `fret_copy_type`, `have_fret_image`, unchanged: 0 until the first call to `find_cells()`) become `struct found_cells`, in `segmentation/segmentation.h`, with the same field names. Segmentation creates the cells; geometry adds the rings, corrections moves the contours and tracking joins cells when recombining, so those receive it without `const`; the other functions read it through `const`. One PR, as the data change: 16 functions and `main`; `recombination_check()` only passes it on. In `calculate_fluorescence_with_r_info()` a local array of pointers to the contours became `struct point *const *`, since the contours are only read there. In `legacy`, only `debug_test()` used a global (`interior_m1`): it receives the structure as an argument (its `n_found` and `n_points` are local variables). `static` in `cell.c` (about 20 MB) | 1.6.0 | the build, with the global variables removed; `make check-moved`: 90 functions the same; the 18 changed are the 16 above, `debug_test` and `main`; each of the 322 changed body lines only adds the cells (`cells->`, `cells,`, `&cells`), the rest are signatures, includes and the local `const` (checked by script); `size cell`: the same static memory (bss 83,009,440 bytes); the same compiler warnings as before |
| History, backgrounds: `back_pixels`, `back_pixels_1`, `back_pixels_2` (the background of each time point, indexed by time, not by cell) become `struct time_background` in `measurements/measurements.h`, its producer. `background_level()` writes it; `output_cells()`, `output_cells_single_file()` and `recombination_check()` read it through `const`. `max_time` moves to `core/limits.h`. `static` in `cell.c` (about 600 kB). Found while mapping the history: `output_cells()` and `output_cells_single_file()` sort `cs[]` in place (longest-lived cells first) before writing, so writing the output changes the history; harmless today, since output runs last. Stage 3: sort a copy of the indices | 1.6.0 | the build, with the global variables removed; `make check-moved`: 103 functions the same; the 5 changed (the writer, the 3 readers, `main`): each of the 25 changed body lines only adds the background (`background->`, `&background`); `size cell`: the same static memory; the same compiler warnings as before |
| History, the cells over time: `cs` and `n_known` become `struct cell_history` in `tracking/tracking.h`, its producer (it only needs `struct blob;` declared, so it does not include `core/state.h`). `update_list_of_found_cells()` and `recombination_check()` fill it; `output_cells()` and `output_cells_single_file()` receive it without `const`, because they sort `cs[]` in place; `combine_cells_in_cs_array()`, `free_pixels_from_earlier_time_points()`, `output_individual_cells_to_file()`, `add_cell_mask_data()` and `add_cell_number_to_the_data()` read it through `const`. `static` in `cell.c`. **With this, no data of the cells is a global variable.** What is left in `core/state.c`: the size (geometry and legacy), `c` and `fl` (legacy), the two cuts and `recalculate_internal` (they change during a run), `work_array` and `cut`, `cut_high`, `cut_low` (segmentation) | 1.6.0 | the build, with the global variables removed; `make check-moved`: 98 functions the same; the 10 changed (the 9 above and `main`): each of the 78 changed body lines only adds the history (`tracked->`, `&tracked`), the rest are signatures and an include; the compiler warnings, compared with main, caught a declaration placed before the forward declaration of the structure; `size cell`: the same static memory |
| What is left in `core/state.c`, threshold cuts: `cut`, `cut_high` and `cut_low` are used only in `segmentation.c` (`calculate_cut()` writes them, `find_cells()` reads them), so they become `static` there, private to the module, next to `mid`. regions has its own static `cut_high` and `cut_low`, unrelated. `cut` is written and never read: with `-O2` gcc drops it from the program | 1.6.0 | `make check-moved`: all 108 functions the same (the storage of a variable does not change the code that uses it); the same compiler warnings as before |
| What is left in `core/state.c`, `recalculate_internal`: a flag that `main()` sets to 1 (at the start, for new cells, a new image, no third image) and `internal_structure()` reads and sets back to 0. It becomes a local variable of `main()`, passed as `int *` to `internal_structure()`, its only reader; the global is removed. `main()` sets it before any call, as before | 1.6.0 | the build, with the global removed; `make check-moved`: 106 functions the same; `internal_structure` (two lines read and write `*recalculate_internal`) and `main` (the local and the four calls) changed; the same compiler warnings as before |
| What is left in `core/state.c`, the cuts of each image: `max_d_over_s_cut` and `max_split_d_over_minor` become local variables of `main()`, next to their `_t0` and `_save` copies, and arguments of `find_cells()` by value. `main()` reads them only while configuring (to print and save them), before any call to `find_cells()`; afterwards it only sets them, for each new bright field, right before calling `find_cells()`. So the 6e30 that `find_cells()` sets for `hexagonal_grid` never reaches `main()`: the line stays as it was and now changes only the function's own copy. No global variable is left that changes during a run | 1.6.0 | the build, with the globals removed; `make check-moved`: 106 functions the same; in the source of `find_cells` only the signature changed; its GIMPLE differs because a global is first copied into a temporary and a parameter is not (`tmp > cut` is then written `cut < tmp`, the same test); `main` changed in its declarations and the call; the same compiler warnings as before |
| What is left in `core/state.c`, work array and size: `work_array` was one scratch array shared by segmentation (to mark the pixels visited while tracing a contour; cleared before use) and by `calculate_volume()` (each pixel's distance to the boundary, written before read). They shared the memory, never the contents, so each module now has its own, `static` and reserved on first use: about one more int per pixel. The size: the map knows its own (`map->xmax`, `map->ymax`, `map->over_array_max`, set by `load_global_arrays()`; the global `over_array_max` of geometry is removed), and `find_interior_points()`, `calculate_volume()` and `calculate_global_stats_from_interior_and_boundary()` receive `const struct images *`. Only `legacy` reads the global size now (2.0.0); `legacy_map` has size 0, harmless as nothing calls `legacy` | 1.6.0 | the build, with `work_array` and `over_array_max` removed; `make check-moved`: 97 functions the same; the 11 changed are the 8 of geometry and segmentation that use the size or the scratch array, `combine_cells_in_cs_array` (calls `find_interior_points()`), `load_global_arrays` and `main` (the map is now set to zero as a whole: `map = {}`); each changed body line only adds `images->` or `map->`, the rest are the two `static` arrays, their reservation, signatures and calls; the same compiler warnings as before |

**Security review of `io`.** Found and fixed in `get_data_from_tif_file()`, with tests in
`tests/c/test_io.c`: B35 (more than one sample per pixel), B36 (more pixels than an `int`
counts), B37 (tiled images); its reservations are now checked, and it frees what it
reserved and closes the file on every error. What remains, reviewed:

- `gcc -fanalyzer` reports 6 uses of uninitialized `data_16` and `data_8`: a false alarm.
  The analyzer assumes the block `if(tif)` may be skipped, but `tif` was already checked
  (the function returns when `TIFFOpen()` fails).
- A strip shorter than its header says: libtiff warns (*"Bogus StripByteCounts"*) and reads
  the bytes that follow in the file, so the image is garbage; Cell-ID silences libtiff's
  warnings while opening the file, so the user does not see it. Left as it is, noted.
- `date_and_time.c`: B33 (`get_exposure()`) and B38 (`read_tags()`: a directory without
  tags, directories in a loop) fixed, with tests; its reservations checked and its tag list
  freed by one function, `free_tag_list()`, on every path. `tests/test_modules.py` gives
  each program 120 seconds, so a program that loops for ever fails instead of hanging.
  `gcc -fanalyzer` reports nothing left in `io`'s date and time code.

**Security review of `fret`.** B34 fixed in `find_split_regions()`: it looks for the band
between the halves in the 200 rows around the middle, so an image of fewer rows is refused
with `CELLID_ERR_IMAGE` (exit code 4); the test checks 150, 199 and 200 rows. `gcc
-fanalyzer` reports one use of an uninitialized `sum0` in `calculate_split_offset()`: a
false alarm, since the loop that sets it always runs at least once (`step_b` starts at 1
and `eps_b` is 0.25).

**Security review of the other modules.** An inventory, without changing code: the
failures found inside the long functions (`main()`, `output_cells()`, `find_cells()`) wait
for stage 3. Two kinds of evidence: `gcc -fanalyzer` on every module except `legacy`, `io`
and `fret` (74 warnings), and `valgrind --track-origins=yes` on two whole runs (the real
data with two channels per bright field, and a FRET split image with two channels).

| Kind | Warnings | Where | Class |
|------|---------:|-------|-------|
| `malloc` not checked (possibly-NULL use) | 28 | all modules (output 2) | robustness: Cell-ID would crash only when memory runs out |
| Files and memory not freed on an error return | 32 | output 30, `fl_dist.c` 2 | robustness: Cell-ID ends soon after; but see B40 (fixed) |
| Uninitialized value | 14 | below | 12 false alarms, 2 robustness |

The uninitialized values, one by one:

- False alarms. `measurements.c`, `nloop_low` (3): `flag` is always 0 or 1 when there is a
  FRET image. `measurements.c`, `fret_region` (2): read only with a FRET image, where it is
  set from the first interior point, always inside the image. `segmentation.c`, `ptmp`:
  `r_max` starts at -1, so it is only compared after `ptmp` is set. `tracking.c`, `flprev`:
  the first call fills it and returns before reading it. `tracking.c`, `I_over_U_max` and
  `iloc` (3): without a new bright field, `I_over_U_max` is 999 and the match is taken.
  `geometry.c` (2): `cos_theta`, `sin_theta` and `gaussian_integral` are filled right after
  being reserved. `valgrind` agrees: it reports none of them in either run.
- Robustness. `tracking.c`, `combine_cells_in_cs_array()`, `p1max` and `p0min`: they stay
  unset only if a contour has a single point. Not reached in the tests.

What `valgrind` found that the analyzer did not: B39, a log line that prints a value never
set in `find_cells()`. Also checked: output names up to the 499-character limit (B15) run
clean under AddressSanitizer, so the `strcpy()` and `strcat()` of `main()` and `output.c`
stay within their buffers. LeakSanitizer reports about 390 KB not freed at the end of a
run: memory the system takes back when Cell-ID ends.

**The `exit(9)` that remain.** M18 gave internal errors exit code 9; since 1.6.0 the
functions of `fret` return `CELLID_ERR_INTERNAL` instead. The `exit(9)` of
`point_malloc()` was unreachable: it sat after a `return`, in the old pool of points that
Cell-ID stopped using long ago (the pool stays in the history of git), and it is gone. The
other eight check states that valid inputs cannot reach. Returning a status from them means
changing the functions on the way up; stage 3 shortened them, and the eight go with the
allocation checks in a block of their own after 1.6.0 (see "Errors and memory"):

| Where | Checks | Way up to `main()` |
|-------|--------|--------------------|
| `segmentation.c`, `copy_cell_or_exit()` | a contour copy failed (`fret`) | `find_cells()` |
| `segmentation.c`, `find_cells()` | `fret_labels` not calculated | itself |
| `segmentation.c`, `calculate_cut()` | `fret_labels` not calculated | `find_cells()` |
| `fl_dist.c`, `maximum_pixels_within_fixed_radius()` | no work array (memory ran out) | `internal_structure()` |
| `fl_dist.c`, `find_vacuole()` | no work array (memory ran out) | `calculate_fluorescence_with_r_info()` |
| `tracking.c`, `new_blob()` | a FRET cell not marked as original or copy | `update_list_of_found_cells()` |
| `measurements.c`, `background_level()` | `fret_labels` not calculated | direct |
| `core/state.c`, `load_global_arrays()` | an unknown array type (a constant in each call) | direct, 17 calls |

**Work arrays.** Arrays as large as an image, used as scratch or as a shared map, each
with its owner:

- `over` and `overlap_value`, the map of marked pixels: `struct overlap_map` (geometry),
  passed to the 15 functions of six modules that use it; it knows its own size.
- `work_array` of segmentation: `static` in `segmentation.c`, for `find_cells()` and
  `make_boundary_list()` (pixels visited while tracing a contour).
- `work_array` of geometry: `static` in `geometry.c`, for `calculate_volume()` (distance
  of each pixel to the boundary).
- regions has its own arrays and size, `static` in `contiguous.c`.

**Checking a stage-2 change.** A stage-2 change does alter functions (a global read becomes
`images->...`, a new argument appears), so `make check-moved` reports them as changed: what
matters is that only the intended functions change, and only in the intended way. Each PR
is checked as follows; each check was added after it caught something.

- *The same compiler warnings as main* (sorted, without line numbers). In C, a call with
  arguments of the wrong type is a warning, not an error: a half-applied change once built
  with "makes pointer from integer" warnings (`images`, module `output`).
- *Every changed body line equals the old one without the new prefix* (`images->`,
  `cell_fl->`), checked with a short script over the diff; the remaining lines are the
  declarations, definitions and calls with the new argument. This covers the branches the
  suite does not run (the other image types in `find_cells()`, 32% of its lines).
- *No use left unconverted*: after rewriting, search for the bare name. The rewriting once
  matched the prototype of `calculate_cut()` instead of its definition (`fret_labels`).
- *Local variables with the same name*, looked for before rewriting:
  `combine_cells_in_cs_array()` has a local `d`, which is not the image `d`.
- *The compiler decides* whether a global can be removed: removing one that a function
  still uses does not compile (the `c` that `legacy` writes).
- *`size cell`*: a `static` structure that replaces global arrays takes the same static
  memory (bss) as they did.
- *`make coverage`* when a function may not be run by the suite (`recombination_check()`
  runs only with `do_recombination`).
- *`git fetch`* before saying anything about the state of the remote repository: the local
  copy may still hold a patch that is already merged.

### Stage 3

Functions are split by responsibility, not by length: a piece becomes a function when it
is a step with a name of its own (Ousterhout 2018: a function that only moves lines adds
an interface without hiding anything). Length is a hint, not the criterion: up to about
200 lines it does not raise the error rate by itself; above 500 it does (McConnell 2004,
§7.4, from the studies it cites). Two functions pass 500 lines, `main()` (1,956) and
`find_cells()` (1,120); they are split, and so are the ones with work noted for this stage
(`output_cells()` for B40, the functions on the way up of the remaining `exit(9)`).

Each step is an extraction (Fowler 2018, *Extract Function*), one pull request each. It
is checked with: the lines of the new function are the lines taken out, unchanged but for
the data that now arrive as arguments (checked by script); `make check-moved` shows only
the functions of the step as changed or new; the suite, the golden references and the
sanitizers; and the tests must run the lines moved (`make coverage`), or a
characterization test comes first. When a step joins copies or fixes a bug in an output,
the old and new binaries run on the same inputs and every output file is compared: byte by
byte, but TIFF images by their pixels and every tag except `DateTime`, which records when
the file was written and differs whenever two runs fall in different seconds. Order:
`output_cells()` (small, to try the method), then `main()` and `find_cells()`.

| Step | Pull request | Checked with |
| --- | --- | --- |
| `output`: the sorting of `cs[]` (cells followed over more time points first), the same block in `output_cells()` and `output_cells_single_file()`, becomes `sort_by_time_points()` (`static`). It still sorts in place | 1.6.0 | its 24 lines are the block taken out of `output_cells()`, and the block of `output_cells_single_file()` differs only in indentation (script); `make check-moved`: the two callers changed and the new function, 107 the same; the tests run every line of the block; the same compiler warnings |
| `output`: the background written for each cell (f.bg; with a FRET split image, the one of the half the cell is in), the same block in both output functions, becomes `background_of_cell()` (`static`), which returns it | 1.6.0 | its 9 lines are the block of `output_cells_single_file()` one level less indented, and the block of `output_cells()` differs only in spaces (script); `make check-moved`: the two callers changed and the new function, 108 the same; the tests run both branches; the same compiler warnings |
| `output`: B40 fixed. In `output_cells()`, a file that cannot be opened is named in the message and jumps to the closing lines already at the end of the function (`goto`, the cleanup of SEI CERT C MEM12-C), instead of a function that opens the six files: smaller, and the six `FILE *` become an array in the next step. `main()` stops with exit code 7 when either output function fails | 1.6.0 | the two B40 tests pass (xfail before) and a new one for `out_all`; the three fail on `main`; B41 found (the masks file is not checked) and pinned with an xfail test; `make check-moved`: `output_cells()` and `main()` changed |
| `output`: writing the six lines of one cell at one time point becomes `write_paw_rows()` (`static`); the six files are an array, opened and closed in a loop over their suffixes | 1.6.0 | its 105 lines are the ones taken out of the loop of `output_cells()`, one level less indented (lines that start with a tab are unchanged) (script); `make check-moved`: `output_cells()` changed and the new function; the tests run every line of `write_paw_rows()`, and the names of the six files are checked by the B40 tests. `check-moved` learned to ignore an `__attribute__` that gcc prints before the next function (here, for the array parameter): without it, `output_cells_single_file()` showed as changed |
| `main()`, step 1 (plan: the run options, the reader of parameters.txt, the command line and FRET options, the image lists, the flags and times, the outputs, then the loop over images): the 19 settings that only `main()` uses, written by the reader of parameters.txt, become `struct run_options options` (`core/parameters.h`), separate from `struct parameters`, which the modules get. Only a rename: `bf_fl_mapping` stops being a global (`file_type.h`); `n_recomb_cuts_max` moves to the header; the two cuts that change during the run stay local | 1.6.0 | each of the 103 changed lines is the old one with `options.` added (script), plus the declarations; the locals that had no initial value get 0, and every one of them is set before its first use; `make check-moved`: only `main()` changed; `size cell` the same; the same compiler warnings |
| `main()`, step 2: the reader of parameters.txt, with its defaults, becomes `read_parameters_file()` in the new `core/parameters.c`, which returns `CELLID_ERR_FILE` or `CELLID_ERR_PARAMETERS`; its four helpers move with it. It sets every default of `struct parameters` and `struct run_options`; the values read of the two cuts stay in `options` and replace the copies `_save` of `main()`. `max_strlen` moves to `core/limits.h`, and the two `bf_fl_mapping_*` constants to `core/parameters.h` (`file_type.h` defines a variable, so it cannot be included twice). New test program `tests/c/test_core.c`: defaults, values and both errors. `core` links with `geometry` (`load_global_arrays()` calls `update_overlap_value()`): a dependency upward, noted for later | 1.6.0 | 195 of the 196 lines of the reader are unchanged in the function but for `parameters->` and `options->` (script); the other is its `return 7`, now `CELLID_ERR_FILE`; `make check-moved`: `main()` changed, the four helpers moved with the same code, `read_parameters_file()` new. `check-moved` now adds the folder of each file with `-iquote`: with `-I`, `core/limits.h` hid the system's `<limits.h>`; the tests of every parameter (`tests/test_parameters.py`) pass unchanged |
| `main()`: dead code of the command line removed before extracting it. `fret_bf`, `fret_nuclear` and `str_align_fl` were left from GOptions, replaced by `getopt`: nothing gave them a value, so the two branches that read them never ran (35 lines). `pnt_image_type` and `pnt_third_img_label` always pointed to `options.str_image_type` and `options.str_third_img_label`, which are now used directly | 1.6.0 | no line assigns the five names (`grep`), and the compiler accepts `main()` without their declarations; at `-O2` the machine code of `main()` is the same but for where two values sit in the stack (`objdump`), and the message of the removed branch was already missing from the object file: the compiler had removed the branches as unreachable; `make check-moved`: only `main()` changed |
| `main()`, step 3: the command line becomes `struct command_line` and `parse_command_line()`, both `static` in `cell.c`: the command line belongs to the program, not to the library (Raymond 2003, ch. 10), and a struct in `core/` for a library function that does not exist yet would be speculative generality (Fowler 2018, ch. 3). The parser returns 3 when `-p` has no file name, as before. Characterization tests first (`tests/test_command_line.py`): the tests ran 82 of its 98 lines; now 94, and the other four never run (C102). Found: B42 (no arguments do not show the help), B43 (`--param=name`) | 1.6.0 | the 129 lines of the parser are the ones taken out of `main()` with `cl->` (script), and each of the 42 other changed lines of `main()` is the old one with `cl.` (script); the new tests pass before and after the move; `make check-moved`: `main()` changed and `parse_command_line()` new; the same compiler warnings |
| `main()`, step 3 completed: the help becomes `print_help()`, and the block that settles and prints the configuration (image type, side of a FRET image, third image, alignment of each cell, id offset) becomes `settle_configuration()`, both `static` in `cell.c`. Characterization tests first (`tests/test_configuration.py`): the tests ran 59 of its 66 lines; now 65 (one never runs, Q09). Found: B44 (`hexagonal_grid` crashes in `find_cells()`; its log line is printed before, so the test sees it, but the crash keeps `gcov` from counting it) and Q09 | 1.6.0 | the 109 lines of `settle_configuration()` are the ones taken out of `main()` with `parameters->`, `options->` and `cl->` (and `*do_append`), and the 20 of `print_help()` with one level less of indentation (script); the new tests pass before and after the move; `make check-moved`: `main()` changed, the two functions new; the same compiler warnings |
| `main()`, step 4 begins: the reading of the `-g` list moves next to the others (after `-b` and `-f`), so that one function can read them all. Only the order of the log changes: *"Using parameters"* is printed before an error of `-g`, not after; every error of a list still stops Cell-ID before any image is read | 1.6.0 | the 12 lines removed are the 12 added (script); `make check-moved`: only `main()` changed; the tests of the lists pass unchanged |
| `main()`, step 4: the 13 variables of the image lists (the five lists of names, their counts, which fluorescence images are bright fields, how many were added and the exposure of each dark image) become `struct image_lists lists`, `static` in `cell.c` like `struct command_line`: one producer, the lists, and one consumer, `main()`. Only a rename; the struct lives in the stack of `main()`, as the variables did | 1.6.0 | each of the 131 changed lines is the old one with `lists.` (163 uses) (script), plus the declarations; the variables without an initial value stay without one; `make check-moved`: only `main()` changed; the same compiler warnings |
| `main()`, step 4: characterization tests of the image lists before extracting their reading (`tests/test_image_lists.py`): the bright fields added as fluorescence when pairing by time, its limit of 1000 images, and the errors of `-f`, `-g` and `-F`. The tests ran 67 of its 84 lines; now all of them. No code changes; nothing new found: with acquisition times, pairing by time adds each bright field once and pairs every image right | 1.6.0 | the new tests pass on `main` |
| `main()`, step 4: the reading of the image lists becomes `read_image_lists()`, which returns the exit code (0, 3, 7 or 8), and adding the bright fields as fluorescence becomes `add_bright_fields_as_fluorescence()`, called by it; both `static` in `cell.c`. The two lines that started `flag_bf` and `n_bf_as_fl` move into `read_image_lists()`, so that it fills the lists by itself | 1.6.0 | the 181 lines taken out of `main()` are in the two functions, in the same order, with `cl->`, `options->` and `lists->` (script); the tests run every line of both; `make check-moved`: `main()` changed, the two functions new. One compiler warning is gone: *"'fl_dmin' may be used uninitialized"* in `main()`, a false alarm that depended on how gcc analyses the whole of `main()` (`fl_dmin` is set before its first use) |
| `main()`, step 5 (plan: tests; `struct acquisition_times`, a rename; `read_acquisition_times()` and `sort_fluorescence_by_time()`; `assign_channel_flags()` and `write_time_of_t0()`): characterization tests of the acquisition times first (`tests/test_time_mapping.py`): the times of the third images and the flats when pairing by time, a third image without time, images taken at the same time (sorted by the first letter of their names), and `-z` when `time_of_t0.txt` cannot be written. The tests ran 82 of the 112 lines of the times and `-z`; now all of them (the 23 of the flags already ran). No code changes; nothing new found | 1.6.0 | the new tests pass on `main` |
| `main()`, step 5: the 12 variables of the acquisition times (day, time of day and earliest day of the bright fields, fluorescence images, third images and flats) become `struct acquisition_times times`, `static` in `cell.c`. Only a rename | 1.6.0 | each of the 60 changed lines is the old one with `times.` (79 uses) (script), plus the declarations; `make check-moved`: only `main()` changed; the same compiler warnings |
| `main()`, step 5: reading the acquisition times becomes `read_acquisition_times()`, which returns the exit code (0, 3 or 5), and sorting the fluorescence images by time becomes `sort_fluorescence_by_time()`, called by it; both `static` in `cell.c`. The sort gets its own buffer for a name, as big as the one of `main()` | 1.6.0 | the 145 lines taken out of `main()` are in the two functions, in the same order, with `times->`, `lists->`, `options->` and `cl->` (script); the tests run every line of both (step 5a); `make check-moved`: `main()` changed, the two functions new. One compiler warning is back, now as *"'times.fl_dmin' may be used uninitialized"*: the false alarm that left in step 4, since gcc does not see that `read_acquisition_times()` sets it before `-z` reads it. The variables stay without an initial value, as before |
| `main()`, step 5 completed: giving each fluorescence image its channel by the first three letters of its name becomes `assign_channel_flags()`, and writing `time_of_t0.txt` (`-z`) becomes `write_time_of_t0()`; both `static` in `cell.c`. `file_basename` moves into the first, its only user; the call to `write_time_of_t0()` stays inside `if(cl.time_of_t0_flag == 1)` | 1.6.0 | the 50 lines of the flags and the 7 of `-z` are the ones taken out of `main()`, with `lists->` and `times->` (script); the tests run every line of both; `make check-moved`: `main()` changed, the two functions new; the same compiler warnings |
| `main()`, step 6 (plan: B45 pinned down; `write_combined_image()` for both copies, which fixes it; `write_outputs()`): mapping the final recombination found B45, the `COMBINE_` image inside the loop still written as before B29. An xfail test and its entry in the catalogue; no code changes | 1.6.0 | the test fails on `main` for that reason only: the last `COMBINE_` image is written next to its bright field, the earlier one is not |
| `main()`, step 6: writing the `COMBINE_` image becomes `write_combined_image()`, taken from the copy at the end of `main()`, the one with the fix of B29; both places call it, which fixes B45. The four lines before it (drawing the labels), also in both places, stay until the loop over images is split. Q10 noted (a rerun in the same folder) | 1.6.0 | the 22 lines of the function are the ones taken out of the end of `main()`, with `bf_file` and `mask_output` (script); the test of B45 passes, so it is no longer xfail; `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 6 completed: writing `out_bf_fl_mapping` becomes `write_bf_fl_mapping()`, `static` in `cell.c`, which returns 7 if the file cannot be opened. A deviation from the plan, which said one `write_outputs()`: choosing between the PAW and the R format is a short dispatch that stays in `main()`, and a function for all the outputs would need eleven arguments (Ousterhout 2018: a narrow interface over a deep piece). A characterization test first: the file that cannot be opened (`test_outputs.py`) | 1.6.0 | the 13 lines of the function are the ones taken out of `main()`, with `output_basename` and `lists->`, and its two variables moved with it (script); the new test passes before and after; `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7, the loop over images (660 lines; plan: the small steps near its end first, then loading and choosing the images with one struct for each role, as in stage 2 (the current fluorescence image, the current bright field, the third image and the corrections), and the segmentation of a new bright field last). First, aligning: `align_to_fluorescence()`, `static` in `cell.c`, aligns the fluorescence image and, if asked, each cell to it. A characterization test for the one line of the next step that the tests did not run: the nucleus in the bottom half of a FRET image (`test_fret.py`) | 1.6.0 | the 23 lines of the function are the ones taken out of the loop, with `options->` and the three structures passed as pointers, one level less indented (script); the tests run every line; `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7: the four variables of the third image in use (its pixels, its position in the `-g` list, its labels and whether to write it) become `struct current_third third`, `static` in `cell.c`, the first of the four structs agreed for the loop (`current_fluorescence`, `current_bright_field`, `current_third`, `corrections`). Only a rename; the initial values move to the initializer | 1.6.0 | each of the 28 changed lines is the old one with `third.` (31 uses) (script), plus the declarations; `make check-moved`: only `main()` changed; the same compiler warnings |
| `main()`, step 7: the twelve variables of the bright field in use (its pixels, its position in `-b`, whether cells were searched, the labels drawn, the FRET halves, the two cuts that change during the run, whether to search the internal structure again, the image of the last search and the contours found) become `struct current_bright_field bright`, `static` in `cell.c`. Only a rename. The eight that had an initial value get it in an assignment, and the four that had none still have none: an initializer would set all of them to 0 | 1.6.0 | each of the 58 changed lines is the old one with `bright.` (68 uses) (script), plus the declarations; `make check-moved`: only `main()` changed; the same compiler warnings |
| `main()`, step 7: searching the nucleus or the vacuole becomes `find_internal_structure()`, `static` in `cell.c`. It gets eleven arguments, all of them what the search reads or writes (the cell structures and the overlap map are passed explicitly, as in stage 2); from the bright field it gets only `recalculate_internal` | 1.6.0 | the 33 lines of the function are the ones taken out of the loop, one level less indented, with `parameters->`, `options->`, `third->` and `*recalculate_internal` (script); the tests run all of them (the line of `nuclear_bottom` thanks to step 7a); `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7: writing an image with the cells drawn (`NAME.out.tif`, and with `output_individual_cells` an image of each cell in `cells/`) was in the loop three times, for the fluorescence image, the third image and the bright field; now `write_output_images()`, `static` in `cell.c`, and the three places call it. Characterization tests first (`test_outputs.py`): the images of the cells of a third image, and the images that cannot be written, which found C103 (the line for an image of a cell never runs). The commented line `//strcat(line,".out_cfp.tif");` of the bright-field copy is gone with it | 1.6.0 | the function is the copy of the fluorescence image, with `name`, `pixels`, `labels` and `type`; the other two copies differed only in those four and in indentation (script); a run with a third image, two bright fields and `output_individual_cells` writes the same 61 files, byte by byte, as before; the tests ran 35 of the 43 lines of the three copies; the function has one line that never runs (C103), and the tests run all the others; `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7: the five variables of the fluorescence image of each turn of the loop (its pixels, its day and time of day, its size) become `struct current_fluorescence fluor`, `static` in `cell.c`. Only a rename; `fl` keeps its initial value in an assignment, and the others still have none | 1.6.0 | each of the 35 changed lines is the old one with `fluor.` (55 uses) (script), plus the declarations; `make check-moved`: only `main()` changed; the same compiler warnings |
| `main()`, step 7: the three variables of the corrections in use (the dark image, the exposure time used to choose it, and which flat was loaded last) become `struct corrections corrections`, `static` in `cell.c`, the last of the four agreed structs. Only a rename; `dark` and `flat_cur` keep their initial values in assignments, and `t_exposure` still has none | 1.6.0 | each of the 18 changed lines is the old one with `corrections.` (19 uses) (script), plus the declarations; `make check-moved`: only `main()` changed; the same compiler warnings |
| `main()`, step 7: loading each fluorescence image (choosing the dark image by exposure time, subtracting it, checking the size against the images already loaded, printing its time) becomes `load_fluorescence()`, `static` in `cell.c`, which returns the exit code (0, 4 or 6). Characterization tests first (`tests/test_loading.py`): a dark image of another exposure is skipped, one of the same exposure is subtracted, and a second fluorescence image of another size stops Cell-ID. The tests ran 32 of its 40 lines; now 35 of 38. The other three never run: they check a size of 0, which `get_data_from_tif_file()` refuses since B36 | 1.6.0 | the 51 lines of the function are the ones taken out of the loop, one level less indented, with `->` and `*xmax`, `*ymax` (script); the new tests pass before and after; `make check-moved`: `main()` changed, the function new; the same compiler warnings (the warnings caught a first version that declared the date pieces as `int`; they are `unsigned short` and `unsigned char`, as in `main()`) |
| `main()`, step 7 (plan for the flat: tests; extract `apply_flat()` as it is; fix B46 in its own pull request): characterization tests of the flat (`tests/test_loading.py`): the flat and the images in folders, and a correction file that cannot be written. Mapping the flat found B46, a crash after a flat that cannot be used; an xfail test for each case (a flat that does not exist, one of another size), expecting exit codes 4 and 6, as agreed. No code changes | 1.6.0 | the tests ran 52 of the 60 lines of the flat; now 55. The other five are the two failures of B46: its tests run them, but the crash keeps `gcov` from counting them |
| `main()`, step 7: flattening the fluorescence image becomes `apply_flat()`, `static` in `cell.c`, as it is (B46 included, with its `@bug`). `flat_cors`, the correction of the flat loaded, was a global of `cell.c` used only here: it becomes a `static` variable of the function, which keeps it from one image to the next as before. The label `skip_flat` stays, now at the end of the function | 1.6.0 | the 119 lines of the function are the ones taken out of the loop, one level less indented, with `->` (script, which leaves string literals as they are: a first version had turned `".corrections.tif"` into `".corrections->tif"`, and the tests of the flat caught it); `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7: B46 fixed in `apply_flat()`, which now returns the exit code: 4 if the flat cannot be opened, 6 if its size is not the one of the images, as for any other image (the decision of José); the two `goto skip_flat` become those returns, and the label goes. `main()` stops with that code | 1.6.0 | the two tests of B46 pass (xfail before); `make check-moved`: `main()` and `apply_flat()` changed; the same compiler warnings |
| `main()`, step 7: loading the third image becomes `load_third_image()`, `static` in `cell.c`, which returns the exit code (0, 4 or 6). Characterization tests first (`tests/test_loading.py`): the third image with the dark image of its exposure, one that cannot be opened, and one of another size; the tests ran 39 of its 49 lines, now all of them. Reading it found C104: the image closest in time is calculated and then replaced by the next one of the list | 1.6.0 | the 74 lines of the function are the ones taken out of the loop, one level less indented, with `->`, `*recalculate_internal` and the images and map as pointers (script, which leaves string literals as they are); the new tests pass before and after; `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7: choosing the bright field of each fluorescence image becomes `choose_bright_field()`, `static` in `cell.c`, which returns its position in `-b`. A characterization test first (`test_time_mapping.py`): with `metamorph_deconvolution`, the bright field at the same position is taken even when pairing by time. Writing that test found B47: on an image without noise, the search of the deconvolution type never ends; an xfail test with a timeout of 20 seconds (`run_cellid()` gets a `timeout` argument, 300 by default) | 1.6.0 | the 24 lines of the function are the ones taken out of the loop, one level less indented, with `->` (script); the new test passes before and after; the tests run every line; `make check-moved`: `main()` changed, the function new; the same compiler warnings |
| `main()`, step 7 (plan for the new bright field: tests; `recombine_cells()`, which joins the two copies of the recombination, the one before each new bright field and the one after the loop; `load_bright_field()`; `segment_bright_field()`; `write_labeled_bright_field()`; then fix B48): characterization tests. The merged contours with `-l` (`tests/test_recombination.py`), with two bright fields so that both copies write; they found B48, the contours of that image are not encoded with the cellID (an xfail test). A bright field that cannot be opened (exit code 4) and one of another size (6) (`tests/test_loading.py`). No code changes | 1.6.0 | the tests ran 92 of the 97 lines of the new bright field and of the recombination after the loop; now all 97 |
| `main()`, step 7: the recombination becomes `recombine_cells()`, `static` in `cell.c`. It joins the two copies in `main()`, the one before each new bright field and the one after the loop: the same code, but for the message printed before the first one (it stays in `main()`) and the condition that skips its image before the first bright field, which becomes the argument `write`. The comments of both copies are kept; `-l` gets the longer one. `options` is not `const`: `recombination_check()` takes the cuts as `int *` and `float *`. `main()`: 519 → 483 lines | 1.6.0 | the lines of the function are the lines of the first copy, but for the condition (checked by script); `make check-moved`: only `main()` changed and `recombine_cells()` new; the same compiler warnings; the old and new binaries on 72 runs with recombination (one or two bright fields; no option, `-l`, `-m`, `-i`, `-t -l`, `-w`; each criterion and none; images in a folder or not): the same 1,020 files, 108 of them `COMBINE_` images, byte by byte but for the TIFF tag `DateTime`, the time the file was written |
| `main()`, step 7: B48 fixed. With a mask option (`-l`, `-i`, `-m`), `recombine_cells()` draws the merged contours with `add_cell_mask_data()`, as `BF.tif.out.tif`; without one, as before. That showed a second fault (catalogued as B49): a bud merged into its mother keeps pointers to its old contour, whose points `combine_cells_in_cs_array()` freed (back to the pool, reused) or joined to the mother's, so drawing it filled the mother and the bud and covered the numbers. `add_cell_mask_data()` now skips the cells marked as merged (x < 0), as `add_cell_number_to_the_data()` does. The xfail test becomes a test of `-l` and `-m`; the users' page of outputs says how `COMBINE_` is encoded | 1.6.0 | the test fails with the old binary and passes with the new one; the old and new binaries on the 72 runs of the step before: the 24 without a mask option give the same files, the 48 with one differ only in the `COMBINE_` images, whose encoded contour pixels are the 321 drawn before with one value; the same compiler warnings; the suite and the sanitizers |
| `main()`, step 7: loading the new bright field (its name and time stamp in the log, reading it without dark correction, the size check, `load_global_arrays()` and, with `align_fl` 2, `align_image()`) becomes `load_bright_field()`, `static` in `cell.c`, which returns 0, 4 or 6, like `load_fluorescence()`. The date and time variables move with it, as in `load_fluorescence()`; `main()` no longer declares them. `main()`: 483 → 445 lines | 1.6.0 | the lines of the function are the ones taken out of the loop (checked by script); `make check-moved`: only `main()` changed and `load_bright_field()` new; the same compiler warnings; the tests run its 28 lines (the tests of step 7 for the codes 4 and 6); the suite and the sanitizers |
| `main()`, step 7: finding the cells in the new bright field (the work array of labels; with a FRET image, the split into its halves with the current fluorescence image; `find_cells()`; freeing the contours of earlier time points, except with `-t`) becomes `segment_bright_field()`, `static` in `cell.c`, which returns 0 or the 9 of `find_split_regions()` (M18). `main()`: 445 → 412 lines | 1.6.0 | the lines of the function are the ones taken out of the loop, comments included (checked by script); `make check-moved`: only `main()` changed and `segment_bright_field()` new; the same compiler warnings; the tests run its 15 lines; the suite and the sanitizers |
| `main()`, step 7 completed: writing the bright field with the cells drawn (`BF.tif.out.tif`: contours and numbers, or with a mask option the cells encoded with their cellID) becomes `write_labeled_bright_field()`, `static` in `cell.c`. The comment that explains why it is written at the end of the turn stays in `main()`, next to the call. With this step the loop over images is a sequence of named steps. `main()`: 412 → 396 lines (1,956 at the start of stage 3) | 1.6.0 | the lines of the function are the ones taken out of the loop (checked by script); `make check-moved`: only `main()` changed and `write_labeled_bright_field()` new; the same compiler warnings; the tests run its 9 lines; the suite and the sanitizers |
| `main()` completed: what the extractions left behind is removed. 25 local variables nothing used any more (`fp_in`, `fp`, `c0`…`c2`, `s`…`s4`, `line`, `j`, `k`, `iloop`, `nloop`, `ftmp`, `dtmp`, `t`, `dt_min`, `xstage`, `ystage`, `tmp`, `tmp1`, `tmp2`, `itmp`, `double_tmp`): the Makefile builds with `-Wno-unused-variable`, so the compiler did not say so. `file_type` and `file_type.h`: `main()` set it to `list_file` and nothing read it; it chose between lists and Olympus files (`oif`), now in `legacy`. The comment on `oif` at the start of `main()`, cut in the middle of a sentence. Nothing else is extracted: the loop reads as a sequence of named steps, and what is left (the five calls that measure, choosing the format of the tables) would only move lines behind a new interface (Ousterhout 2018). Left for later: `new_phase` is a global that `tracking.c` reads (with `update_list_of_found_cells()`); the welcome message says 1.5.1 (to change at the release); the 24 unused variables of other files, and then `-Wno-unused-variable`. `main()`: 396 → 371 lines | 1.6.0 | the machine code is the same but for the store into `file_type` (`objdump -d`; `size` the same); `make check-moved`: only `main()` changed; no unused variable left in `cell.c` (built with `-Wunused-variable`); the same compiler warnings; the suite and the sanitizers |
| `find_cells()`, step 1 (plan: B44 fixed first, so that the hexagonal grid can be tested; characterization tests of the parts not run (FRET `top_only` and `bottom_only`, cells without a match between the halves, deconvolution with a zero border, cells on the split line); the cut of each image type (`deconvolution_cut()`, `hexagonal_grid_cut()`, then B47 and B39); the border regions; the contours; the pinched cells; the FRET halves; last, whether `goto fret_loop` becomes a loop over the halves, as McConnell 2004, §17.3 advises): B44 fixed. `segment_bright_field()` checks, before `find_cells()`, that with `hexagonal_grid` the image is square with a side that is a power of 2, and stops with exit code 6 otherwise; so `FFT_2d()` never returns NULL inside `find_cells()`, and no new `exit(9)` is needed. The loop that copies the image for the transform tests `k`, not `i` | 1.6.0 | the xfail test becomes two tests, both new tests fail with the old binary (the size check, and the 64 x 64 run because of the typo) and pass with the new one; the same compiler warnings; the suite and the sanitizers |
| `find_cells()`, step 1: characterization tests of the parts no test ran. `tests/test_fret.py`: `fret bf_bottom_only` and `bf_top_only`, which expect the other half of the bright field to be dark (C105; that answers part of Q07: on an image with cells in both halves their thresholds are NaN); a cell found in one half without a match in the other (only in the top half, only in the bottom half, or moved); a cell that touches the band between the halves. `tests/test_image_types.py`: a deconvolved image with a zero border, whose cells cut by it are removed. No code changes | 1.6.0 | the tests ran 407 of the 596 lines of `find_cells()` that can run (68 %); with these and the tests of B44, 539 (90 %). What is left: the internal `exit(9)` (the FRET labels missing), the checks of positions outside the image in the contours, and the FRET branches for cells smaller than the hard minimum |
| `find_cells()`, step 2: B50 pinned down before extracting the cut of deconvolution. Reading which variables the block uses showed that `tmp2` is set only when some region has the size of a cell (150 to 1000 pixels); valgrind on an image of nine cells of about 1500 pixels confirmed that the cut uses a value never set, and no cell is found. An xfail test and its entry in `docs/behavior.md`. The plan of the cut grows by one fix: B50, with B47, in `deconvolution_cut()`. No code changes | 1.6.0 | the test fails, with the same value, in the normal build, the coverage build and the sanitizers build, so a strict xfail is stable |
| `find_cells()`, step 3: the search of the cut of a deconvolved image becomes `deconvolution_cut()`, `static` in `segmentation.c`, which sets the file's `cut_low` and `cut_high` as `calculate_cut()` does for bright fields; its `goto decon_start` moves with it. The sizes set after the cut (`smallest_white_area`, `smallest_circumference`) stay in `find_cells()`, as in the bright-field branch. The five variables only the search used move with it and `find_cells()` no longer declares them. Two branches inside it can never run, since the image type there is always `metamorph_deconvolution`: a test for `hexagonal_grid` and the `else` that prints *"Array data cut vals"*; they are moved as they are, noted for the fix of B47 and B50. `find_cells()`: 1,120 → 1,054 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `deconvolution_cut()` new; the same compiler warnings; the tests run 41 of its 45 lines (the 4 others are the two branches that cannot run); the suite and the sanitizers |
| `find_cells()`, step 4: B47 and B50 fixed in `deconvolution_cut()` (José chose, for B50, the cut with most very small regions alone, and, for B47, the policy of B18: a warning and no cells for that image, since the image and not the configuration is at fault). The search stops one step past the brightest pixel, where the regions no longer change; without any very small region the cut is NaN, `deconvolution_cut()` prints why, and the warning of `find_cells()` for thresholds that are not finite, which names a bright field, is not printed for this type. A flag `have_tmp2` says whether `tmp2` was set. The two branches that could not run are removed; `deconvolution_cut()` takes `images` for the brightest pixel | 1.6.0 | the two xfail tests pass and fail with the old binary (one by its timeout); the old and new binaries on four deconvolved images where the old search ended (two noise levels, another seed, a zero border): the same files (`same_outputs.py`); one compiler warning fewer, *"'tmp2' may be used uninitialized"*: the compiler had been pointing at B50 all along; the suite and the sanitizers |
| `find_cells()`, step 5: B39 fixed before extracting the cut of the hexagonal grid, a deviation from the plan (which put it after): the line *"Cut-max=…, Cut-min=…"* printed, for every type, two values only the hexagonal grid sets; extracted as it was, it would have stayed in `find_cells()` printing variables nothing sets. The line moves into that branch, so the extraction can take `max1` and `min1` with it | 1.6.0 | the new test fails with the old binary and passes with the new one; two compiler warnings fewer, *"'max1' / 'min1' may be used uninitialized"*, which were B39; the suite and the sanitizers |
| `find_cells()`, step 6: the cut of the hexagonal grid becomes `hexagonal_grid_cut()`, `static` in `segmentation.c`: it transforms `images->c` and sets the file's `cut_low` and `cut_high`. The three values it leaves for the rest of `find_cells()` (`smallest_white_area`, `smallest_circumference` and the argument `max_d_over_s_cut`, used later) stay in `find_cells()` after the call, as for deconvolution; the two lines of the log now come before them, which does not change what they print. The 11 variables only the branch used move with it and `find_cells()` no longer declares them. Moving it showed that `fft_in` and the last `fft_out` are never freed: noted, to fix next (B51). `find_cells()`: 1,055 → 963 lines | 1.6.0 | the lines of the function are the ones taken out, but for the three that stay (checked by script); `make check-moved`: only `find_cells()` changed and `hexagonal_grid_cut()` new; the old and new binaries on three hexagonal-grid images (64 x 64 and 128 x 128, with `-l`): the same files and the same log; the tests run its 62 lines; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 7: B51 documented and fixed in one pull request, since a leak cannot be pinned down by a test of the suite: `hexagonal_grid_cut()` frees `fft_in` and `fft_out` at its end | 1.6.0 | `valgrind --leak-check=full` on a 64 x 64 hexagonal-grid run: before, 70,632 bytes definitely lost in 4 blocks, one of them the 65,536 of `fft_in`; after, 5,096 bytes in 3 blocks, none from `hexagonal_grid_cut()` (the others are allocated once per run: the names of two lists and the overlap map); the suite and the sanitizers (no double free) |
| `find_cells()`, step 8: B52 documented before the border regions (piece 6). Reading the zero-border search of deconvolution showed that it uses `xmax` for both sides; AddressSanitizer confirmed a heap-buffer-overflow on an image wider than it is tall. No test of the suite yet: the normal build does not crash, and the visible effect on a tall image (a cell cut by the bottom border) is hidden by a later check, so a strict xfail would not be stable in the three builds. The fix needs a design (the search walks square rings and stops where all four sides stop being zero) and is left for the next session. No code changes | 1.6.0 | AddressSanitizer on 320 x 200 (overflow) and 200 x 320 (none) deconvolved images with a zero border |
| `find_cells()`, step 9: B52 fixed (José chose the smallest fix, rectangular rings, among three: rings, a flood fill of the zero pixels connected to the edge, or the search only on square images; the flood fill is kept as Q11 for 2.0.0 or a review of the method). Each side of a ring has its own range: `jy=ymax-1-k` for the bottom row; a side is looked at only while the index is in its range, and the search still stops where the four sides stop being zero. A test with a taller and a wider image; the taller one showed the visible effect a strict xfail had lacked: the old binary keeps the cell cut by the bottom border | 1.6.0 | on square images the old and new binaries give the same files (four images: two seeds, a border of 10 and of 6 pixels, no border; `same_outputs.py`); the taller test fails with the old binary; AddressSanitizer on the wider image: no overflow; the same compiler warnings; the suite and the sanitizers |
| `find_cells()`, step 10: the zero border of deconvolution becomes `remove_zero_border()`, `static` in `segmentation.c`: the rings that mark the zero pixels, its `goto done_square_loop`, and the removal of what is connected to the corner. `max_size` stays in `find_cells()`, set in each branch as before. The variables only the step used (`l`, `u`, `jy` and its own copies of the loop and list variables, all set before they are read in `find_cells()`) move with it; `find_cells()` no longer declares `l` and `jy`. `find_cells()`: 969 → 905 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `remove_zero_border()` new; the tests run its 45 lines (gcov counts the label `done_square_loop:` as a line not run); the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 11: sorting the background regions of a bright field (the large ones removed, the small ones made inside of cells) becomes `remove_background_regions()`, `static` in `segmentation.c`, with `max_size` as an argument; the test of which image types use it stays in `find_cells()`, around the call. Its commented-out code (an old average of the background) moves as it is. Noted: `max_size` is read only here, and here it is always 1000; the values the deconvolution branch (1000) and the other types (100000) give it are never read. With this step piece 6 is done. `find_cells()`: 905 → 865 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `remove_background_regions()` new; the tests run its 17 lines; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 12 (piece 8): tracing the contour of each labelled region and keeping it unless it touches the edge of the image or, with a FRET image, the other half, becomes `trace_cell_contours()`, `static` in `segmentation.c`. It takes as arguments what it reads: `pixel_list` (a global of the file that only `find_cells()` uses), `n_cells` and the lists of pixels; the setting of `work_array`, which `make_boundary_list()` needs, moves with it. The split-line test gets a second case, a cell of the bottom half touching the band | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `trace_cell_contours()` new; the tests run 37 of its 49 lines (35 before the new case); the 12 others cannot be reached by a real image: 6 check positions outside the image for a point already dropped as on its edge, and 6 look for the other half to the left or right, while `find_split_regions()` always splits with a horizontal band; the same compiler warnings and the same unused variables; the suite and the sanitizers. `find_cells()`: 865 → 788 lines |
| `find_cells()`, step 13 (piece 9): splitting the pinched cells becomes `split_pinched_cells()`, `static` in `segmentation.c`, with the two cuts of `find_cells()` as arguments, of the same type (`double`): a first draft declared them `float`, which would have rounded the cuts; neither the script of moved lines nor `make check-moved` looks at the declarations of a new function, so the types of its arguments are now compared with the original declarations. The seven variables only this step used move with it and `find_cells()` no longer declares four of them. `find_cells()`: 788 → 724 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `split_pinched_cells()` new; the tests run its 35 lines; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 14 (plan of piece 11, FRET: tests; `copy_cells_to_other_half()` for the one-half modes; `best_match_in_upper_half()`, which joins the two copies of the search for the best match, in the fit of the offset and in the matching; `fit_fret_offset()`; `match_fret_halves()`; `add_unmatched_upper_cells()`; last, the decision on `goto fret_loop`): a characterization test with three cells, which skips the fit of the offset (three matches or fewer). No code changes | 1.6.0 | the test runs the skip (`sum_n<=3`). Left without a test, and noted: the two `tmp<=2.0` (a matched cell of two pixels or fewer, which `min_pixels_per_cell` removes before, unless it is set to 2 or less) and the removal of a cell without a match under `min_pixels_per_cell_hard` (100): a bright-field cell needs a white region of 75 pixels to be kept, and the contour around it already encloses more than 100 |
| `find_cells()`, step 15: copying the cells of the one-half FRET modes to the other half becomes `copy_cells_to_other_half()`, `static` in `segmentation.c`; the test of the image type stays in `find_cells()`, around the call. `find_cells()`: 724 → 697 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `copy_cells_to_other_half()` new; the tests run its 14 lines (the tests of C105); the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 16: the two copies of the search for the best match in the upper FRET half, one in the fit of the offset and one in the matching, the same code but for their indentation (checked by script), become `best_match_in_upper_half()`, `static` in `segmentation.c`: it marks the lower cell, shifted, in the overlap map and returns the upper cell of largest intersection over union, which it stores through a pointer. Inside, the variable keeps its name, `I_over_U_max`, so that the moved lines are the same; it is copied to the pointer at the end. The seven variables only the search used move with it and `find_cells()` no longer declares five of them. `find_cells()`: 697 → 633 lines | 1.6.0 | `make check-moved`: only `find_cells()` changed and `best_match_in_upper_half()` new; the old and new binaries on nine two-half FRET images (the split image, with and without `-l`; a cell only in the top or the bottom half; a cell moved by 12 and by 20 pixels; a cell on the split line from above and from below; three cells): the same files (`same_outputs.py`); the tests run 23 of its 24 lines (the other is the `else` of a union of two cells that cannot be empty, "just in case"); the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 17: fitting again the offset between the FRET halves from the matched cells becomes `fit_fret_offset()`, `static` in `segmentation.c`. Its three `goto skip_new_offset_function` jumped to a label right after the block, that is, to the end of the new function: they become `return;`, the same behaviour without a label that would have had to end a function (the only change to the moved lines, each marked with a comment). The 12 variables only the fit used move with it and `find_cells()` no longer declares 11 of them. `find_cells()`: 633 → 548 lines; the gotos left in it: `fret_loop` | 1.6.0 | the lines of the function are the ones taken out, but for the three `return` (checked by script); `make check-moved`: only `find_cells()` changed and `fit_fret_offset()` new; the old and new binaries on the nine two-half FRET images of step 16, the three-cell one taking a `return`: the same files and the same lines of the fit in the log; the tests run 57 of its 58 lines (the other is a `tmp<=2.0` that no real image reaches, step 14); the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 18: matching each lower FRET cell with an upper one, with what is done when there is no good match (the smaller of two overlapping cells replaced by a copy of the larger; without overlap, a cell removed under `min_pixels_per_cell_hard` or copied to the upper half), becomes `match_fret_halves()`, `static` in `segmentation.c`. The nine variables only it used move with it and `find_cells()` no longer declares four of them. The test of cells without a match gets a fourth case: a lower cell moved by 16 pixels and smaller than its upper partner, which is replaced by a copy of the upper one (the case already tested was the opposite). `find_cells()`: 548 → 443 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `match_fret_halves()` new; the tests run 40 of its 57 lines (37 before the new case); the 17 others are the removal under `min_pixels_per_cell_hard`, which no real image reaches (step 14); the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 19: the upper FRET cells left without a match (removed under `min_pixels_per_cell_hard`, or given a copy in the lower half) become `add_unmatched_upper_cells()`, `static` in `segmentation.c`; `find_cells()` no longer declares `j`. With this step the FRET part of `find_cells()` is a sequence of calls, but for `goto fret_loop`. `find_cells()`: 443 → 389 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `add_unmatched_upper_cells()` new; the tests run 20 of its 28 lines; the 8 others are the removal under `min_pixels_per_cell_hard`, which no real image reaches (step 14); the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `find_cells()`, step 20: `goto fret_loop` removed (José chose, among leaving it, a loop in place and extracting the body, the extraction: McConnell 2004, §17.3, a backward jump that repeats code is a loop; Dijkstra 1968). The body between the label and the FRET part, the search of cells in one region, becomes `find_cells_in_region()`, `static` in `segmentation.c`, called once for the whole image or the lower FRET half and, with `bf_bottom_and_top`, a second time for the upper half where the `goto` was. Reading which variables carried a value from the first pass to the second showed that `n_cells` did (C106): the second pass traced again, for nothing, the regions of the first; in the function it is local, a deviation José accepted after the outputs were shown to be the same. The setting of the contiguous search stays in `find_cells()` and is passed in; `smallest_white_area` keeps its initial value of 75 in the function, as the branch of `membrane_tagged_fl` does not set it. `find_cells()` has no `goto` left. `find_cells()`: 389 → 191 lines (1,120 at the start of stage 3), most of them the allocation of the first call and the setting of the FRET halves | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `find_cells()` changed and `find_cells_in_region()` new; the old and new binaries on 15 images (seven two-half FRET variants, one with `-l`, the two one-half modes, bright field with and without `-m`, confocal, deconvolution, hexagonal grid): the same files and the same log; with `n_cells` reset in each pass the same 11 FRET and bright-field cases had already given the same files before the extraction; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `output_cells_single_file()`, step 1 (plan: B41; `write_out_all_header()` and `write_out_all_row()` side by side, so that the order of the columns lives in one place; `write_cell_mask()` for the pixels of a cell in the masks file. The lines of debugging the log prints with `-t` and the old code left in comments stay for the systematic cleanup, José's decision; the interpolation of the contour, the same as in `add_cell_mask_data()`, is noted): B41 fixed. `gzopen()` is checked as `fopen()` of `out_all` is: a message, the function returns 0 after closing `out_all`, and `main()` ends with exit code 7 | 1.6.0 | the xfail test passes and fails with the old binary; the tests ran all 157 lines of the function before the change; the same compiler warnings; the suite and the sanitizers |
| `output_cells_single_file()`, step 2: the header of `out_all` and the row of one cell become `write_out_all_header()` and `write_out_all_row()`, `static` in `output.c`, one after the other, so that the order of the columns lives in one place; `back` moves with the row. `output_cells_single_file()`: 382 → 276 lines | 1.6.0 | the lines of the functions are the ones taken out (checked by script); `make check-moved`: only `output_cells_single_file()` changed and the two functions new; the golden references of `out_all` unchanged; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `output_cells_single_file()`, step 3: the pixels of one cell in the masks file of `-t` (its contour, drawn between consecutive points as `add_cell_mask_data()` does, and its interior) become `write_cell_mask()`, `static` in `output.c`. It is called only with `-t`, since otherwise the masks file would be passed unset; its own tests of `out_mask` move as they are and are left for the cleanup, as are the globals `mask_mod_boundary` and `mask_mod_interior` of the file, which only it uses. Without `-t` three `fflush(stdout)` no longer run, with nothing printed between them. Three moved lines indented with a space before a tab are cleaned. Reading the loop of the interior showed that it stops before the last point: B12, already catalogued; its fix (M13) is planned for 2.0.0. `output_cells_single_file()`: 276 → 166 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `output_cells_single_file()` changed and `write_cell_mask()` new; the old and new binaries with and without `-t`, on a bright field and on a two-half FRET image: the same files and the same content of the masks file; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `internal_structure()`, step 1 (plan: the geometric centre, `geometric_nuclear_centres()`; the disc of one cell and one radius, `measure_nucleus_disc()`; the copy to the other half of a FRET image, `copy_nucleus_to_other_half()`. About 230 of its 465 lines are the methods commented out in V1.4.5; they stay where they are until the systematic cleanup, José's decision. The suite reaches every line of code but the test of `flag>1`, which no caller reaches): the geometric centre of each cell (`force_nucleus_in_center`) becomes `geometric_nuclear_centres()`, `static` in `measurements.c`; `tmpx`, `tmpy`, `n_p` and `p` move with it | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `internal_structure()` changed and `geometric_nuclear_centres()` new; the old and new binaries on the nucleus images, with and without `force_nucleus_in_center` (186 of 201 nuclei move between the two): the same files; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `internal_structure()`, step 2: the disc of one cell and one radius (the search of the brightest disc, its centre for the first radius, its area, the sums of the fluorescence and the search image, and the mark of the nucleus in `d[]` with `third_image nuclear_label`) becomes `measure_nucleus_disc()`, `static` in `measurements.c`. The pixels of the disc are left to the caller through three pointers, for the copy to the other half of a FRET image; inside, the moved lines keep `list_x`, `list_y` and `n_list` as locals, copied at the end. `nucleus_radius` moves with it. 27 moved lines indented with a space before a tab are cleaned | 1.6.0 | the lines of the function are the ones taken out, but for the indentation (checked by script); `make check-moved`: only `internal_structure()` changed and `measure_nucleus_disc()` new; the old and new binaries on the 40 runs of the tests of FRET, nucleus and internal structure (third image nuclear and vacuole, both FRET halves) and on the nucleus images with and without `force_nucleus_in_center`: the same files; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `internal_structure()`, step 3: with a FRET split image, the disc of one cell moved to its copy in the other half (by the difference between their centres, truncated) and measured there becomes `copy_nucleus_to_other_half()`, `static` in `measurements.c`; it gets the pixels of the disc from `measure_nucleus_disc()`. `icopy`, `vec_x`, `vec_y`, `npoints`, `ix`, `iy`, `k`, `u`, `sum1` and `sum2` move with it. 33 moved lines indented with a space before a tab are cleaned. The copy marks the nucleus in `d[]` for the first radius whatever the image searched, while the half searched marks it only with `third_image nuclear_label`: B53, fixed next. `internal_structure()`: 466 → 350 lines, about 230 of them the methods commented out in V1.4.5 | 1.6.0 | the lines of the function are the ones taken out, but for the indentation (checked by script); `make check-moved`: only `internal_structure()` changed and `copy_nucleus_to_other_half()` new; the old and new binaries on the 40 runs of the tests of FRET, nucleus and internal structure, on a FRET split image without a third image and with `nuclear_label` and `vacuole_label`, and on the nucleus images with and without `force_nucleus_in_center`: the same files; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `internal_structure()`, B53: the copy of the disc to the other half of a FRET image marks the nucleus in `d[]` in the same case as the half searched, only with `third_image nuclear_label` (José: follow the half searched; fixed in 1.6.0, as B48, since it changes only an annotated image). `copy_nucleus_to_other_half()` gets the parameters | 1.6.0 | `test_fret.py::test_third_image_marks_the_nucleus_alike_in_both_halves` fails with the old binary (`vacuole_label`) and passes; the old and new binaries on a FRET split image without a third image, with `nuclear_label` and with `vacuole_label`: only the third image's `.out.tif` with `vacuole_label` changes; the 40 runs of the tests of FRET, nucleus and internal structure the same; the same compiler warnings; the suite and the sanitizers |
| `update_list_of_found_cells()`, step 1 (plan: `new_phase` as an argument; `find_drift_offset()` for the search of the offset of the whole field; `new_blob()` for the `struct blob` of a cell; `best_overlap_with_known_cells()` for the match of a new cell by overlap. The search of the number of a FRET copy and the addition to the history stay, since they skip a cell with `free(bnew); continue;`. Then B49, with valgrind first. The suite reaches every line but the error paths): `new_phase`, a global of `cell.c` that `tracking.c` read through `core/state.h`, is passed to `update_list_of_found_cells()` as its last argument; in `cell.c` it becomes `static` (only `main()` uses it), its comment says so, and the `extern` of `state.h` is gone | 1.6.0 | `make check-moved`: only `main()` (the call) and `update_list_of_found_cells()` (the signature) changed; the old and new binaries on the 305 runs of the suite: the same files; the same compiler warnings; the suite and the sanitizers |
| `update_list_of_found_cells()`, step 2: the search of the offset of the whole field between the previous time point and the new cells (a grid of steps of 10 pixels, then steps of one) becomes `find_drift_offset()`, `static` in `tracking.c`. The offsets the caller sets to 0 go in and come back through two pointers; inside, the moved lines keep `offset_i` and `offset_j` as locals. `current_total` and `tmp_i` move with it; the caller keeps `tmp_j`, which it uses later, so its declaration `int tmp_i,tmp_j;` becomes `int tmp_j;` | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `update_list_of_found_cells()` changed and `find_drift_offset()` new; the old and new binaries on the 305 runs of the suite and on a field shifted by (3,2), (30,20) and (−28,25) between two time points: the same files and the same offsets in the log; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `update_list_of_found_cells()`, step 3: the `struct blob` of a new cell (about 70 measurements copied from the measuring structures, its contour and interior, its time and channel, the negative area of a FRET copy) becomes `new_blob()`, `static` in `tracking.c`, which returns it; the caller keeps the totals of the image and passes the area. The `exit(9)` of a FRET cell not marked as an original or a copy moves with it, as it is (one of the 8, for their own step) | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `update_list_of_found_cells()` changed and `new_blob()` new; the old and new binaries on the 305 runs of the suite and on a FRET split image without a third image and with `nuclear_label`: the same files; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| `update_list_of_found_cells()`, step 4: the match of a new cell by overlap (the known cell whose previous time point, moved by the offset of the field, has the largest intersection over union with it; FRET copies not compared) becomes `best_overlap_with_known_cells()`, `static` in `tracking.c`. It returns `j_max` and leaves `I_over_U_max` through a pointer; inside, the moved lines keep them as locals. `I_over_U`, `n_p`, `isection`, `uon` and `tmp_j` move with it. The search of the number of a FRET copy and the addition to the history stay, as planned. `update_list_of_found_cells()`: 422 → 172 lines | 1.6.0 | the lines of the function are the ones taken out (checked by script); `make check-moved`: only `update_list_of_found_cells()` changed and `best_overlap_with_known_cells()` new; the old and new binaries on the 305 runs of the suite and on a field shifted by (3,2), (30,20) and (−28,25): the same files; the same compiler warnings and the same unused variables; the suite and the sanitizers |
| B49 (planned after `update_list_of_found_cells()`, valgrind first): valgrind on the tests of recombination and outputs found nothing; on a series of three time points with mothers and buds, nothing without a mask option or with `-l`, `-i`, `-m`, and a crash with `-t`, in `write_cell_mask()`. Fixed at its cause (José's choice among skipping the buds in the output, clearing only their contour, or clearing contour and interior): `combine_cells_in_cs_array()` sets the contour and interior of the merged bud's blobs to NULL, and `write_cell_mask()` returns at once for a blob without pixels, which it could not walk. 1.6.0, as B53; the user page of the outputs says it. The suspected `interior[iy1]` of B49 is left: no effect found | 1.6.0 | `test_recombination.py::test_masks_file_has_no_rows_for_merged_buds` fails with the old binary and passes; valgrind on the series with every mask option: no error; the old and new binaries: on the series, only the masks file with `-t` changes, and only by the rows of the merged buds (the mother's rows are the same); on the suite, only the run of the new test; the same compiler warnings; the suite and the sanitizers |
| B42: the check of no arguments (`argc==1`), which sat inside the loop over the arguments and so never ran, is made before the loop in `parse_command_line()`; the one inside stays, for the cleanup | 1.6.0 | `test_command_line.py::test_no_arguments_show_the_help` fails with the old binary and passes (it was `xfail`); the suite and the sanitizers |
| B43: the second pass of `parse_command_line()` also recognizes `--param=name` (`strncmp()` with `--param=`), so its branch that reads what follows the equal sign, which could not be reached, now runs | 1.6.0 | `test_command_line.py::test_param_with_an_equal_sign` fails with the old binary and passes (it was `xfail`); `--param=` with nothing after it ends with exit code 7, as `-p ""`; the suite and the sanitizers |
| Q09 (plan: José chose to keep the behaviour until real split images are available, among making the default depend on the third image as the code means, which changes results, or removing that dependency): the two comments of `settle_configuration()` that said the opposite of the code are corrected, and a comment says that the default is always the top because `third_image_type` is settled later in the same function; the user guide (`fret`) says that the default is the top half and recommends giving it explicitly | 1.6.0 | `make check-moved`: no function changed (only comments); `test_configuration.py::test_nucleus_side_defaults_to_the_top_even_with_a_third_image` unchanged; the sites in English and Spanish |

### Errors and memory (after 1.6.0)

The block planned in "Errors and memory": the allocation checks and the eight `exit(9)`.

| Step | Pull request | Checked with |
| --- | --- | --- |
| 1: the plan, in "Errors and memory" (decided on 2026-12-29) | after 1.6.0 | the site |
| 2: the module `memory` (`src/memory/`, José's choice of place and name): `cellid_malloc()`, which only calls `malloc()`, below every other module since all of them reserve memory (in `core` the base modules would call up; in `geometry`, `regions` and `io` would depend on it only for this). The 59 reservations are all `malloc()`: no `calloc()`, `realloc()` or `strdup()`, so `cellid_malloc()` is enough. Every C test program links `tests/c/memory_for_tests.c` instead of `src/memory/memory.c` (José's choice, rather than a list of the programs that need it): it fails at the reservation that `fail_reservation(n)` chooses and, by default, at none. No reservation of Cell-ID changes yet | after 1.6.0 | `tests/c/test_memory.c`: by default two reservations work and their memory can be written; with `fail_reservation(1)` and `(3)` exactly that one of four fails and four are counted; `fail_reservation(0)` restores the default; the other test programs pass unchanged with the new version linked; `cell` builds with the new file (the Makefile takes `src/*/*.c`) and the suite passes; `make format-check` covers `src/memory` (new code) |
| 3: `regions` (José chose this module alone, not with its 11 calls in `segmentation`, `fret` and `measurements`: a base module that many use changes its interface rarely, and each user starts to read the status in the step of its own module). The six reservations of `do_contiguous_search()` go through `cellid_malloc()` and are checked: the five arrays it keeps between calls are reserved together, and if any fails all five are freed in reverse order and left NULL, so that the next call reserves them again (MEM12-C); if the stack fails, the arrays stay. Either way it returns `CELLID_ERR_INTERNAL` with `n_lists_found` 0, so a caller that does not read the status yet sees no region instead of garbage. It returned `void`; it returns `cellid_status` (`regions.h` includes `cellid.h`); its callers are unchanged | after 1.6.0 | `tests/c/test_regions.c::test_failed_reservations`: each of the six reservations fails in turn (a new image size first, so that the five arrays are reserved again): `CELLID_ERR_INTERNAL`, no region, no stack after a failed array, and the next call finds the same 2 regions; the code of main with only `malloc` renamed to `cellid_malloc` crashes in that test (AddressSanitizer: SEGV in the `memset` of `history`); valgrind on the test program: no error and nothing lost from `contiguous.c` (the one block lost is the test's own image in `test_labels`); `make check-moved`: only `do_contiguous_search()` changed; the old and new binaries on the 305 runs of the suite: the same files; the same compiler warnings; the suite and the sanitizers |
| 4: `io` (the order of stage 2: regions and io first). Its seven `malloc` go through `cellid_malloc()`: three when reading a TIFF and two for the tags (already checked since 1.5.1) and two for the buffer that writes a TIFF of 8 or 16 bits, which were not checked. That buffer is now checked: a message, the TIFF closed and 0 returned, as the function already does for its other errors, so `cell` ends with exit code 7 (José's choice: a failed allocation in `io` is a file that cannot be read or written, see "Errors and memory"). `_TIFFmalloc`, libtiff's own allocator, stays | after 1.6.0 | `tests/c/test_io.c::test_failed_reservations`: writing 16 and 8 bits with its buffer failing returns 0; reading each image with its first or second reservation failing returns NULL; reading the tags with the first or second reservation failing returns 0; and each works again with no failure; without the new check the writing case crashes (AddressSanitizer: SEGV in `output_data_to_tif_file()`); valgrind on the test program: no error and nothing lost; `make check-moved`: only `get_data_from_tif_file()`, `output_data_to_tif_file()` and `read_tags()` changed; the old and new binaries on the 305 runs of the suite: the same files; the same compiler warnings; the suite and the sanitizers |
| 5: `corrections` (alone, like `regions`; `cell.c` reads what they return in its own step). `align_image()` returns `cellid_status` (it returned `void`): if the copy of the reference cannot be kept, it returns `CELLID_ERR_INTERNAL` and forgets the size kept, so that the next call keeps the reference again instead of comparing with NULL; if the working copy that shifts the image cannot be reserved, it returns `CELLID_ERR_INTERNAL` and leaves the image as it came, not shifted. `flatten_image()` returns NULL if its correction array cannot be reserved; its signature does not change. Until `cell.c` checks it, a failure there still crashes in `cell.c`, as before. The first C test program of the module, `tests/c/test_corrections.c`, compiled with `corrections` and `geometry` (`DEPENDENCIES`) | after 1.6.0 | `test_corrections.c`: the reference cannot be kept (`CELLID_ERR_INTERNAL`) and the next call keeps it, the image unchanged; the working copy fails (`CELLID_ERR_INTERNAL`, image unchanged) and with no failure the spot moved by (3, 2) is moved back onto the reference; `flatten_image()` returns NULL when its array fails and a new array with no failure; without the first check the test crashes (AddressSanitizer: SEGV in `align_image()`); valgrind on the test program: no error and nothing lost; `make check-moved`: only `align_image()` and `flatten_image()` changed; the old and new binaries on the 305 runs of the suite: the same files; the same compiler warnings; the suite and the sanitizers |
| 6: `fret`, whose functions already returned statuses up to `main()` since stage 2. `find_split_regions()` reserves its array through `cellid_malloc()` and checks it, and reads the status of its two calls to `do_contiguous_search()`, the first callers of `regions` that do (step 3): on a failure it frees its array and returns `CELLID_ERR_INTERNAL`, which `cell.c` already passes up (exit code 9). The three `point_malloc()` of `fret.c` wait for the step of `point_malloc()` | after 1.6.0 | `tests/c/test_fret.c::test_find_split_regions_failed_reservations`: the reservations of a whole call (its array and those of every search of regions) are counted and each fails in turn: `CELLID_ERR_INTERNAL` and no array; with no failure, the two halves again; the code of main with only `malloc` renamed crashes in that test (AddressSanitizer: SEGV in the `memset` of the array); valgrind on the test program: no error and nothing lost; `make check-moved`: only `find_split_regions()` changed; the old and new binaries on the 305 runs of the suite: the same files; the same compiler warnings; the suite and the sanitizers |
| 7: `geometry`, first part: its tables and scratch arrays (José split the module on 2027-01-02, as it has 13 `malloc()`: the seven of this step; the five of the FFT, whose functions return arrays; and then `point_malloc()` and the point lists, the step of their own planned above). The seven reservations go through `cellid_malloc()` and are checked. `update_overlap_value()` returns `cellid_status` (it returned `void`): if the map cannot be reserved it stays NULL and the next call tries again; only its first call reserves, and that call is made by `load_global_arrays()` (`core`), which now returns `cellid_status` too and is read at its first call in `main()` (exit code 9); its other 20 calls and the 9 other calls of `update_overlap_value()` reserve nothing and do not read it. `fill_cos_sin_arrays()` returns `cellid_status`, with both tables NULL on failure, and `r_vs_theta_from_boundary()`, which calls it, returns it. `calculate_volume()` returned 1, which nobody read; it returns `cellid_status`, and frees what it reserved when the second array of heights fails. The table of `integrate_gaussian_from_0_to_x()`, which returns a number and so cannot say that it failed, is filled by the new `fill_gaussian_integral()`, which `calculate_volume()`, its only caller, calls before using it (José's choice). `calculate_global_stats_from_interior_and_boundary()` returns `cellid_status`: it stops if the radii fail, before it frees any contour, and if a volume fails it finishes the loop, so that every contour it freed is made again. `segmentation` reads these statuses in its own step. `legacy_map` (`legacy`) is left as it is: nothing calls that code (M16). The first C test program of the module, `tests/c/test_geometry.c`, compiled with `geometry` and `core` (`DEPENDENCIES`) | after 1.6.0 | `test_geometry.c`: each reservation of `update_overlap_value()`, `r_vs_theta_from_boundary()` and `calculate_volume()` fails in turn: `CELLID_ERR_INTERNAL`, the map NULL and the volumes not written, and the next call works, reserving only what is missing; `tests/c/test_core.c::test_load_global_arrays`: the map fails: `CELLID_ERR_INTERNAL` and the image not registered, and the next call registers it; the code of main with only `malloc` renamed crashes in all three functions (AddressSanitizer: SEGV); valgrind on both test programs: no error and nothing lost; `make check-moved`: only the eight functions named here changed, and `fill_gaussian_integral()` is new; the old and new binaries on the 305 runs of the suite: the same files; the same compiler warnings; the suite and the sanitizers |

## Not now

- **Extensions** (new measurements, new image types, the new options M06, M07, M22–M24):
  after the reorganization, when they are needed. An improvement made too early is a
  mistake.
- **Efficiency**: after clarity, and only where a profiler shows the time goes (Knuth 1974;
  Wilson et al. 2014). Today a 512 × 512 image with 97 cells takes about 0.2 s, mostly
  segmentation; each extra fluorescence image with the same bright field adds about 0.04 s.
  As far ahead as possible. When it comes: `make bench` compared against `main` the way
  `make check-moved` is, several runs per version on the same machine, and gcc's reports
  on which loops it vectorized (`-fopt-info-vec`). Looking at compiled code earlier is only
  for a design decision that needs it, such as finding duplicated instructions or checking
  that code is correct, as `make check-moved` does.

## Open questions

- **Where error messages go.** For now they are printed. For R and Python, the message
  would be kept and returned on request (as SQLite's `sqlite3_errmsg()`); the same applies
  to the 600 or so `printf` calls. Decided when a client needs it.
- **When stage 2 starts:** as part of 1.6.0, or after releasing 1.6.0 with the moves only.

## References

- Bloch, J. *How to design a good API and why it matters.* OOPSLA companion, 2006.
- Brent, R. P. An improved Monte Carlo factorization algorithm. *BIT* 20(2), 1980 (the
  cycle detection used in `read_tags()`).
- Feathers, M. *Working Effectively with Legacy Code.* Prentice Hall, 2004.
- Fowler, M. *Refactoring: Improving the Design of Existing Code*, 2nd ed. Addison-Wesley,
  2018.
- ISO/IEC 25010, *Systems and software quality models* (maintainability).
- Knuth, D. E. Structured programming with go to statements. *Computing Surveys* 6(4), 1974.
- Lehman, M. M. Laws of software evolution, 1974–1996.
- McConnell, S. *Code Complete*, 2nd ed. Microsoft Press, 2004.
- MITRE. *2025 CWE Top 25 Most Dangerous Software Weaknesses.*
- OpenSSF. *Compiler Options Hardening Guide for C and C++.*
- Ousterhout, J. *A Philosophy of Software Design.* Yaknyam Press, 2018.
- Parnas, D. L. On the criteria to be used in decomposing systems into modules.
  *Communications of the ACM* 15(12), 1972.
- Raymond, E. S. *The Art of Unix Programming.* Addison-Wesley, 2003.
- Rosenfeld, A. and Pfaltz, J. L. Sequential operations in digital picture processing.
  *Journal of the ACM* 13(4), 1966.
- SEI CERT C Coding Standard: ERR00-C, MEM12-C.
- Stevens, W. P., Myers, G. J. and Constantine, L. L. Structured design. *IBM Systems
  Journal* 13(2), 1974.
- IEEE Computer Society. *SWEBOK Guide V4.0*, software maintenance.
- Wilson, G. et al. Best practices for scientific computing. *PLOS Biology* 12(1), 2014.
