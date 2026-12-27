# Cell-ID behaviour catalogue {#behavior}

What Cell-ID (`src/`, version 1.5.1) actually does, as established by reading the code and by the
test suite. File names are those of 1.5.1; since 1.6.0 the code is in one folder per
module, and `segment.c` is `src/segmentation/segmentation.c` (see "Reorganizing the code by
module" in the developer guide for where each function went). It is the working base for the final documentation: every statement here is
backed by evidence, and most of them by a test.

## How to use and maintain this catalogue

- **One entry per finding**, with an identifier that never changes: `B` for bugs, `C` for
  characterized behaviour (surprising, but not decided to be wrong), `P` for the effect of
  parameters, `Q` for open questions and `M` for proposed improvements.
- **Every entry says how it is known**: a test (for example `test_geometry.py::test_touching_cells_are_split`), a code reference
  (`src/file.c`, function) or an experiment described in the entry.
- **Tests refer to the entry.** Known-bug tests (`xfail`) quote the identifier in their
  `reason`, so a failing or passing test leads straight to its entry.
- **Statuses:**
  - *kept*: reference behaviour, deliberately not changed.
  - *xfail*: a test asserts the correct behaviour and is expected to fail.
  - *characterized*: a test pins down the current behaviour.
  - *documented*: known from the code, no test yet.
  - *open*: not understood yet.
  - *fixed in x.y.z*: the bug was fixed in that version; its test passes since then.
- When a bug is fixed: update the entry, remove the `xfail` mark and, if results change,
  regenerate the golden references and explain why.

Versions compared: 1.0/1.1 (Nature Methods supplementary source), 1.4.6 (SourceForge,
`cellID-linux`) and 1.5.0 (`rcell2-cellid`, commit `93e7f09`).

## Known bugs

| ID | Summary | Where | Status | Evidence |
| --- | --- | --- | --- | --- |
| B01 | Lower row of the neighbour count tests `d[u3]` three times and never `d[u3±1]` | `segment.c`, `neighboring_points()` | kept | `test_reference.py::test_golden_out_all` fails if fixed; exercise `01_vecinos` |
| B02 | A new channel listed after a repeated one gets the flag of an existing channel | `cell.c`, flag assignment | xfail | `test_inputs.py::test_each_channel_gets_its_own_flag` |
| B03 | `f.bg` is 0 when every background pixel has the same value | `segment.c`, `background_level()` | xfail | `test_fluorescence.py::test_background_of_a_uniform_image` |
| B04 | Until 1.5.0, unknown parameter names were silently ignored and the defaults used. Now Cell-ID lists them with their line and stops with exit code 2 | `cell.c`, reading `parameters.txt` | fixed in 1.5.1 | `test_inputs.py::test_unknown_parameter_is_reported`, `test_parameter_file.py::test_every_line_must_be_a_known_parameter` |
| B05 | Until 1.5.0, a missing parameters file silently meant all defaults. Now Cell-ID stops with exit code 7 (*"Cannot open the parameters file …"*); an empty file still means all defaults (P10) | `cell.c`, reading `parameters.txt` | fixed in 1.5.1 | `test_inputs.py::test_missing_parameters_file_is_reported` |
| B06 | Until 1.5.0, `-D` (and `-F`) expected a list of images but the help said an image; given an image, Cell-ID read the TIFF as text and crashed. Now the help says a list, and a TIFF given as any list stops Cell-ID with exit code 8 | `cell.c`, `read_image_list()` and help | fixed in 1.5.1 | `test_corrections.py::test_dark_given_as_an_image_is_reported` |
| B07 | Until 1.5.0, lists of more than 1000 images were written past the end of fixed arrays: depending on the system and the build, Cell-ID aborted or ran with memory silently overwritten. Now a list of more than 1000 images (also when `treat_brightfield_as_fluorescence_also` takes it beyond 1000) stops Cell-ID with exit code 8 | `cell.c`, `max_files`, `read_image_list()` | fixed in 1.5.1 | `test_robustness.py::test_more_than_1000_images_are_reported`, `test_bright_field_as_fluorescence_beyond_1000_images_is_reported` |
| B08 | `calculate_cut()` squares pixels in float before converting to double: on bright, nearly uniform images the SD is 3–4 times too large (3.4 instead of 1.0 at 36000) | `segment.c`, `calculate_cut()` | xfail | `test_threshold.py::test_sd_of_a_bright_nearly_uniform_image`; exercise `02_umbral` |
| B09 | About 20 variables "may be used uninitialized" (compiler warnings); the log prints uninitialized values (`Cut-max=4.6e-310, Cut-min=6.9e-310`) | several files | documented | `make` with `-O2 -Wall`; every log |
| B10 | The month of the standard TIFF DateTime is read one too high: elapsed times are wrong across the end of a month (600 s become 87 000 s at the end of November, 259 800 s at the end of February) | `date_and_time.c`, `get_date_and_time()` | xfail | `test_time_mapping.py::test_elapsed_time_across_the_end_of_a_month` |
| B11 | DateTime texts in other formats (MetaSeries writes `20191021 18:10:26.792`) are read as garbage without a warning; 600 s become 3600 s | `date_and_time.c`, `get_date_and_time()` | xfail | `test_time_mapping.py::test_non_standard_datetime_is_read_or_reported` |
| B12 | The `-t` mask file lists `a.tot - 1` interior pixels per cell: the loop stops before the last list node | `segment.c`, `output_cells_single_file()` | xfail | `test_outputs.py::test_masks_list_every_interior_pixel` |
| B13 | Until 1.5.0, the help said `-l` was enabled by default; the code defaults it to off (without mask options `BF.out.tif` is 8-bit, with no cell numbers encoded). Since 1.5.1 the help says off by default | `cell.c`, help text | fixed in 1.5.1 | `test_outputs.py::test_help_says_that_l_is_off_by_default`, `test_annotated_image_is_8_bit_without_mask_options` |
| B14 | `append_output` writes the header again, leaving a header line in the middle of `out_all` | `segment.c`, `output_cells_single_file()` | xfail | `test_outputs.py::test_append_output_keeps_a_single_header` |
| B15 | Until 1.5.0, paths longer than 499 characters overflowed a fixed buffer and Cell-ID aborted; names built from shorter paths (`.out.tif`, `COMBINE_`, the `-o` tables) could overflow too. Now an image name or an `-o` name longer than 499 characters stops Cell-ID with exit code 8, and the buffers for the names built from them have room for their suffixes | `cell.c`, `max_strlen`, `read_image_list()`; `segment.c`, output names | fixed in 1.5.1 | `test_robustness.py::test_longer_paths_are_reported`, `test_longer_output_name_is_reported`, `test_paths_of_499_characters_work_with_every_name_built_from_them` |
| B16 | Until 1.5.0, internal error paths (no memory for the work array of the vacuole search, impossible states in the FRET code and in the lists of points) called `exit(0)`: Cell-ID stopped reporting success. Since 1.5.1 they exit with code 9 | `fl_dist.c`, `segment.c`, `split_and_overlap.c` | fixed in 1.5.1 | code reading (the paths cannot be reached from the inputs) |
| B17 | When recombining, `vacuole_area` of the mother is added to itself instead of adding the bud's (`b1->vacuole_area += b1->vacuole_area`): it doubles | `segment.c`, `combine_cells_in_cs_array()` | xfail | `test_recombination.py::test_merged_vacuole_area_is_the_sum` |
| B18 | On a very bright, nearly uniform bright field (65000 ± 1) the variance comes out negative (B08) and the thresholds are NaN, as on a black bright field (no pixel to average). The image gives no cells and the run goes on. Until 1.5.0 such an image crashed Cell-ID ("double free or corruption" on Linux): with NaN thresholds the whole image is one region, which overflowed the stack of the region search (B20). Since 1.5.1 it does not crash, and the log warns that the thresholds are not finite | `segment.c`, `calculate_cut()` (B08), `find_cells()` | fixed in 1.5.1 (the NaN thresholds remain, B08) | `test_threshold.py::test_image_without_finite_thresholds_is_skipped_with_a_warning` |
| B19 | Until 1.5.0, a third-image list (`-g`) with fewer lines than the fluorescence list stopped Cell-ID with exit code 4 and "Couldn't open (null) file", and the extra lines of a longer one were ignored. Since 1.5.1 both stop Cell-ID before reading any image with exit code 3, as for the bright-field list; with `treat_brightfield_as_fluorescence_also` the bright fields count as fluorescence images | `cell.c`, image lists | fixed in 1.5.1 | `test_nucleus_real.py::test_third_image_list_of_another_length_is_reported`, `test_third_image_list_counts_the_bright_field_measured_as_fluorescence` |
| B20 | Until 1.5.0, the explicit stack of the region search (`make_contiguous_list()`) was one place short: when a region covers the whole image, the path of visited pixels can go through every pixel and then push one more neighbour. In `metamorph_deconvolution` mode, where the background is searched as one such region, Cell-ID wrote one place past the end of the stack: depending on the system it ran with memory silently overwritten, or aborted with "double free or corruption". Now the stack has room for that worst case | `contiguous.c`, `do_contiguous_search()` | fixed in 1.5.1 | `test_image_types.py::test_deconvolution_type_finds_bright_cells_on_a_dark_background`; `tests/c/test_regions.c` |
| B21 | Until 1.5.0, the integer parameters were read with C's `%i`: `075` was octal (61), `0x10` hexadecimal (16), `8e3` stopped at the `e` (8) and `2000.7` became 2000, without a message. Now they are whole decimal numbers (`075` is 75) and anything else is an error | `cell.c`, reading `parameters.txt` | fixed in 1.5.1 | `test_parameter_file.py::test_integer_parameters_are_decimal`, `test_integer_parameters_must_be_whole_numbers` |
| B22 | Until 1.5.0, a value that could not be read was not reported: `background_reject_factor=1.25` (with `=`) left it at 0, and a line without a value took the number of the previous parameter line. Now both are errors | `cell.c`, reading `parameters.txt` | fixed in 1.5.1 | `test_parameter_file.py::test_unreadable_values_are_reported` |
| B23 | Until 1.5.0, an `image_type` with none of the known words (`bright`, `confocal`, `decon`, `hex`) was ignored without a message and bright field was used, and without `image_type` an uninitialized buffer was read. Now `image_type` takes its four values whole, anything else is an error, and without it the image is bright field | `cell.c`, image type | fixed in 1.5.1 | `test_parameter_file.py::test_unknown_image_type_is_reported`, `test_without_image_type_the_image_is_bright_field` |
| B24 | With a third image (`-g`), `force_nucleus_in_center` is ignored without a message: the nucleus is searched in the third image | `cell.c`, call to `internal_structure()` | xfail | `test_nucleus_real.py::test_force_nucleus_in_center_applies_with_a_third_image` |
| B25 | With `align_individual_cells` (or `_boundary`), cells are tracked with their moved contours: with the same images at two time points, 13% of the real cells get a new number (8% with `_boundary`); on the real time course, a quarter to a third of the cells change number | `cell.c`, `update_list_of_found_cells()` called between `align_found_cells_to_fl(0)` and `(1)` | xfail | `test_alignment.py::test_individual_alignment_keeps_cell_numbers` |
| B26 | With `recombination_all_new_cells` and `recombination_fl_per_a_nucleus`, the result depends on the order of the lines: `recombination_all_new_cells` sets "has a nucleus" for every cell of the first time point, overriding a nucleus cut checked before it (written after the nucleus line, the buds of the first time point are not merged; written before, they are) | `segment.c`, `recombination_check()` | xfail | `test_recombination.py::test_the_order_of_the_recombination_lines_does_not_matter` |
| B27 | Until 1.5.0, a negative `append_output` offset stopped Cell-ID ("Minimum offset is 0.") with exit status 0 and no output. Since 1.5.1 it is an error of the parameters file, with its line (exit code 2) | `cell.c`, reading `parameters.txt` | fixed in 1.5.1 | `test_outputs.py::test_a_negative_append_offset_is_reported_as_an_error` |
| B28 | `output_individual_cells` writes to `"cells/"` followed by the image path as written in the lists, and creates only `cells/` in the current folder: when the path has a folder (`images/FL.tif`, an absolute path), no image is written and no message is printed | `cell.c`, `strcpy(line,"cells/")`; `segment.c`, `output_individual_cells_to_file()` | xfail | `test_outputs.py::test_individual_cell_images_with_image_paths` |
| B29 | Until 1.5.0, `output_data_to_tif_file()` did not check `TIFFOpen()`: an annotated image that could not be written (a read-only folder, a folder in its place) crashed Cell-ID with a segmentation fault; now the log says *"Couldn't output data to tif file …"* and Cell-ID goes on. With `do_recombination`, the `COMBINE_` image went to `"COMBINE_"` + the bright-field path, which could not be opened when the path had a folder, so recombination always crashed; now it goes next to the bright-field image | `tif.c`, `output_data_to_tif_file()`; `cell.c`, `COMBINE_` | fixed in 1.5.1 | `test_robustness.py::test_annotated_image_that_cannot_be_written_is_reported`, `test_recombination.py::test_recombination_with_images_in_a_folder` |
| B30 | `f.bg` is the average of the three highest bins of a histogram of the pixels outside the cells, widened until they are next to each other. When they never are (a background without a clear peak: uniform noise, two levels), `f.bg` is written as -1000000, with only *"Couldn't get good mode calculation"* in the log | `segment.c`, `background_level()` | xfail | `test_fluorescence.py::test_background_without_a_clear_peak` |
| B31 | Until 1.5.1, FRET split images could not be used over time: at the second time point Cell-ID stopped with *"ERROR: Cell with ID 1000 exceeds the max amount in FRET type images"*, exit code 1 and no `out_all`, whatever the number of cells. Tracking compared the new cells with the copies of the other half, which are numbered from 1000 by design (C101), and stopped there. The original code skipped the copies; Cell-ID 1.5.0 (rcell2, "mask_mod") replaced that by the error. Since 1.5.2 the copies are skipped again: the cells keep their numbers over time | `segment.c`, `update_list_of_found_cells()` | fixed in 1.5.2 | `test_fret.py::test_split_images_over_time_keep_their_numbers` |
| B32 | The log prints the acquisition time of each image (*"The time stamp of this file is …"*) one second early for about half of the seconds of a day: `Int_To_Hours_Minutes_Seconds()` goes through hours in floating point and truncates, so 3661 s is printed as 01:01:00 and 86399 s as 23:59:58. Only the log: `time` in `out_all` is computed from the seconds | `date_and_time.c`, `Int_To_Hours_Minutes_Seconds()` | documented | `tests/c/test_io.c`, `test_hours_minutes_seconds` |
| B33 | `get_exposure()`, called for every fluorescence, dark and third image, copies the characters after `Exposure: ` into a buffer of 500 until it finds a space, without checking the end of the buffer or of the file: when no space follows within 500 characters, it writes past the buffer (AddressSanitizer: stack-buffer-overflow). MetaMorph writes `Exposure: 100 ms`, with the space | `date_and_time.c`, `get_exposure()` | fixed in 1.6.0: the copy also stops at the end of the file or of the buffer | `tests/c/test_io.c`, `test_exposure` |
| B34 | With FRET split images (the `fret` parameter), `find_split_regions()` looks for the band between the halves in the 200 rows around the middle of the image, without checking that the image has them: with fewer than 200 rows it writes outside its array (AddressSanitizer: SEGV with 150 rows) | `split_and_overlap.c`, `find_split_regions()` | fixed in 1.6.0: fewer than 200 rows give *"A FRET split image needs at least 200 rows"* and exit code 4; 200 is the smallest it handles (checked with AddressSanitizer: 198 and 199 rows still wrote outside) | `tests/c/test_fret.c`, `test_find_split_regions_small_image` |
| B35 | An image with more than one sample per pixel (RGB) was read as if it were grey: each row copied three times its width into the array, so a 16-bit RGB image wrote outside it (AddressSanitizer: heap overflow) and an 8-bit one gave pixels mixed across rows, without a warning. Now the image is refused: *"Cell-ID reads grey-level images only"*, exit code 4 | `tif.c`, `get_data_from_tif_file()` | fixed in 1.6.0 | `tests/c/test_io.c`, `test_unsupported_images` |
| B36 | The number of pixels was computed as `int` (`xmax*ymax`): an image that declares 70000 x 70000 pixels overflowed it (UndefinedBehaviorSanitizer), and the memory reserved with the wrong size, or not at all, was then written. Now an image with more pixels than an `int` counts is refused (*"Image size ... is not supported"*, exit code 4), and every reservation of the reader is checked | `tif.c`, `get_data_from_tif_file()` | fixed in 1.6.0 | `tests/c/test_io.c`, `test_unsupported_images` |
| B37 | A tiled TIFF cannot be read by rows: libtiff said so, but the reader went on and returned an image of uninitialized memory. Now it is refused (*"Cell-ID reads images in strips only"*, exit code 4), and a row that cannot be read stops the reading too | `tif.c`, `get_data_from_tif_file()` | fixed in 1.6.0 | `tests/c/test_io.c`, `test_unsupported_images` |
| B38 | `read_tags()`, Cell-ID's own reader of TIFF tags (used by `get_date_and_time()` for every image when pairing by time), on a damaged file: a tag directory without tags made it dereference NULL (a crash), and a directory pointing back to one already read made it loop for ever. Now both give no time, as a file without DateTime does (a loop is found as in Brent 1980: one directory is kept and replaced after 1, 2, 4, 8... steps). Its reservations are checked, and the tag list is freed on every path (the old cleanup leaked 32 bytes per image) | `date_and_time.c`, `read_tags()` | fixed in 1.6.0 | `tests/c/test_io.c`, `test_damaged_tag_directories` |
| B39 | With bright-field images, the line *"Cut-max=…, Cut-min=…"* of the log prints `min1`, which that branch never sets: the value printed is whatever was in memory. Only the log line is wrong; the cut does not use it | `segmentation.c`, `find_cells()` | documented; to fix in stage 3 (inside `find_cells()`) | `valgrind` on a run of the real data |
| B40 | When an output file of the measurements cannot be opened (`out_all`, or one of the six files of `paw_output`), Cell-ID printed *"Couldn't open file …"* but went on and ended with exit code 0, without the measurements. With `paw_output`, the message named `_part5` when the fourth or the sixth file failed, and the files already opened were left open. Now the message names the file, the files open are closed, and Cell-ID stops with exit code 7 | `output.c`, `output_cells()`; `cell.c`, `main()` | fixed in 1.6.0 | `test_outputs.py::test_paw_output_names_the_file_it_cannot_open`, `test_paw_output_that_cannot_be_written_is_an_error`, `test_r_output_that_cannot_be_written_is_an_error` |
| B41 | The masks file of `-t` (`out_all_masks.tsv.gz`) is opened with `gzopen()` without checking the result: when it cannot be written, the masks are lost without a message and Cell-ID ends with exit code 0 | `output.c`, `output_cells_single_file()` | xfail; to fix in stage 3 | `test_outputs.py::test_masks_file_that_cannot_be_written_is_an_error` |
| B42 | With no arguments, Cell-ID should show its help (the code checks `argc==1`), but the check is inside the loop over the arguments, which does not run when there are none: Cell-ID looks for `parameters.txt` in the current folder and stops with exit code 7 | `cell.c`, `parse_command_line()` | xfail; to fix in stage 3 | `test_command_line.py::test_no_arguments_show_the_help` |
| B43 | `--param=name` does not read `name`: `getopt()` takes it as the unknown option `-` followed by `-p` with the value `aram=name`, and the second pass only recognizes `-p` and `--param` as whole words. `--param name` works | `cell.c`, `parse_command_line()` | xfail; to fix in stage 3 | `test_command_line.py::test_param_with_an_equal_sign` |
| B44 | With `image_type hexagonal_grid`, `find_cells()` crashes (segmentation fault). `FFT_2d()` returns NULL unless the side of the image is a power of 2, and `find_cells()` reads its result without checking; it also expects a square image. The loop that copies the image tests `i` instead of `k` (a typo), so it may not copy anything. The type is documented as not for cells and not tested | `segmentation.c`, `find_cells()` | xfail; to fix in stage 3 (inside `find_cells()`) | `test_configuration.py::test_hexagonal_grid_does_not_crash` |
| B45 | With `do_recombination`, the `COMBINE_` image was written in two places: inside the loop over images, for the previous bright field when a new one comes, and at the end, for the last one. B29 was fixed only at the end: inside the loop the image still went to `"COMBINE_"` + the bright-field path, so with images in a folder and more than one bright field every `COMBINE_` image but the last was lost (the log said *"Couldn't output data to tif file COMBINE_images/…"*, and Cell-ID went on). Now both places call `write_combined_image()` | `cell.c`, `main()` (two copies of the same code) | fixed in 1.6.0 | `test_recombination.py::test_recombination_with_images_in_a_folder_and_two_bright_fields` |
| B46 | When the flat of a channel (`-F`) could not be used, because it could not be opened or its size was not the one of the images, Cell-ID said so and left the first image of that channel without correction; but the flat was already marked as loaded (`flat_cur`), so the next image of the channel was multiplied by a NULL array: segmentation fault. Now Cell-ID stops with exit code 4 (cannot be opened) or 6 (another size), as for any other image | `cell.c`, `apply_flat()` | fixed in 1.6.0 | `test_loading.py::test_flat_that_cannot_be_used` |
| B47 | With `image_type metamorph_deconvolution`, `find_cells()` searches its cut by raising `cut_low` in steps of 10 while the number of very small regions does not fall. On an image without small regions (one without noise, for instance) that number stays 0, which is never below its maximum, 0: the search never ends (`cut_low` grows until adding 10 no longer changes it) | `segmentation.c`, `find_cells()` | xfail; to fix in stage 3 (inside `find_cells()`) | `test_image_types.py::test_deconvolution_type_on_an_image_without_noise_ends` |
| B48 | With a mask option (`-l`, `-i`, `-m`) and `do_recombination`, the merged contours image (`COMBINE_…out.tif`) did not encode the contours with the cellID (65535 − cellID − 1), as `BF.tif.out.tif` does: they took one value (the brightest of the bright field, or with `-m` the only value besides 0), so the merged cells could not be read back from the image as a mask. `BF.tif.out.tif` gets its contours from `add_cell_mask_data()`; the merged image got them from `add_boundary_points_to_data()`. Drawing it with `add_cell_mask_data()` needed one more change: a bud merged into its mother keeps pointers to its old contour, whose points `combine_cells_in_cs_array()` freed or joined to the mother's, so `add_cell_mask_data()` now skips the cells marked as merged (x < 0), as `add_cell_number_to_the_data()` does | `cell.c`, `recombine_cells()`; `output.c`, `add_cell_mask_data()` | fixed in 1.6.0 | `test_recombination.py::test_merged_contours_are_encoded_with_the_cellid` |

### B01 — Neighbour count in `neighboring_points()`

The row below the pixel counts `d[u3]` three times instead of `d[u3]`, `d[u3+1]` and
`d[u3-1]`. Since `make_boundary_list()` moves to the neighbour with the highest count, the
traced contour changes. Present since Cell-ID 1.0.

Impact measured on `samples_cellid` (3 positions × 3 time points, 5046 cells), comparing
with a patched copy: only 17% of contours are identical; `a.tot` changes in 42% of cells
(median 0.34%, p95 1.6%), `perim` in 83% (median 0.51%, p95 6.4%), `fft.stat` in 85%
(median 2.9%, p95 18%); 0.55% of cells change side of the filter `fft.stat < 0.3`;
tracking is almost unaffected. 61% of affected cells differ only within 4 pixels of the
contour's starting point (see C04). Kept because it is the reference behaviour of every
dataset processed so far; fixing it is a joint decision with rcell2 (M01).

### B02 — Channel flags

`flag[i] = flag[i-1] + 1` is used as the default for a new channel, instead of the next
unused number. Listing `YFP_t1, CFP_t1, YFP_t2, RFP_t2` gives flags 0, 1, 0, 1: RFP and
CFP share flag 1 and cannot be told apart in `out_all`. With the usual order (all
channels in every time point, always in the same order) it does not happen.

### B10 and B11 — Acquisition times

Images without the MetaMorph private tag are dated from the standard TIFF DateTime tag,
parsed by fixed character positions. The code adds 1 to the month, with the comment "Does
months as 0 to 11", but the TIFF standard uses 1–12: November 30 becomes "December 30"
and December 1 "month 13". Within a month the error cancels out; across the end of a
month (except December to January) the elapsed time is wrong.

Any other text format is read at the same fixed positions. The lab's images, written by
MetaSeries, store `20191021 18:10:26.792` (no colons, milliseconds) and their processed
bright-field images have no DateTime at all, so time mapping cannot work on them: they
must be processed with `bf_fl_mapping list`, which is what rcell2 does.

### B06 — Dark and flat options

Until 1.5.0, the help described `-D <path>` as "a 'dark' image", but the code opens it as
a text list of images (default `dark.txt`). Passing an image made `fscanf("%s")` read
binary data into a fixed buffer, and the process was killed by a segmentation fault.
Since 1.5.1 the help says a list, and every list is read by `read_image_list()`, which
recognizes a TIFF image and stops with exit code 8. Accepting an image as well as a list
is a new option (M06).

## Characterized behaviour

### Inputs and configuration

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C01 | Without `bf_fl_mapping list`, fluorescence images are sorted by acquisition time and paired with the closest bright-field image; `time` is the elapsed seconds. In list mode, line *n* of each list goes together and `time` is written as 0 | `test_time_mapping.py`; lists of different length exit with code 3 (`test_inputs.py::test_lists_of_different_length_are_rejected`) |
| C02 | The channel (`flag`) of a fluorescence image is decided by the first three letters of its file name | code; B02; `test_real_data.py::test_each_channel_keeps_its_flag_in_every_time_point` |
| C03 | A flat image is used only for fluorescence images whose names start with the same three letters; otherwise it is ignored with one log line | `test_corrections.py::test_flat_needs_the_same_name_prefix` |
| C04 | A dark image is used for fluorescence images with the same exposure time; images without that metadata all report -999 and therefore match | code; `test_corrections.py::test_dark_image_is_subtracted` |
| C05 | Image paths cannot contain spaces: the lists are read word by word, so the first word cannot be opened (exit code 4) | `test_robustness.py::test_paths_with_spaces_are_split` |
| C06 | Clean failures have their own exit codes: 2 invalid parameters file (since 1.5.1), 3 lists of different length (also the `-g` list, since 1.5.1), 4 image that cannot be opened (missing, not a TIFF), 5 a flat image (`-F`) without acquisition time when pairing by time (undocumented until 1.6.0; bright-field, fluorescence and third images without it only get *"Couldn't get date and time"* in the log and time 0, Q08), 6 images of different size, 7 parameters file (since 1.5.1), list or output that cannot be opened (a missing `-b` or `-f` gives "Couldnt open file (null)."; a missing `-o` folder is found only at the end, after all the work), 8 a list that is not valid: more than 1000 images, a name longer than 499 characters, or a TIFF image instead of a list; also an `-o` name longer than 499 characters (since 1.5.1), 9 internal error (since 1.5.1; until then 0, B16). Without `-o` the tables are `Output_all` and `Output_bf_fl_mapping` in the current folder | `test_robustness.py`, `test_inputs.py` |
| C07 | Empty image lists are not an error: `out_all` has only the header | `test_robustness.py::test_empty_lists_give_an_empty_table` |
| C08 | Cell-ID contains a reader of Olympus `.oif` files (`oif_load()`), but nothing calls it: Cell-ID cannot read those files | code: no caller |
| C09 | `-z` writes `time_of_t0.txt` with the acquisition time of the first fluorescence image, in seconds since midnight, or 0 when pairing by list | `test_time_mapping.py::test_z_option_writes_the_time_of_the_first_image` |

### Segmentation (`find_cells()`)

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C10 | Two thresholds, `mean ± background_reject_factor × SD`: pixels above the upper one are cell interior, below the lower one cell border, the rest background. The interior must be brighter than the background | code |
| C11 | `calculate_cut()` ignores pixels ≤ 0.1, but it runs after the flattening (C17), which shifts every pixel: zero pixels are rarely skipped | `test_threshold.py::test_zero_pixels_are_changed_by_the_flattening` |
| C12 | Hard-coded constants: background regions over 1000 pixels are background, border regions under 50 pixels become interior, interior regions under 75 pixels are dropped, overlaps over 30% remove a cell, splits ignore paths under 5 pixels. `min_pixels_per_cell` below 75 has no effect | code; `test_geometry.py::test_regions_under_75_pixels_are_never_found` |
| C13 | Cells touching the image edge are discarded | `test_geometry.py::test_cells_touching_the_image_edge_are_discarded` |
| C14 | Cells that touch are kept apart by the dark ring between them in the bright field. A single region with a neck is split only when both split parameters allow it (P04) | `test_geometry.py::test_touching_cells_are_split` |
| C15 | Cells whose circularity cannot be computed are removed, so `fft.stat = -1` never reaches `out_all` | code |
| C16 | Cells removed from the arrays are replaced by the last one, so `cellID` order depends on internal details: compare cells by position, not by number | code |
| C17 | Before the threshold, the bright field is flattened in place: the best-fitting plane (linear in x and y, 10 iterations) is subtracted (`flatten_image()`). Linear illumination gradients up to ±8000 levels leave every cell unchanged. This explains Q01: the threshold statistics are those of the flattened image | `test_threshold.py::test_linear_illumination_gradients_are_removed` |
| C18 | In a real confocal transmission image (Zeiss LSM 800, T-PMT detector, 63×) the inside of the cells is darker than the background, with a bright halo: the opposite polarity of a bright field. With size limits for 63×, `confocal_transmission` found 7 of 11 whole cells, and 15 of its 22 objects were halos and fragments. Inverting the image found 9 of 11 (10 of 19 objects not cells); segmenting on the smoothed sum of two fluorescence channels in `decon` mode found 11 of 11 (3 of 14 not cells), but the cells were counted on those same channels, which favours that option (Q06) | experiment on a 768 × 768 crop with transmitted light and three fluorescence channels (not distributed) |
| C19 | `confocal_transmission` is the bright-field algorithm without the flattening: with even illumination both find the same cells; with a gradient of ±8000 levels bright field finds the 25 synthetic cells and confocal transmission 22. `metamorph_deconvolution` finds bright cells on a dark background (25 of 25 synthetic cells) | `test_image_types.py` |
| C100 | Saturated pixels in the bright field (at the camera's maximum, 65535 in 16 bits). Scattered pixels move the thresholds a little, since they raise the mean and the SD: with 100 of them (0.13% of the image) the 25 reference cells are found with the same areas (within 1%); with 1000 (1.3%) most areas change by under 1%, one by 9.5%. A saturated **region**, such as an artifact (debris, agar, an aggregate), is found as one more round cell when it has at least `min_pixels_per_cell` pixels, although it has no dark ring, and the neighbouring cells do not change; smaller ones are dropped. Such objects must be filtered afterwards, for example by their fluorescence | `test_threshold.py::test_scattered_saturated_pixels_leave_the_cells_as_they_are`, `test_saturated_region_of_cell_size_is_found_as_a_cell`; experiment |
| C101 | With `fret bf_bottom_and_top`, cells are found in both halves of a split image. On a synthetic split image (16 cells per half, a dark band between the halves in the fluorescence image) the cells of the bottom half are numbered from 0 and the same cells in the top half get the same number plus 1000, with the same area | `test_fret.py::test_split_image_numbers_the_copies_from_1000` |
| C102 | The command line is read twice: `getopt()` with the options `p:b:f:g:o:D:F:limtwzh`, then a pass by hand for `-p`, `--param` and the help (`-?`, `--help`). An unknown option, or one without its value, is printed (*" - unknown option: x"*) and the run goes on; words that are not options are printed and ignored. Two branches never run: `case ':'` (`getopt()` returns `':'` only when the options start with `:`) and `--param=` in the second pass (B43) | `test_command_line.py` |
| C103 | When an output image cannot be written, Cell-ID goes on, and the measurements are still written: a `.out.tif` gets the line *"Couldn't output data to tif file …"*, but an image of a cell (`output_individual_cells`) gets only the message of libtiff, because `output_individual_cells_to_file()` always returns 1; its line *"Couldn't output individual to tif file …"* never runs | `test_outputs.py::test_output_images_that_cannot_be_written` |
| C104 | The third image (`-g`) is taken in the order of its list, one for each fluorescence image: Cell-ID calculates which one is closest in time to the fluorescence image, but a later line, marked *"Hack to just take next third image"* (11/29/04), replaces that choice with the next one of the list. The list must have one image per fluorescence image (checked when the lists are read), so it never goes past its end | Read in the code (`load_third_image()`) |

### Contours

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C20 | The contour is traced on the background pixels that touch the cell (an outer ring), starting from the cell's leftmost pixel | code; Python emulation matches the C contours exactly; `tests/c/test_regions.c` |
| C21 | The walk stops when it returns to the first point, or at a dead end within one pixel of it; the first point is not repeated, and every consumer closes the polygon | code |
| C22 | `a.tot` is the filled polygon: the true area plus about half of the dark ring, 12–18% larger than the inner region on synthetic cells | `test_geometry.py::test_area_is_close_to_the_true_area` |
| C23 | `fix_spirals()`, `clean_up_tails()` and `circularize_points()` exist but are never called | code |

### Measurements

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C30 | `perim`, `maj.axis` and `min.axis` are measured on 128 rays from the contour's centroid, not on the pixel chain; on concave cells a ray can miss or cut the contour twice. On circles `perim` is within 2% of the perimeter of a circle of equal area | code; `test_geometry.py::test_perimeter_of_circles` |
| C31 | `fft.stat` is the square root of the sum of `|F(ω)|²` for ω > 0 divided by `|F(0)|` (the 2012 protocol is right; the 2007 supplement omits the root) | code |
| C32 | On a flat fluorescence image, every sum is the value times its area, and the annuli are nested | `test_fluorescence.py` |
| C33 | Measurements depend on image orientation: flipping vertically or rotating changes the area of ~83% of real cells (median 0.5%, p95 2%); flipping left-right keeps 81% identical. Fixing B01 does not remove it | `test_real_data.py::test_measurements_depend_on_image_orientation` (see Q02) |
| C34 | `fft.stat` is about 0.02 on circles and 0.24–0.27 on ellipses, budding cells and mating projections: all below the usual filter `fft.stat < 0.3`, which only removes very irregular objects | `test_geometry.py::test_circularity_separates_round_from_elongated_cells` |
| C35 | `maj.axis` and `min.axis` are whole lengths (diameters): on circles, within 3% and 7% of twice the radius of the circle of area `a.tot` | `test_columns.py::test_axes_are_full_lengths` |
| C36 | Volumes and surface, in pixel units. On circles of radius 8–20, against a sphere of the radius of area `a.tot`: `con.vol` within 3%, `sphere.vol` 1–8% high, `rot.vol` 5–12% low, `a.surf` within about 11% of the surface. On 2:1 ellipses, against the prolate spheroid with the same axes: `rot.vol` within 7%, `con.vol` 20–40% high, `sphere.vol` 8–25% high | `test_columns.py::test_volumes_of_round_cells`, `test_volumes_of_elongated_cells` |
| C37 | `f.local.bg` is the mean fluorescence on the line 5 pixels outside the contour (128 rays), leaving out pixels inside any cell widened by 1 pixel; `a.local` counts the pixels of the line and `a.local.bg` those used. `f.local2.bg`, `a.local2`, `a.local2.bg`: the same at half the minor axis. On the real YFP image, `f.local.bg` is a median 12 units above `f.bg` | `test_columns.py::test_local_background_of_isolated_cells`, `test_local_background_skips_neighbouring_cells`; experiment |
| C38 | `num.pix` counts the pixels inside the contour (the size limits apply to it) and `a.tot` the pixels summed in `f.tot`, those inside the image; as cells touching the edge are discarded (C13), both are equal (all 97 real cells) | `test_columns.py::test_num_pix_and_a_tot_agree_on_real_cells` |

### Fluorescence corrections and alignment

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C40 | The dark image is subtracted exactly | `test_corrections.py::test_dark_image_is_subtracted` |
| C41 | The flat correction brings a ±20% linear illumination gradient within 1% | `test_corrections.py::test_flat_field_evens_out_the_illumination` |
| C42 | Image alignment finds integer offsets exactly up to about 10 pixels | `test_alignment.py::test_fluorescence_is_realigned_to_the_bright_field` |
| C43 | Alignment is a local search from (0, 0): large shifts (20 pixels with cells 56 pixels apart) end at a wrong offset | `test_alignment.py::test_large_shifts_are_not_recovered` |
| C44 | `align_individual_cells` recovers cells moved up to 2 pixels each | `test_alignment.py::test_each_cell_is_realigned_individually` |
| C45 | No alignment mode changes contours or shapes | `test_alignment.py::test_alignment_never_changes_the_geometry` |
| C46 | `align_individual_cells_boundary` measures ~12% less fluorescence on uniformly fluorescent cells (probably meant for membrane signals) | experiment (see Q03) |
| C47 | On real images shifted on purpose by up to 12 pixels, `align_fl_to_first` finds the shift exactly; `align_fl_to_bf` too on YFP, while on CFP it ends at the shift plus (1, −1), the offset it also finds without any shift | `test_alignment.py::test_real_images_are_realigned` |
| C48 | `align_individual_cells` moves each contour, up to 10 pixels, to where it gathers the most fluorescence, also when nothing moved. On the real YFP image, 44% of the contours move 5 pixels or more and 27% reach the limit: dim cells are pulled towards bright neighbours, and `f.tot` rises by more than 10% in one cell in nine (up to 86%). On CFP, more even, `f.tot` changes by less than 10%. The `_boundary` variant changes `f.tot` by more than 10% in 26% (YFP) and 44% (CFP) of the cells. The moved contours are drawn on the fluorescence `.out.tif`; no column reports the shifts | `test_alignment.py::test_individual_alignment_moves_cells_that_did_not_move`; experiment (shifts, with a copy of Cell-ID that prints them) |

### Recombination

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C90 | With `do_recombination` and `recombination_fl_per_a_nucleus <flag> <cut>`, a cell without nucleus (`f.nucl / a.nucl - f.bg < cut`) is merged into the neighbouring cell with a nucleus: areas, sums of fluorescence, annuli and volumes are added | `test_recombination.py::test_buds_without_nucleus_are_merged_into_their_mothers` |
| C91 | The merged bud keeps its row and measurements; its `xpos` and `ypos` become `-999 - (mother's cellID)`. Analyses must drop these rows, or the bud is counted twice | `test_recombination.py::test_merged_buds_stay_in_the_table_marked_by_their_position` |
| C92 | `perim` of a merged cell is the sum of both perimeters (including their shared boundary); position and shape statistics keep the mother's values | `test_recombination.py::test_merged_perimeter_is_the_sum_of_perimeters` |
| C93 | `recombination_all_new_cells` treats every cell appearing after the first time point as a bud | `test_recombination.py::test_cells_that_appear_later_are_merged` |
| C94 | Cells under 75 pixels are always considered buds (hard-coded `recombination_min_pixels`) | code |
| C95 | The recombination cuts subtract `f.bg` from the fluorescence per pixel (`f.nucl / a.nucl - f.bg` for `recombination_fl_per_a_nucleus`, `f.tot / a.tot - f.bg` for `recombination_is_a_cell_fl_per_a`), so they are affected by B03 and B30: on noise-free images (`f.bg = 0`) the same cell scores about 1000 higher. Placing the nucleus does not use `f.bg` | experiment |
| C96 | In a time course, only cells that appear at the current time point can be merged; a merged bud leaves the tracking, so it is merged again at every time point with a new `cellID`, while the mothers keep theirs | `test_recombination.py::test_merged_buds_get_a_new_number_at_every_time_point` |
| C97 | A cell without a nucleus is merged into the cell with a nucleus that overlaps most its contour widened by up to 10 rings, and only if both contours come within about 2 pixels (squared distance ≤ 5); otherwise "Cells too far apart to combine" or "Tried 10x to match … giving up", and the cell stays | `test_recombination.py::test_only_touching_cells_are_merged` |
| C98 | On the nucleus example (67 cells, histone as flag 0), `f.nucl / a.nucl - f.bg` goes from 65 to 5200 without a clear gap. Cells without nucleus and cells merged for cuts 300, 500, 900 and 1500: 11/7, 20/11, 32/12, 40/10; 2–3 of the merged cells have 300 pixels or more (median cell 355), whole cells rather than buds | `test_recombination.py::test_recombination_on_the_nucleus_example`; experiment |
| C99 | `max_dist_over_waist_t0` and `max_split_over_minor_t0` apply to the first bright field only: on the real image (97 cells), `max_dist_over_waist_t0 100` or `max_split_over_minor_t0 0.1` leave 87 cells and `max_dist_over_waist_t0 3` gives 100 at the first time point, and the same image gives 97 at the second; with fewer splits first, 10% of the cells at the second time point get new numbers | `test_parameter_file.py::test_first_time_point_variants_apply_to_the_first_image_only`; experiment (numbers) |

### Outputs

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C70 | `-l` writes each contour in `BF.out.tif` with intensity `65535 - cellID - 1`: the same pixels as the contour in the `-t` mask file | `test_outputs.py::test_masks_boundary_is_the_contour_labelled_by_l` |
| C71 | `-i` writes interior and contour with `65535 - cellID - 1`; with `-w` the interior is lowered by an offset (5000 by default) so it can be told from the contour | `test_outputs.py::test_fill_option_encodes_each_whole_cell`, `test_offset_option_separates_interior_from_contour` |
| C72 | `-m` replaces the image by the masks: one value per cell plus the background | `test_outputs.py::test_mask_only_option_removes_the_image` |
| C73 | The interior pixels of the masks include most contour pixels (60 of 78 on a synthetic circle), because the polygon runs through the contour pixels' centres (see C22) | experiment |
| C74 | `paw_output` writes the same numbers as the R format, without header, split into six files (`out_all`, `out_all_part2` to `out_all_part6`); the table with header is no longer written | `test_outputs.py::test_paw_output_has_the_same_numbers`, `test_paw_output_replaces_the_r_table` |
| C75 | `output_individual_cells` writes a cropped 8-bit image per cell and per image into `cells/` | `test_outputs.py::test_individual_cell_images` |
| C76 | `append_output` appends the new rows to an existing `out_all` | `test_outputs.py::test_append_output_adds_the_new_rows` |

### Nucleus and tracking

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C50 | The nucleus position is found exactly for small nuclei; `f.nucl` is the sum within the disc of `nucleus_radius_3` (4 pixels, 49 pixels of area, `a.nucl`, by default) | `test_nucleus.py` |
| C51 | A nucleus larger than the search disc gives a plateau of equal sums; the first position in scan order (topmost) is kept, so `ypos.nucl` can be one pixel off | `test_nucleus.py::test_large_nucleus_is_placed_at_the_first_tied_position` |
| C52 | Cells moved a few pixels between time points keep their number | `test_tracking.py` |
| C53 | On the real time course, 87 of 97 cells keep their number through 3 time points | `test_real_data.py::test_most_cells_are_tracked_through_the_time_course` |
| C54 | With a third image and `third_image nuclear_label`, the nucleus is placed where the third image is brightest, whatever the fluorescence image shows | `test_internal_structure.py::test_third_image_locates_the_nucleus` |
| C55 | With `third_image vacuole_label`, the third image is masked (kept, minus its mean and divided by 10, only where the fluorescence is more than 100 above its own mean) and used to place the nucleus. The code that would leave the vacuole out of the fluorescence sums is disabled (`if (0==1)`): `f.tot`, `a.tot` and the vacuole columns are those without a third image. Experimental; not recommended | `test_nucleus_real.py::test_vacuole_label_does_not_exclude_pixels`, `test_internal_structure.py::test_third_image_locates_the_nucleus` |
| C56 | With a nuclear label, `f.nucl.tag1` to `f.nucl.tag6` measure the third image around the nucleus (`f.nucl.tag1` within 2 pixels); `f.nucl` keeps measuring the fluorescence image | `test_internal_structure.py::test_tag_columns_measure_the_third_image` |
| C57 | `treat_brightfield_as_fluorescence_also` measures the bright field as one more channel, exactly as if given as a fluorescence image, once per time point and with its own flag | `test_internal_structure.py::test_bright_field_can_be_measured_as_a_channel`, `test_bright_field_channel_once_per_time_point` |
| C58 | The vacuole is the darkest contiguous region inside the cell. On noise-free images none is found, even with a dark region; with noise, one is always reported, also in cells without a vacuole (14–55 false pixels); a dark disc of 81 pixels is reported with 85–135 | `test_internal_structure.py` (three tests) |
| C59 | On real images with a histone marker (67 cells), the nucleus searched on the histone is within a median 0.7 pixels of the histone's own centre (91% within 3 pixels); on Ste12-YFP, 1.6 pixels; on a non-nuclear channel (Prm1-mCherry), 6.7 pixels. With the histone as third image, every channel gets exactly the histone's nucleus. Between four focal planes of the histone, the position moves 1 pixel or less in most cells | `test_nucleus_real.py`; `tests/data/nucleus` |

### Memory checks

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C81 | **Results depend on fused multiply-add (FMA) instructions.** Compilers may fuse `a * b + c` into one instruction that rounds once instead of twice (clang does by default on ARM, such as Apple Silicon Macs, and any compiler with `-march` flags that enable FMA). The last-bit differences change the result: one of 16 synthetic cells is lost, and 13 tests fail. `cellid` always compiles with `-ffp-contract=off` (`FP_FLAGS` in the `Makefile`), which reproduces the reference results on every platform. Programs that compile Cell-ID without that flag on such machines (probably rcell2 on Apple Silicon) can give different results | experiment: clang and gcc with `-march=haswell` on Linux reproduce exactly the 13 failures of the macOS CI job; `-ffp-contract=off` removes them |
| C80 | The test suite runs without any AddressSanitizer or UndefinedBehaviorSanitizer report: the code paths it exercises have no detected memory errors (memory leaks are not checked). Until 1.5.0 the exception was `metamorph_deconvolution` mode (B20) | `make sanitize` (CI job "Tests con sanitizers") |

### Differences between versions

| ID | Behaviour | Evidence |
| --- | --- | --- |
| C60 | Segmentation and measurements are identical from 1.0 to 1.4.6 (same `out_all` except `time`) | experiment |
| C61 | 1.5.0 accumulates the threshold in double instead of float; contours of ~6% of cells differ by 1–2 pixels from 1.4.6. Applying only that change to 1.4.6 reproduces 1.5.0 exactly | experiment; `test_reference.py::test_threshold_in_double_precision` |
| C62 | 1.4.6 writes `con.vol` twice (57 columns); 1.5.0 writes it once (56) | code |

## Parameters

| ID | Effect | Evidence |
| --- | --- | --- |
| P01 | Before matching cells between time points, Cell-ID finds the offset that best overlaps the whole image with the previous one: a drift of the whole field (30 pixels tested) keeps every cell number | `test_parameters.py::test_drift_of_the_whole_field_is_compensated` |
| P02 | `tracking_comparison` is the minimum overlap (intersection over union) between a cell and its previous contour, after the drift correction. For cells 25 pixels wide, 0.2 tolerates an individual displacement of 12 pixels (lost at 14), 0.5 tolerates 6 (lost at 8), 0.1 tolerates 16 | `test_parameters.py::test_tracking_comparison_is_the_minimum_overlap` |
| P03 | `background_reject_factor` on the real crop finds 114, 118, 108, 97, 96, 83, 58 and 4 cells with 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0 and 3.0. Cell-ID's own default is 3.0, used when the name is misspelt (B04). Synthetic cells are insensitive to it (their contrast is ideal) | `test_parameters.py::test_background_reject_factor_on_real_images`; experiment |
| P04 | A fused region is split only if its pinch ratio (path along the contour over straight distance, 5.3 for two 22-pixel circles with a 9-pixel neck) exceeds `max_dist_over_waist` *and* the cut (12 pixels there) is shorter than `max_split_over_minor` times the minor axis of each half (23). With the usual 8 and 0.5, such doublets are never split; with 4 and 1.0 they are | `test_parameters.py::test_fused_doublets_*` |
| P05 | `a.nucl1` to `a.nucl6` are discs of radius `nucleus_radius_1` to `_6` (2 to 7 pixels by default) around the nucleus, cut by the cell contour; `f.nucl` and `a.nucl` repeat the third disc (`nucleus_radius_3`, 4 pixels by default). A radius of 0 means the whole cell. The radii are echoed in the log ("Using nucleus radii …") | `test_parameters.py::test_default_nucleus_radii`, `test_nucleus_radii_are_configurable`; `test_nucleus_real.py::test_f_nucl_is_the_disc_of_the_third_radius`, `test_a_radius_of_zero_is_the_whole_cell`, `test_radii_are_reported_in_the_log` |
| P06 | `force_nucleus_in_center` places the nucleus at the cell's position (`xpos`, `ypos`), except with a third image (B24) | `test_parameters.py::test_nucleus_can_be_forced_to_the_cell_centre` |
| P07 | `min_pixels_per_cell` and `max_pixels_per_cell` compare `num.pix`, the pixels inside the contour (equal to `a.tot`, C38; but see C12 for the hard-coded 75) | `test_parameters.py::test_size_limits_apply_to_num_pix` |
| P08 | The size limits depend on the magnification. Cells 60 pixels across (about 2800 pixels, like yeast at 63×) exceed the default `max_pixels_per_cell 2000` and are dropped **without warning**. On a real confocal image at 63× (77.5 nm pixels), the defaults dropped the real cells and kept only fragments (median 240 pixels); `max_pixels_per_cell 8000` and `min_pixels_per_cell 300` found cell-sized objects | `test_parameters.py::test_default_size_limit_drops_cells_imaged_at_high_magnification`; experiment on a Zeiss LSM 800 crop (not distributed) |
| P09 | `recombination_is_a_cell_fl_per_a <flag> <cut>` leaves out of the recombination the cells whose `f.tot / a.tot - f.bg` is below the cut: with buds at about 860, a cut of 800 merges them and 900 does not | `test_recombination.py::test_dim_cells_are_left_out_of_recombination` |
| P10 | Cell-ID's own values, used for missing parameters: `max_split_over_minor` 0.5, `max_dist_over_waist` 6, `background_reject_factor` 3.0, `max_pixels_per_cell` 1500, `min_pixels_per_cell` 75, `tracking_comparison` 0.2, bright field, pairing by time. rcell2 uses 8, 0.75 and 2000 for the three that differ | `test_parameter_file.py::test_cellid_defaults_differ_from_rcell2` |
| P11 | `parameters.txt` format (read strictly since 1.5.1): one parameter per line, its name and the values it takes, then optionally a note after `#`; blank lines and lines starting with `#` are skipped. Names are compared whole, switches take no value, whole numbers are decimal and words are one of the listed values. Any other line is an error: Cell-ID lists every error with its line number and stops with exit code 2. A repeated parameter keeps its last value. Each value is echoed in the log under "Using parameters:" | `test_parameter_file.py::test_each_basic_parameter_is_read_as_written`, `test_file_format`, `test_every_line_must_be_a_known_parameter`, `test_every_error_is_listed`, `test_first_time_point_variants_are_read` |
| P12 | `bf_fl_mapping` takes `list` or `time`; any other value is an error (until 1.5.0, a value containing "list" or "time" was read as that, `lista` meant `list`, and any other fell back to `time` with a message) | `test_parameter_file.py::test_mapping_is_list_or_time`, `test_any_other_mapping_is_an_error` |
| P13 | The nucleus position is searched with the disc of `nucleus_radius_1` (2 pixels by default); the other radii only change what is measured around it. On real images with a histone marker, distance to the histone's centre (median, and share within 3 pixels): radius 1, 0.99 px (91%); 2, 0.71 px (91%); 3, 0.53 px (91%); 4, 0.64 px (88%); 5, 1.42 px (72%) | `test_nucleus_real.py::test_the_nucleus_is_searched_with_the_first_radius`; experiment on `tests/data/nucleus` |
| P14 | `third_image` takes `nuclear_label` or `vacuole_label`; any other value is an error (until 1.5.0, a value without "nuclear" or "vacuole" printed "Unknown third image type, ignoring third images." and the third images were not used) | `test_nucleus_real.py::test_unknown_third_image_type_is_reported` |
| P15 | `align_fl_to_bf` aligns every fluorescence image to the bright field of its time point (one "Offset for new fluorescence image" line per image), although the log says "Will align first FL files to brightfield." | `test_alignment.py::test_every_fluorescence_image_is_aligned_to_its_bright_field` |
| P16 | `align_fl_to_bf` and `align_fl_to_first` exclude each other: the last line written wins. `align_individual_cells_boundary` alone switches individual alignment on | `test_alignment.py::test_the_last_alignment_line_wins`, `test_the_boundary_variant_switches_on_individual_alignment` |
| P17 | `align_fl_to_first` aligns every image to the first fluorescence image, also across time points: after a stage drift (bright field and fluorescence moved 5 pixels together), it moves the fluorescence back and `f.tot` changes by more than 5% in 28% of the cells, against none without alignment or with `align_fl_to_bf` | `test_alignment.py::test_align_fl_to_first_undoes_a_stage_drift` |
| P18 | `recombination_fl_per_a_nucleus` and `recombination_is_a_cell_fl_per_a` take two numbers, the channel's flag (a whole number) and the cut; with one number Cell-ID stops with exit code 2 (until 1.5.0 it was read as the flag and the cut was 0, without a warning). A flag no channel has merges nothing. The log echoes both ("… below 5.000000e+02 for fl images with flag=0.") | `test_recombination.py::test_a_cut_applies_only_to_its_channel`, `test_a_cut_needs_its_flag_and_its_number` |
| P19 | The recombination criteria do nothing without `do_recombination` (the log says "Recombination cuts were set but NOT doing the recombination check.", with no line break before "Using parameters:"); `do_recombination` without a criterion merges only cells under 75 pixels (C94) | `test_recombination.py::test_cuts_without_do_recombination_merge_nothing`, `test_do_recombination_alone_merges_nothing` |
| P20 | `append_output <n>` adds `n` to every `cellID`; written without a number Cell-ID stops with exit code 2 (until 1.5.0 it took the last whole number read before it). The log warns "We're going to OVERWRITE output data" although it appends | `test_outputs.py::test_append_output_offsets_the_cell_numbers`, `test_append_output_needs_a_number` |
| P21 | `append_output` appends only `out_all`: `out_bf_fl_mapping` and the `-t` masks are rewritten with the last run | `test_outputs.py::test_append_output_only_appends_out_all` |
| P22 | Any line containing `fret` switches the split-image mode on, whatever its value ("Searching a split FRET image."); the mode is not verified (Q07) | experiment |

## Open questions

| ID | Question | What is known |
| --- | --- | --- |
| Q01 | *Resolved*: which step modifies the bright-field image before `calculate_cut()`? | The flattening of C17 |
| Q02 | Where does the orientation dependence (C33) come from? | Not from B01; the scan-line polygon fill (`y + 0.1`) is a candidate |
| Q03 | What is `align_individual_cells_boundary` meant for? | Lowers the signal of uniformly filled cells (C46); on real images it moves contours even more than `align_individual_cells` (C48) |
| Q04 | *Resolved* (C55): what does `third_image vacuole_label` change? | It places the nucleus on a masked copy of the third image; nothing is excluded from the sums |
| Q05 | Why does a last-bit rounding difference (C81) make a whole cell disappear? Some comparison in the segmentation must sit exactly on a threshold for that cell | Seen on the synthetic grid of circles (seed 3) |
| Q06 | How to segment transmission images with dark cells and a bright halo (C18)? Candidates: inverting the image, or segmenting on fluorescence channels. A fair comparison needs the cells annotated by hand, independently of any channel used to segment | experiment of C18; the original images are kept by the lab for when this is studied |
| Q07 | How must a FRET split image look for `fret bf_bottom_and_top` (and the top/bottom-only modes)? A first synthetic split image (two halves with the same cells and a dark band between them, as described by Bush et al. 2012) gave no cells in `bf_bottom_and_top` mode, and NaN thresholds and a crash in the other two. A second one (two 224-pixel halves, a 40-pixel band of low fluorescence) gives cells in `bf_bottom_and_top` mode (C101), also over time since B31 was fixed; `bf_top_only` still gives NaN thresholds and no cells on it. No real split image has been checked | experiment; the functions of module `fret` are now documented; `test_fret.py` |
| Q08 | Must a flat image (`-F`) have an acquisition time? Flats may be processed (for example to even out the background) and lose their metadata, while their names still say the channel, the position and sometimes the time (`Channel_PositionDDD_TimeDD.tif`): should a flat without time be used without that criterion, or its time taken from the name? | When pairing by time (the default `bf_fl_mapping`), Cell-ID reads the time of every image: without it, bright-field, fluorescence and third images get time 0 and a line in the log, but a flat image stops the run with exit code 5 (C06). The time of a flat is used only to choose, among the flats whose name starts with the same three letters as the fluorescence image, the closest one in time. With `bf_fl_mapping list` (what rcell2 uses) no time is read. `tests/test_time_mapping.py`, `test_flat_without_time_stops_when_pairing_by_time` |
| Q09 | With a split FRET image and no `fret nuclear_top` or `nuclear_bottom`, the side of the nuclear image should depend on whether there is a third image (the code and its comments say so, but the comments contradict the code). It is decided before the type of the third image is settled, in the same function, so it is always the top. Which side was meant? | Read in the code (`settle_configuration()`); `test_configuration.py::test_nucleus_side_defaults_to_the_top_even_with_a_third_image` pins down today's behaviour |
| Q10 | A second run in the same folder overwrites the outputs it writes (`out_all`, `out_bf_fl_mapping`, the masks, every `.out.tif` and `COMBINE_` image), or appends to `out_all` with `append_output`, but leaves the ones it does not write: with `do_recombination` off, the old `COMBINE_` images stay; with fewer images, their old `.out.tif`. Should Cell-ID warn when the outputs of `-o` already exist (or refuse without an explicit option), so that a rerun leaves a trace? | Read in the code (how each output is opened); a rerun is common after preprocessing the bright fields; deleting files Cell-ID cannot be sure it wrote is risky. A change of behaviour: to decide with 2.0.0 |

## Proposed improvements

Ordered from least to most impact on existing results. Any change that alters results needs
a new reference version, agreed with rcell2.

| ID | Proposal | Fixes | Changes results? |
| --- | --- | --- | --- |
| M01 | Correct the neighbour count | B01 | Yes, most contours slightly |
| M02 | Report unknown parameter names and a missing parameters file (done in 1.5.1) | B04, B05 | No |
| M03 | Give a new channel the next unused flag | B02 | Only where B02 occurs |
| M04 | Return the background value when it is uniform | B03 | Only on uniform backgrounds |
| M05 | Bounds checks for image lists and file names (done in 1.5.1: exit code 8; dynamic arrays were not needed) | B06, B07, B15 | No |
| M06 | Accept an image or a list in `-D`/`-F` (the help was fixed in 1.5.1, M05) | B06 | No |
| M07 | Turn the hard-coded constants into parameters, defaulting to the current values | C12 | No |
| M08 | Square in double, or use a more robust variance algorithm, in `calculate_cut()` | B08 | Possibly, slightly |
| M09 | Initialise the variables flagged by the compiler | B09 | Should not |
| M10 | Choose channels and flat images from explicit lists instead of file-name prefixes | C02, C03 | No |
| M11 | Read the TIFF DateTime month as 1–12 | B10 | Only time-mapped runs across a month end |
| M12 | Parse other DateTime formats (at least MetaSeries), or stop with a clear message | B11 | Only time-mapped runs with those images |
| M13 | Write the last interior pixel in the `-t` mask file | B12 | Only the mask file |
| M14 | Fix the help of `-l` (done in 1.5.1; `-D`/`-F` too, B06) | B13 | No |
| M15 | Do not repeat the header when appending | B14 | Only appended files |
| M16 | Remove the code no function calls: 20 functions and a declaration, about 1,780 lines (`maximum_contiguous_pixels`, `get_gauss_2d_parameters`, `gauss_fit`, `gauss_gradients`, `search_data_for_number`, `oif_load`, `area_of_cell`, `calculate_volume_cone_old`, `mark_distance_from_boundary`, `neighbor_interpolation`, `get_median`, `get_median_deviations`, `sort_list_by_fl`, `get_data_from_text_file`, `all_free`, `debug_test`, `check_mem`, and the never-called contour clean-ups of C23); the module `legacy` of the C reference lists them. Also `circumference_of_cell` (in `geometry.c`): only functions of `legacy` call it, and its three other calls are inside commented-out code (found in 1.6.0 by the linker, `-ffunction-sections -Wl,--gc-sections -Wl,--print-gc-sections`, which lists the 20 functions not reachable from `main()`). With them go the global variables `c` and `fl` (`core/state.c`), which only `legacy` still uses. Planned for 2.0.0, as the deprecation policy of CONTRIBUTING.md says | — | No |
| M17 | Report a vacuole only when it is significantly darker than the rest of the cell (and handle noise-free images) | C58 | Yes, vacuole columns |
| M18 | Use non-zero exit codes on every error path (done in 1.5.1: 9 for internal errors) | B16 | No |
| M19 | Add the bud's vacuole area when recombining | B17 | Only recombined cells |
| M20 | Recompute the contour, perimeter, position and shape of merged cells, and drop (or flag explicitly) the merged buds | C91, C92 | Yes, recombined cells |
| M21 | Square in double and check the variance is positive before taking its root (the check of non-finite thresholds is done in 1.5.1: the image is skipped with a warning, as agreed instead of stopping) | B08, B18 | Possibly, slightly |
| M22 | Let the size limits be given in micrometres and convert them with the pixel size | P08 | No |
| M23 | Accept cell masks made by another program (for example Cellpose) and measure and track them with Cell-ID | C18, Q06 | No (new option) |
| M24 | Expose the inversion that `get_data_from_tif_file()` already implements (each value becomes max - value) as a parameter, for transmission images with dark cells (C18, Q06) | C18 | No (new option) |
| M25 | Check that the third-image list has one line per fluorescence image, like the bright-field list, and say so when it does not (done in 1.5.1: exit code 3) | B19 | No |
| M26 | Size the stack of the region search for the worst case (done in 1.5.1) | B20 | Should not |
| M27 | Read `parameters.txt` strictly: report unknown names, unreadable values, unknown words and non-decimal integers, and stop (done in 1.5.1) | B04, B21, B22, B23 | No, for valid files |
| M28 | Apply `force_nucleus_in_center` also with a third image, or report that it is ignored; remove `third_image vacuole_label` or finish it (its exclusion code is disabled) | B24, C55 | Only with those options |
| M29 | Track cells with their bright-field contours when `align_individual_cells` is on (reset the offsets before `update_list_of_found_cells()`), report the per-cell shifts, and fix the log message of `align_fl_to_bf` | B25, C48, P15 | Only with those options |
| M30 | Combine the recombination criteria independently of their order; warn when a cut has a single number or names a flag no channel has | B26, P18 | Only with those options |
| M31 | Exit with a non-zero status on an invalid `append_output` (done in 1.5.1, exit code 2); write individual cell images next to the output, with the image's file name only | B27, B28 | Only with those options |
| M32 | Check `TIFFOpen()` in `output_data_to_tif_file()` and write `COMBINE_` images next to the bright-field image (done in 1.5.1) | B29 | Only the annotated images |
