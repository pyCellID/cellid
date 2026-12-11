# Checklist before running Cell-ID

Each point avoids a pitfall found by the test suite.

- Use `bf_fl_mapping list`: pairing by acquisition time misreads the dates of most images
  (B10, B11).
- Write all eight basic parameters in `parameters.txt`, as `name value`, and check the
  "Using parameters:" block of the log: a parameter you leave out takes Cell-ID's own value
  (P10). Cell-ID stops with the line of any misspelt name, unreadable value or unknown word
  (exit code 2, P11). See [Parameters](parameters.md).
- Give fluorescence images distinct three-letter prefixes per channel (C02), and flat
  images the prefix of their channel (C03).
- Pass dark and flat images as **lists** (`-D dark.txt`), never an image (B06).
- Avoid spaces in paths (C05). Cell-ID accepts at most 1000 images per list and paths
  of up to 499 characters, and stops with exit code 8 beyond that (B07, B15).
- To measure the nucleus with a nuclear marker, give a third-image list (`-g`) with one
  line per fluorescence image and `third_image nuclear_label`; do not combine it with
  `force_nucleus_in_center`, which is then ignored (B24).
- Align only if the contours drawn on a fluorescence `.out.tif` miss the cells, and then use
  `align_fl_to_bf`. Avoid `align_fl_to_first` in time courses (P17) and
  `align_individual_cells`, which moves cells that did not move and breaks tracking (B25,
  C48). See [Parameters](parameters.md#alignment).
- Ask for `-l` if you need encoded masks: it is off by default.
- Treat any exit code other than 0 as an error (C06).
- If you recombine buds, write each cut as flag, then cut (`recombination_fl_per_a_nucleus 0
  500`), write `recombination_all_new_cells` before it (B26), and check the
  echo in the log (P18). See [Parameters](parameters.md#recombination-of-buds).
- Avoid `paw_output` (no table for R or Python) and prefer one output folder per position to
  `append_output`; if you use it, write the offset, 0 or more (P20). See
  [Parameters](parameters.md#outputs-and-others).
- After the run, drop recombined buds (`xpos < 0`) and check `out_bf_fl_mapping`.
- Look for artifacts among the cells: a bright region of cell size in the bright field
  (debris, agar, an aggregate) is found as a round cell, without the dark ring of a real
  one (C100). Filter such objects by their fluorescence or check them on the `.out.tif`.
