# Checklist before running Cell-ID

Each point avoids a pitfall found by the test suite.

- Use `bf_fl_mapping list`: pairing by acquisition time misreads the dates of most images
  (B10, B11).
- Write all eight basic parameters in `parameters.txt`, as `name value`, with whole numbers
  as plain decimals, and check the "Using parameters:" block of the log: misspelt names,
  unreadable values and unknown words are ignored silently (B04, B21-B23), and a missing
  file means all of Cell-ID's own values (B05, P10). See [Parameters](parameters.md).
- Give fluorescence images distinct three-letter prefixes per channel (C02), and flat
  images the prefix of their channel (C03).
- Pass dark and flat images as **lists** (`-D dark.txt`), never an image (B06).
- Avoid spaces in paths (C05), paths over 500 characters (B15) and lists over 1000
  images (B07).
- To measure the nucleus with a nuclear marker, give a third-image list (`-g`) with one
  line per fluorescence image (B19) and `third_image nuclear_label`; do not combine it with
  `force_nucleus_in_center`, which is then ignored (B24).
- Align only if the contours drawn on a fluorescence `.out.tif` miss the cells, and then use
  `align_fl_to_bf`. Avoid `align_fl_to_first` in time courses (P17) and
  `align_individual_cells`, which moves cells that did not move and breaks tracking (B25,
  C48). See [Parameters](parameters.md#alignment).
- Ask for `-l` explicitly if you need encoded masks (B13).
- Treat any exit code other than 0 as an error (C06).
- If you recombine buds, run Cell-ID in the folder of the images with bare file names in
  the lists, or it crashes (B29); write both numbers of each cut (`recombination_fl_per_a_nucleus 0
  500`: flag, then cut), write `recombination_all_new_cells` before it (B26), and check the
  echo in the log (P18). See [Parameters](parameters.md#recombination-of-buds).
- Avoid `paw_output` (no table for R or Python) and prefer one output folder per position to
  `append_output`; if you use it, write the offset (B27, P20). See
  [Parameters](parameters.md#outputs-and-others).
- After the run, drop recombined buds (`xpos < 0`) and check `out_bf_fl_mapping`.
