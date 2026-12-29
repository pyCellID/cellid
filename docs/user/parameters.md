# Parameters

Cell-ID reads its settings from `parameters.txt`. It accepts 31 parameters; a typical run
uses eight, the **basic parameters**. The others control the nucleus or switch on optional
features (alignment, recombination, extra outputs), and are off unless written. This page
describes all of them: the basic parameters, [the nucleus](#the-nucleus),
[alignment](#alignment), [recombination of buds](#recombination-of-buds) and
[outputs and others](#outputs-and-others).

Every statement here comes from reading the code and checking it with the test suite; the
codes in brackets (P03, B04…) point to the [behaviour catalogue](../developer/behavior.md),
where the evidence is.

## At a glance

| Parameter | What it controls | Value in the tutorial | Cell-ID's value if missing |
| --- | --- | --- | --- |
| [`background_reject_factor`](#background-reject-factor) | How much contrast makes a pixel cell or border | 0.75 | **3.0** |
| [`min_pixels_per_cell`](#min-pixels-per-cell-and-max-pixels-per-cell) | Smallest cell kept, in pixels | 75 | 75 |
| [`max_pixels_per_cell`](#min-pixels-per-cell-and-max-pixels-per-cell) | Largest cell kept, in pixels | 2000 | **1500** |
| [`max_dist_over_waist`](#max-dist-over-waist-and-max-split-over-minor) | How pinched a region must be to split it | 8 | **6** |
| [`max_split_over_minor`](#max-dist-over-waist-and-max-split-over-minor) | How short the cut must be to split it | 0.5 | 0.5 |
| [`tracking_comparison`](#tracking-comparison) | How far a cell may move and keep its number | 0.2 | 0.2 |
| [`image_type`](#image-type) | What kind of image is segmented | `brightfield` | bright field |
| [`bf_fl_mapping`](#bf-fl-mapping) | How images are paired | `list` | by acquisition time |

The tutorial values are those of rcell2. **Write all eight**: three of Cell-ID's own values
differ, and its `background_reject_factor` of 3.0 finds almost no cells (P10).

## How `parameters.txt` is read

One parameter per line: its name, a space, its value. Switches are just the name.

```text
background_reject_factor 0.75
max_pixels_per_cell 2000
image_type brightfield
bf_fl_mapping list
```

Cell-ID reads the file strictly (P11, since version 1.5.1):

- **Each line is a name and its values.** Names are compared whole, so a misspelt name is
  an error. Switches are the name alone; the others take one value, or two for the
  recombination cuts.
- **A note can follow the values after `#`**: `background_reject_factor 0.75 # lower for
  dim cells`. Blank lines and lines starting with `#` are skipped.
- **Whole numbers are decimal**: `075` is 75, and `8e3` or `2000.7` are errors.
- **Words are one of the listed values**, written whole: `bf_fl_mapping lista` or
  `image_type bright` are errors.
- **If a parameter is repeated, the last line wins.**

Anything else stops Cell-ID before it reads any image. It lists every error with its line,
for example *"Error in parameters.txt, line 3: unknown parameter background_reject_facor."*,
and ends with exit code 2. A parameters file that cannot be opened ends with exit code 7.
Until version 1.5.0 these mistakes were ignored without a message (B04, B05, B21–B23).

**Check what Cell-ID read.** Its log lists the values it will use:

```text
Using parameters:
    max_dist_over_minor_axis=5.000000e-01
    max_dist_over_waist=8.000000e+00
    background_reject_factor=7.500000e-01
    max_pixels_per_cell=2000
    min_pixels_per_cell=75
    I_over_U_for_match (tracking_comparison parameter)=2.000000e-01
```

and, above them, the image type: *"Searching brightfield image for cells."* If a value is not
what you wrote, look for one of the pitfalls above.

## `background_reject_factor`

**What it does.** Cell-ID finds cells by contrast in the bright field: a pixel brighter than
the image mean by more than `background_reject_factor` standard deviations is cell
interior, one darker by more than that is cell border, and the rest is background. Lower
values accept fainter contrast; higher values keep only the most contrasted cells. The
mean and the standard deviation are computed after the illumination is flattened (C17).

**When to change it.** Lower it if dim or poorly focused cells are missed; raise it if
background patches or irregular blobs appear as cells.

![The same field with three values of background_reject_factor](images/param-background-reject-factor.png)

**What to expect** (P03), on the first time point of the example images:

| Value | 0.1 | 0.25 | 0.5 | **0.75** | 1.0 | 1.5 | 2.0 | 3.0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Objects found | 114 | 118 | 108 | **97** | 96 | 83 | 58 | 4 |

At 0.5 some neighbouring cells merge into irregular blobs; at 2.0 a third of the cells are
lost. Synthetic images, whose contrast is ideal, hardly react to it: tune it on your own
images.

**How to write it.** A decimal number, usually between 0.5 and 1.5.

**Combinations.** Not used by `image_type metamorph_deconvolution`, which searches its own
threshold.

**Evidence.** `test_parameters.py::test_background_reject_factor_on_real_images`,
`test_parameter_file.py`.

## `min_pixels_per_cell` and `max_pixels_per_cell`

**What they do.** After the contours are drawn, cells whose number of pixels inside the
contour (`num.pix`, the same as `a.tot`) is outside these limits are dropped (P07, C38).

**When to change them.** Whenever the magnification or the camera changes: the limits are
in pixels, not micrometres (P08).

![Cells dropped by max_pixels_per_cell 400, and the areas of all cells](images/param-size-limits.png)

**What to expect.** On the example images (yeast, 60× oil objective, camera binning 1×1)
cells measure 100–900 pixels, median 355. With `max_pixels_per_cell 400`, 34 of 97 cells
are dropped. At 63× on a confocal, yeast cells covered 2000–4000 pixels: with the usual
`max_pixels_per_cell 2000`, **every real cell was dropped without a warning**, and only
fragments were left (P08). After changing the objective, compare the median `a.tot` with
the expected area of a cell.

**How to write them.** Whole numbers, as plain decimals (`2000`, not `2e3`); anything else
is an error (B21).

**Combinations.** Regions under 75 pixels are dropped earlier, whatever
`min_pixels_per_cell` says: lowering it below 75 has no effect (C12).

**Evidence.** `test_parameters.py::test_size_limits_apply_to_num_pix`,
`test_default_size_limit_drops_cells_imaged_at_high_magnification`,
`test_geometry.py::test_regions_under_75_pixels_are_never_found`.

## `max_dist_over_waist` and `max_split_over_minor`

**What they do.** They decide whether a region that looks like two cells joined by a neck
is split in two. Both conditions must hold (P04):

- **`max_dist_over_waist`**: the way around the contour between the two sides of the neck,
  divided by the straight distance across it, must be larger than this value: the neck must
  be pronounced.
- **`max_split_over_minor`**: the cut must be shorter than this value times the minor axis
  of each half: the neck must be narrow compared with the cells.

**When to change them.** Only if touching cells are being counted as one. In bright field,
cells are usually kept apart by the dark ring between them, before any splitting.

![Two fused cells with the usual and with permissive split parameters](images/param-split.png)

**What to expect.** Two round cells of 22 pixels fused with a neck of 9 pixels: with the
usual 8 and 0.5 they stay as one cell; with 4 and 1.0 they are split. The neck ratio there
is 5.3 and the cut is 0.52 times the minor axis, so changing only one of the two values is
not enough.

**How to write them.** Decimal numbers.

**Combinations.** `max_dist_over_waist_t0` and `max_split_over_minor_t0` replace them for
the first bright field only, for example when the first image has more clumps. On the
example image (97 cells), `max_dist_over_waist_t0 100` or `max_split_over_minor_t0 0.1`
leave 87 cells at the first time point and `max_dist_over_waist_t0 3` gives 100; the same
image at the second time point gives 97 (C99). When fewer cells are split at the first
time point, the pieces split later get new numbers: 10% of the cells at the second time
point, in this example.

**Evidence.** `test_parameters.py::test_fused_doublets_*`,
`test_geometry.py::test_touching_cells_are_split`,
`test_parameter_file.py::test_first_time_point_variants_apply_to_the_first_image_only`.

## `tracking_comparison`

**What it does.** When a new time point is processed, Cell-ID first finds the offset that
best overlaps the whole image with the previous one, which compensates any drift of the
field (P01). Then each new cell takes the number of the previous cell it overlaps most, if
the overlap (intersection over union of their areas) is at least `tracking_comparison`;
otherwise it becomes a new cell (P02).

**When to change it.** Raise it if different cells are given the same number; lower it if
cells that moved get a new number.

![Overlap of a cell with its previous contour against how far it moved](images/param-tracking.png)

**What to expect.** For cells 25 pixels wide, moving on their own (not with the field):

| `tracking_comparison` | A cell keeps its number if it moves up to |
| --- | --- |
| 0.1 | 16 pixels |
| 0.2 | 12 pixels |
| 0.5 | 6 pixels |

The distance scales with the size of the cells. A drift of the whole field does not count:
30 pixels kept every number.

**How to write it.** A decimal number between 0 and 1.

**Evidence.** `test_parameters.py::test_drift_of_the_whole_field_is_compensated`,
`test_tracking_comparison_is_the_minimum_overlap`.

## `image_type`

**What it does.** Tells Cell-ID what kind of image it segments (the images of the `-b`
list):

| Value | Type |
| --- | --- |
| `brightfield` | Bright field (also when `image_type` is missing) |
| `confocal_transmission` | Confocal transmission: bright field without flattening the illumination |
| `metamorph_deconvolution` | Deconvolved image, bright cells on a dark background: the threshold is searched automatically, from the very small regions (noise) that appear as it rises; an image with none gives no cells, with a warning (B47). Until version 1.5.0, a memory error could make Cell-ID abort or corrupt its results (B20) |
| `hexagonal_grid` | Objects on a hexagonal grid (not for cells); the image must be square, with a side that is a power of 2 (B44) |

Any other value is an error (B23). The log says *"Searching … image for cells"* with the
type in use.

![An illumination gradient segmented as bright field and as confocal transmission](images/param-image-type.png)

**What to expect.** With a strong illumination gradient, bright field (which subtracts the
gradient first) finds the 25 synthetic cells; confocal transmission finds 22 of them plus
false objects on the dark side (C19). On a real confocal transmission image, where cells are
darker than the background, Cell-ID found only part of them (C18). Details on each type:
[Image types](image-types.md).

**Evidence.** `test_image_types.py`, `test_parameter_file.py`.

## `bf_fl_mapping`

**What it does.** Decides which bright-field image goes with each fluorescence image.

- **`list`**: line *n* of the bright-field list goes with line *n* of the fluorescence list.
  Both lists must have the same number of lines (otherwise Cell-ID stops with exit code 3).
  The `time` column of `out_all` is then 0.
- **`time`** (what Cell-ID does if the parameter is missing): fluorescence images are sorted by
  acquisition time and each one is paired with the closest bright field.

**Which to use.** **`list`**. Pairing by time reads the acquisition date from the image
files, and fails silently with most images: the month is read one too high (B10), and
other date formats, such as MetaSeries', are read as garbage (B11) (C01).

**How to write it.** `list` or `time`; any other value is an error (P12).

**Evidence.** `test_time_mapping.py`, `test_parameter_file.py`,
`test_inputs.py::test_lists_of_different_length_are_rejected`.

## The nucleus

Cell-ID places a nucleus in every cell and measures the fluorescence in discs around it.
Four kinds of parameters control it; the step by step, with a nuclear marker, is in
[Measuring the nucleus](nucleus.md).

| Parameter | What it controls | Default |
| --- | --- | --- |
| [`nucleus_radius_1`](#nucleus-radius-1-to-nucleus-radius-6) | Disc used to **search** the nucleus, and first measured disc | 2 |
| [`nucleus_radius_2` … `_6`](#nucleus-radius-1-to-nucleus-radius-6) | Other measured discs | 3, 4, 5, 6, 7 |
| [`force_nucleus_in_center`](#force-nucleus-in-center) | Skip the search: use the centre of the cell | off |
| [`third_image`](#third-image) | Search the nucleus in a separate image (a nuclear marker) | none |

### `nucleus_radius_1` to `nucleus_radius_6`

**What they do.** Six radii, in pixels. In each cell, the nucleus is placed where the disc of
**`nucleus_radius_1`** gathers the most fluorescence (P13). Around that position, each radius
gives a disc measured as `f.nucl1` … `f.nucl6` (fluorescence) and `a.nucl1` … `a.nucl6`
(area); only the part inside the cell is counted. The columns `f.nucl` and `a.nucl` repeat
the **third** disc (P05).

![The six discs around the nucleus of one cell](images/param-nucleus-discs.png)

**When to change them.** When the nucleus is much larger or smaller than about 4 pixels of
radius, for example at another magnification: set the discs to cover the nucleus and a
margin around it, and `nucleus_radius_1` to about the radius of the nucleus.

**What to expect.** On the example with a histone marker (cells of about 350 pixels), the
distance between the nucleus found on the histone and the histone's own centre depends on
the search radius (P13):

| `nucleus_radius_1` | 1 | **2** | 3 | 4 | 5 |
| --- | --- | --- | --- | --- | --- |
| Median distance (pixels) | 0.99 | **0.71** | 0.53 | 0.64 | 1.42 |
| Cells within 3 pixels | 91% | **91%** | 91% | 88% | 72% |

A search disc much larger than the nucleus places it worse. Changing the other radii never
moves the nucleus.

**How to write them.** Whole numbers, as plain decimals; anything else is an error (B21).
A radius of **0** means the
whole cell: that disc then measures `f.tot` and `a.tot`. Cell-ID reports the radii it uses
in its log: *"Using nucleus radii 2 3 4 5 6 7 px."*

**Evidence.** `test_nucleus_real.py::test_the_nucleus_is_searched_with_the_first_radius`,
`test_f_nucl_is_the_disc_of_the_third_radius`, `test_a_radius_of_zero_is_the_whole_cell`,
`test_parameters.py::test_nucleus_radii_are_configurable`.

### `force_nucleus_in_center`

**What it does.** A switch: instead of searching, the nucleus is placed at the centre of the
cell (`xpos`, `ypos`), and the discs are measured around it (P06).

**When to use it.** Only when no channel marks the nucleus and you still want a fixed
central region measured. When a channel or a marker does show the nucleus, searching is
better: in the example, the centre misses the nucleus of many cells (middle panel below).

**Combinations.** **It is ignored, without a message, when there is a third image** (B24):
the nucleus is then searched in the third image.

**Evidence.** `test_parameters.py::test_nucleus_can_be_forced_to_the_cell_centre`,
`test_nucleus_real.py::test_force_nucleus_in_center_applies_with_a_third_image`.

### `third_image`

**What it does.** With a third list of images (`-g`, one line per fluorescence image), the
nucleus is searched in those images instead of in each fluorescence image, and every
channel is measured at that same position. `f.nucl.tag1` … `f.nucl.tag6` then measure the
discs on the third image (C54, C56).

![Three ways of placing the nucleus, on Ste12-YFP](images/param-nucleus-placement.png)

**How to write it.**

- **`nuclear_label`**: the third image marks the nucleus (a histone, a nuclear pore protein).
  This is the useful mode.
- **`vacuole_label`**: an experimental mode. The third image is masked where the
  fluorescence is high and used to place the nucleus; the vacuole is **not** left out of the
  measurements, because that code is disabled (C55). Not recommended.
- Any other value is an error (P14).

**Combinations.** The `-g` list must have one line per fluorescence image, counting the
bright fields measured as fluorescence; otherwise Cell-ID stops with exit code 3 (B19).
With a third image, `force_nucleus_in_center` stops working (B24).

**Evidence.** `test_nucleus_real.py` (third image tests),
`test_internal_structure.py::test_third_image_locates_the_nucleus`.

## Alignment

Cell-ID finds the cells in the bright field and measures them in each fluorescence image.
If a fluorescence image is shifted with respect to the bright field, the contours fall
partly beside the cells and the measurements mix cell and background. The alignment
switches move the fluorescence to compensate. They never change the contours or the shape
columns, only where the fluorescence is read (C45). All four are off unless written.

| Parameter | What it does | Advice |
| --- | --- | --- |
| [`align_fl_to_bf`](#align-fl-to-bf) | Shifts each fluorescence image to match the bright field of its time point | Use it when a channel is shifted |
| [`align_fl_to_first`](#align-fl-to-first) | Shifts each fluorescence image to match the first fluorescence image | Rarely; prefer `align_fl_to_bf` |
| [`align_individual_cells`](#align-individual-cells-and-align-individual-cells-boundary) | Moves each cell's contour on its own | Not recommended |
| [`align_individual_cells_boundary`](#align-individual-cells-and-align-individual-cells-boundary) | The same, matching the contour | Not recommended |

**Do you need it?** Look at the `.out.tif` of a fluorescence image: Cell-ID draws there the
contours it measured. If they sit on the cells, no alignment is needed. In the example time
course, the whole-image shifts found are of 0 to 2 pixels.

### `align_fl_to_bf`

**What it does.** For each fluorescence image, Cell-ID searches the shift, in whole pixels,
that best matches the bright field of the same time point, and moves the image by it. The
log reports every shift found: *"Offset for new fluorescence image=(1,-1)"*. Every
fluorescence image is aligned, although the log announces *"Will align first FL files to
brightfield"* (P15).

**How it searches.** From no shift, it moves one pixel at a time while the match improves,
ignoring a 50-pixel border. A large shift can end at a wrong offset: in the tests, 20
pixels with cells 56 pixels apart (C43). The strip at the edge left without data keeps its original
pixels.

**What to expect.** On the example images, shifted on purpose (C47):

| Shift applied | (3, −2) | (6, 4) | (−8, 0) | (12, 0) |
| --- | --- | --- | --- | --- |
| Found on YFP | (3, −2) | (6, 4) | (−8, 0) | (12, 0) |
| Found on CFP | (4, −3) | (7, 3) | (−7, −1) | (13, −1) |

CFP always ends one pixel further in x and one pixel back in y: it finds (1, −1) also
without any shift. That may be a real offset of that channel or a bias of comparing with the
bright field; these images cannot tell.

**Combinations.** It excludes `align_fl_to_first`: if both are written, the last line wins
(P16).

**Evidence.** `test_alignment.py::test_fluorescence_is_realigned_to_the_bright_field`,
`test_every_fluorescence_image_is_aligned_to_its_bright_field`,
`test_real_images_are_realigned`, `test_the_last_alignment_line_wins`.

### `align_fl_to_first`

**What it does.** The first fluorescence image of the run is the reference: every later
image, of any channel and any time point, is shifted to match it. The first image is not
moved, so the log reports one shift fewer than there are images.

**Why it is rarely right.** The cells are found again in every bright field. If the stage
drifted between time points, the bright field and the fluorescence moved together and the
cells are found where they are; `align_fl_to_first` then moves the fluorescence back to
where the first image was, away from the cells (P17). In the test, a 5-pixel drift changes
`f.tot` by more than 5% in 28% of the cells; without alignment, or with `align_fl_to_bf`,
no cell changes that much. It also compares different channels with each other (CFP with
the first YFP image).

**When to use it.** Only if the bright field stays still and the fluorescence images move,
and the channels look alike. Otherwise use `align_fl_to_bf`.

**Evidence.** `test_alignment.py::test_later_images_are_aligned_to_the_first`,
`test_align_fl_to_first_undoes_a_stage_drift`, `test_real_images_are_realigned`.

### `align_individual_cells` and `align_individual_cells_boundary`

**What they do.** Meant for cells that moved between the bright-field and the fluorescence
image. Each cell's contour is moved on its own, up to 10 pixels in x and in y, to where it
gathers the most fluorescence. The `_boundary` variant judges by the fluorescence along the
contour instead of inside it; writing it alone is enough (P16). No column reports the
shifts: the contours drawn on the fluorescence `.out.tif` are the moved ones, while
`out_all` keeps the position and shape found in the bright field.

![Contours moved by align_individual_cells on an image where nothing moved](images/param-alignment-individual.png)

**What to expect.** When cells did move, by up to 2 pixels, each is followed exactly
(C44). When nothing moved, contours move anyway (C48), as in the figure:

- On YFP, where a few cells are much brighter than the rest, 44% of the contours move by
  5 pixels or more, 27% to the 10-pixel limit: dim cells are pulled towards bright
  neighbours. `f.tot` rises by more than 10% in one cell in nine, by up to 86%.
- On CFP, more even between cells, `f.tot` changes by less than 10%.
- The `_boundary` variant changes `f.tot` by more than 10% in a quarter of the YFP cells
  and 44% of the CFP cells, and measures about 12% less on uniformly filled cells (C46).

**Cell numbers.** **Cells lose their number in time courses** (B25): tracking compares the
moved contours. With the same images at two time points, 13% of the cells get a new number
(8% with `_boundary`); without alignment, none does.

**Advice.** Do not use them. If cells really move between the two images, check the
contours on the fluorescence `.out.tif`, and do not rely on the cell numbers.

**Evidence.** `test_alignment.py::test_each_cell_is_realigned_individually`,
`test_individual_alignment_moves_cells_that_did_not_move`,
`test_individual_alignment_keeps_cell_numbers` (B25),
`test_the_boundary_variant_switches_on_individual_alignment`.

## Recombination of buds

A bud is often segmented as a cell of its own. Recombination merges it back into its
mother: a cell judged **without a nucleus** is added to a touching cell **with** one. It is
off unless `do_recombination` is written, and it needs at least one criterion.

| Parameter | What it does |
| --- | --- |
| [`do_recombination`](#do-recombination) | Switches recombination on |
| [`recombination_fl_per_a_nucleus`](#recombination-fl-per-a-nucleus) | Decides which cells have a nucleus, from a nuclear channel |
| [`recombination_is_a_cell_fl_per_a`](#recombination-is-a-cell-fl-per-a) | Leaves dim objects out of the recombination |
| [`recombination_all_new_cells`](#recombination-all-new-cells) | Treats every cell that appears after the first time point as a bud |

![Cells merged by recombination on the nucleus example](images/param-recombination.png)

**What a merge does.** The bud's areas, fluorescence sums, annuli and volumes are added to
the mother; the mother keeps its position and shape, and its `perim` becomes the sum of both
perimeters (C90, C92). The bud **keeps its row** in `out_all`, with its own measurements,
and its `xpos` and `ypos` become `-999 - (mother's cellID)`: **drop the rows with
`xpos < 0`**, or the bud is counted twice (C91). Cell-ID also writes the merged contours
next to the bright-field image: `images/COMBINE_BF.tif.out.tif` for `images/BF.tif`. Until
version 1.5.0 it wrote them in the current folder, and crashed when the lists named images
with a folder (B29).

**Which cells are merged.** A cell without a nucleus is merged into the cell with a nucleus
that overlaps it most, and only if their contours are within about 2 pixels; otherwise it
stays as it is, and the log says *"Cells too far apart to combine"* or *"Tried 10x to match
… giving up"* (C97). The log lists every decision under *"RECOMBINATION INFO"* (0: left
out, 1: no nucleus, 2: nucleus) and every merge as *"Looking to combine 11 with 52"*.

**In a time course.** Only cells that appear at the current time point are considered; a
cell already followed from an earlier time point is never merged. A merged bud leaves the
tracking, so it is found and merged again at every time point, each time with a new
`cellID`; the mothers keep theirs (C96).

### `do_recombination`

**What it does.** A switch. Without it, the other three parameters do nothing; the log then
says *"Recombination cuts were set but NOT doing the recombination check."* With it and no
criterion, every cell counts as having a nucleus and nothing is merged, except cells under
75 pixels, which always count as buds (P19, C94); with the usual `min_pixels_per_cell` of
75 there are none.

**Evidence.** `test_recombination.py::test_cuts_without_do_recombination_merge_nothing`,
`test_do_recombination_alone_merges_nothing`.

### `recombination_fl_per_a_nucleus`

**What it does.** `recombination_fl_per_a_nucleus <flag> <cut>`: in the channel with that
`flag`, a cell has a nucleus if `f.nucl / a.nucl - f.bg` reaches the cut. That is the mean
fluorescence in the disc of `nucleus_radius_3` around the nucleus, above the background
(P05, C90). Several lines can be written, for different channels; failing any of them means
no nucleus.

**How to write it.** Two numbers: the flag (the `flag` column of `out_all`, also in
`out_bf_fl_mapping`) and the cut, in the units of the image. With one number only, Cell-ID
stops with an error; a flag that no channel has merges nothing, without a warning (P18). Check the log: *"Will try to recombine cells with nucleus fluorescence
intensity below 5.000000e+02 for fl images with flag=0."*

**Choosing the cut.** Compute `f.nucl / a.nucl - f.bg` for that channel on a run without
recombination, and look at its distribution and at the cells on each side of the cut. On
the nucleus example (67 cells, histone marker as flag 0), the values go from 65 to 5200
with no clear gap: some whole cells have their nucleus out of focus (C98).

| Cut | 300 | 500 | 900 | 1500 |
| --- | --- | --- | --- | --- |
| Cells without nucleus | 11 | 20 | 32 | 40 |
| Cells merged | 7 | 11 | 12 | 10 |
| of them, 300 pixels or more | 2 | 3 | 3 | 2 |

The median cell has 355 pixels, so the merges of 300 pixels or more are whole cells rather
than buds (in the figure, some red cells are buds, others are cells beside a mother). Above
a point, raising the cut merges fewer cells, because the mothers fall below it too. The
criterion subtracts `f.bg`, so it is affected by B03 on noise-free images and by B30 (C95).

**Evidence.** `test_recombination.py::test_buds_without_nucleus_are_merged_into_their_mothers`,
`test_a_cut_applies_only_to_its_channel`, `test_a_single_number_is_read_as_the_flag`,
`test_only_touching_cells_are_merged`, `test_recombination_on_the_nucleus_example`.

### `recombination_is_a_cell_fl_per_a`

**What it does.** `recombination_is_a_cell_fl_per_a <flag> <cut>`: a cell whose
`f.tot / a.tot - f.bg` in that channel is below the cut is left out of the recombination:
it is neither merged nor receives a bud. Useful to keep dim debris from being merged. Same
format and pitfalls as above, `f.bg` included (C95). In the tests, buds at about 860 are
merged with a cut of 800 and not with 900 (P09).

**Evidence.** `test_recombination.py::test_dim_cells_are_left_out_of_recombination`.

### `recombination_all_new_cells`

**What it does.** A switch: every cell that appears after the first time point counts as a
bud, and every cell of the first time point as having a nucleus (C93). It applies to the
channel of flag 0.

**Combinations.** **Write it before `recombination_fl_per_a_nucleus`** (B26): written after
it, it marks every cell of the first time point as having a nucleus, and the nucleus
criterion no longer merges anything there. When the nucleus criterion uses another channel,
the order of the channels can have the same effect; check the decisions under
*"RECOMBINATION INFO"* in the log.

**Evidence.** `test_recombination.py::test_cells_that_appear_later_are_merged`,
`test_the_order_of_the_recombination_lines_does_not_matter` (B26),
`test_merged_buds_get_a_new_number_at_every_time_point`.

## Outputs and others

These five parameters change what Cell-ID writes, or add a channel. All are off unless
written.

| Parameter | What it does | Advice |
| --- | --- | --- |
| [`append_output`](#append-output) | Adds the rows to an existing `out_all`, with an offset on `cellID` | Use with a number; prefer separate output folders |
| [`treat_brightfield_as_fluorescence_also`](#treat-brightfield-as-fluorescence-also) | Measures the bright field as one more channel | Safe |
| [`paw_output`](#paw-output) | Writes `out_all` in the older PAW format, in six parts | Not for R or Python |
| [`output_individual_cells`](#output-individual-cells) | Writes a small image of every cell | Only with image names without folders |
| [`fret`](#fret) | Reads split images (two channels side by side) | Not verified |

### `append_output`

**What it does.** `append_output <n>`: the new rows are added at the end of an existing
`out_all` instead of replacing it, and `n` is added to every `cellID`, so that the cells of
two runs (two positions, say) have different numbers (C76, P20). `t.frame` starts again at
0, and no column tells the runs apart: choose `n` above the largest `cellID` of the
previous run. The log warns *"We're going to OVERWRITE output data"* and then *"All cells
will be given ID offset 1000"*; despite the warning, it appends.

**How to write it.** With a whole number, 0 or more; written alone, or negative, it is an
error (P20, B27).

**What is appended.** Only `out_all`, and with the header line written again at each run
(B14): remove it before reading. `out_bf_fl_mapping` and the `-t` masks are rewritten and
describe only the last run (P21).

**Advice.** Running each position into its own output folder and joining the tables
afterwards is simpler and keeps every file consistent.

**Evidence.** `test_outputs.py::test_append_output_adds_the_new_rows`,
`test_append_output_offsets_the_cell_numbers`,
`test_append_output_without_a_number_takes_the_last_number_read`,
`test_a_negative_append_offset_is_reported_as_an_error` (B27),
`test_append_output_only_appends_out_all`, `test_append_output_keeps_a_single_header` (B14).

### `treat_brightfield_as_fluorescence_also`

**What it does.** The bright field is measured as one more channel, once per time point,
exactly as if it had been given as a fluorescence image (C57). It gets a flag of its own,
after those of the fluorescence channels; in `out_bf_fl_mapping` its rows have
`bf.as.fl = 1`. Useful to follow how the cells look in the bright field, for example their
contrast.

**Evidence.** `test_internal_structure.py::test_bright_field_can_be_measured_as_a_channel`,
`test_bright_field_channel_once_per_time_point`.

### `paw_output`

**What it does.** Writes the measurements in the format of PAW, an older analysis program:
the same numbers, without header, split into `out_all` and `out_all_part2` to
`out_all_part6` (C74). **The table with header that R and Python read is no longer
written.** Use it only if you need that format.

**Evidence.** `test_outputs.py::test_paw_output_has_the_same_numbers`,
`test_paw_output_replaces_the_r_table`.

### `output_individual_cells`

**What it does.** Writes a cropped 8-bit image of every cell, for every image, into a
`cells/` folder (C75), named after the image, the bit depth and the cell (`FL.tif_08b_id_0003.tif` for cell 3).

**Where.** The `cells/` folder is created in the **current folder**, not next to the
output. The images are written to `cells/` followed by the image path as written in the
lists, so **if the lists name images with a folder** (`images/FL.tif` or an absolute path),
**nothing is written, without a message** (B28). It works only when Cell-ID runs in the
folder of the images and the lists give bare file names.

**Evidence.** `test_outputs.py::test_individual_cell_images`,
`test_individual_cell_images_with_image_paths` (B28).

### `fret`

**What it does.** Meant for images split in two halves by a beam splitter, with two
channels side by side: `fret bf_top_only`, `fret bf_bottom_only` or `fret
bf_bottom_and_top` say where the cells are in the bright field, and `nuclear_top` or
`nuclear_bottom` which half holds the nuclear label, one value per line. Any `fret` line
switches it on. Without `nuclear_top` or `nuclear_bottom` the nucleus is searched in the top
half, with or without a third image (Q09): give the half explicitly.

**Not verified.** On a synthetic split image, `fret bf_bottom_and_top` finds the cells in
both halves: those of the bottom half are numbered from 0, and the same cells in the top
half get the same number plus 1000 (C101). Over time it works since 1.6.0; until 1.5.1
Cell-ID stopped at the second time point (B31). `bf_top_only` and `bf_bottom_only` expect
the other half of the bright field to be dark: they find the cells in their half, number
them from 0, and copy them to the other half with the number plus 1000; a copy has `a.tot`
and `num.pix` negative, which marks it as a copy (C105). We have no real split image to
check any mode with (Q07). Do not use it until it is verified.

**Evidence.** `test_fret.py`.
