# Reading the results

## The files

With `-o results/out`, a run writes:

| File | Written | Contents |
| --- | --- | --- |
| `results/out_all` | Always | The measurements, one row per cell, time point and channel |
| `results/out_bf_fl_mapping` | Always | Which image got which channel and time point |
| `results/out_all_masks.tsv.gz` | With `-t` | The contour and interior pixels of every cell |
| `….tif.out.tif`, next to each input image | Always | A copy of the image with the contours drawn; for the bright field, the cells encoded as `-l`, `-i`, `-w` or `-m` say |
| `COMBINE_….out.tif`, next to the bright-field image | With `do_recombination` | The contours after merging buds |
| `time_of_t0.txt`, in the current folder | With `-z` | The time of the first image (C09) |
| `cells/`, in the current folder | With `output_individual_cells` | One small image per cell (B28) |

The log, which Cell-ID prints to the screen, is worth saving too (`> results/log.txt`):
[How Cell-ID runs](running.md) explains what it says.

## `out_bf_fl_mapping`

One row per fluorescence image, in the order of the lists:

| Column | Meaning |
| --- | --- |
| `fluor` | The fluorescence image |
| `flag` | Its channel number, as in the `flag` column of `out_all` |
| `t.frame` | Its time point, from 0 |
| `bright` | The bright-field image used to find the cells |
| `bf.as.fl` | 1 for the rows of the bright field measured as a channel (`treat_brightfield_as_fluorescence_also`) |

Use it to name the channels in `out_all`, as in step 8 of the [tutorial](tutorial.md).

## `out_all`

One row per cell, per time point and per fluorescence channel (`flag`), with 56 columns.
Areas are in pixels, volumes in cubic pixels and fluorescence in the units of the image:
multiply by the pixel size (or its square or cube) to get microns. Sums are raw: **subtract
the background yourself**, for example `f.tot - f.bg * a.tot`.

### Which cell, when, which channel

| Column | Meaning |
| --- | --- |
| `cellID` | The cell's number, kept through the time points while it is tracked |
| `t.frame` | The time point, from 0 |
| `time` | Seconds since the first image when pairing by time; 0 with `bf_fl_mapping list` (C01) |
| `flag` | The channel ([`out_bf_fl_mapping`](#out-bf-fl-mapping) says which) |

### Position and shape, from the bright field

The same in the rows of every channel of a cell.

| Column | Meaning |
| --- | --- |
| `xpos`, `ypos` | The centre of the cell's pixels, rounded to a whole pixel; `-999 - (mother's cellID)` for merged buds (C91) |
| `num.pix` | Pixels inside the contour; the size limits (`min_pixels_per_cell`, `max_pixels_per_cell`) apply to it |
| `a.tot` | Pixels summed in `f.tot`: the same as `num.pix`, since cells touching the edge are discarded (C38, C13). It includes about half of the dark ring (C22) |
| `perim` | Perimeter, within 2% on circles (C30) |
| `maj.axis`, `min.axis` | Length and width: whole diameters, not radii (C35) |
| `fft.stat` | Irregularity of the contour: about 0.02 for circles, 0.24–0.27 for elongated or budding cells (C31, C34) |
| `rot.vol` | Volume, taking the cell as a solid of revolution: within 7% of a prolate spheroid on 2:1 ellipses, 5–12% low on circles (C36). **The best estimate for elongated cells** |
| `con.vol` | Volume from the distance of each pixel to the contour: within 3% of a sphere on circles, 20–40% high on 2:1 ellipses (C36) |
| `sphere.vol` | Volume from overlapping spheres: 1–8% high on circles, 8–25% high on 2:1 ellipses (C36) |
| `a.surf` | Surface, within about 11% of a sphere's on circles (C36) |

### Fluorescence of the cell

| Column | Meaning |
| --- | --- |
| `f.tot` | Sum of the fluorescence over the `a.tot` pixels |
| `f.tot.p1`, `a.tot.p1` | The same with the contour moved 1 pixel outwards |
| `f.tot.m1` … `f.tot.m3`, `a.tot.m1` … `a.tot.m3` | The same with the contour moved 1, 2 and 3 pixels inwards, away from the dark ring (C32) |

### Background

| Column | Meaning |
| --- | --- |
| `f.bg` | The most frequent value of the pixels outside every cell (the peak of their histogram): one value per image, the same for all its cells. 0 when the background is perfectly uniform (B03); -1000000 when it has no clear peak (B30) |
| `f.local.bg` | Mean fluorescence on a line 5 pixels outside the contour, leaving out pixels of other cells (C37) |
| `a.local`, `a.local.bg` | Pixels of that line, and those used for `f.local.bg` |
| `f.local2.bg`, `a.local2`, `a.local2.bg` | The same on a line half the minor axis outside the contour |

On the real YFP image, `f.local.bg` is a median 12 units above `f.bg`: the background next
to the cells is a little brighter than the rest.

### Nucleus and vacuole

| Column | Meaning |
| --- | --- |
| `xpos.nucl`, `ypos.nucl` | Where the nucleus was placed |
| `f.nucl`, `a.nucl` | Fluorescence and area of the disc of `nucleus_radius_3` around it |
| `f.nucl1` … `f.nucl6`, `a.nucl1` … `a.nucl6` | The six discs, `nucleus_radius_1` to `_6` |
| `f.nucl.tag1` … `f.nucl.tag6` | The same discs on the third image, when there is one |
| `a.vacuole`, `f.vacuole` | The darkest region inside the cell; always found on noisy images, also without a vacuole (C58) |

[Measuring the nucleus](nucleus.md) explains how the nucleus is placed and measured.

### Things to know before analysing it

- **Recombined buds stay in the table** (C91): with `do_recombination`, a bud merged into
  its mother keeps its row, marked by `xpos = ypos = -999 - (mother's cellID)`. Drop rows
  with negative `xpos`, or the bud is counted twice.
- **`a.tot` includes about half of the dark ring** around the cell: it is 12–18% larger
  than the bright interior (C22).
- **`perim`, `maj.axis` and `min.axis` come from 128 rays** from the centre (C30); they
  can be distorted on concave cells.
- **`fft.stat`** is about 0.02 for round cells and 0.24–0.27 for elongated or budding
  ones (C34): the usual filter `fft.stat < 0.3` only removes very irregular objects.
- **`a.vacuole` and `f.vacuole`** always report the darkest region of noisy cells, even
  when there is no vacuole (C58).
- **`f.bg`** is 0 if the background is perfectly uniform (B03), and -1000000 if its
  histogram has no clear peak (B30): check it before subtracting it, and look for
  *"Couldn't get good mode calculation"* in the log.
- **`time`** is 0 with `bf_fl_mapping list`.

## Channels (`flag`)

The channel number of each fluorescence image is decided by the **first three letters of
its file name** (C02): name images `YFP_…`, `CFP_…`, and check `out_bf_fl_mapping`, which
records which file got which flag. A channel listed for the first time after a repeated
one can get the number of another channel (B02).

## Masks

`-t` writes the contour and interior pixels of each cell to `out_all_masks.tsv.gz` (one
interior pixel per cell is missing, B12). A bud merged into its mother (`do_recombination`)
has no rows of its own: its pixels are in the mother's (B49). In the bright-field `.out.tif`:

| Option | What the image holds |
| --- | --- |
| none | The image in 8 bits, with the contours drawn (`-l` is off by default) |
| `-l` | The image in 16 bits; each contour has the value `65535 - cellID - 1` (C70) |
| `-i` | The same for the contour and the interior (C71) |
| `-i -w` | The interior lowered by an offset (5000 by default), to tell it from the contour (C71) |
| `-m` | Only the masks, without the image (C72) |

With `do_recombination`, the merged contours image (`COMBINE_….out.tif`) is encoded in the
same way: one contour for a mother and its merged bud, with the mother's cellID. Before
version 1.6.0 the contours of that image were drawn with one value (B48).
