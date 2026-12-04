# Reading the results

## The files

With `-o results/out`, a run writes:

| File | Written | Contents |
| --- | --- | --- |
| `results/out_all` | Always | The measurements, one row per cell, time point and channel |
| `results/out_bf_fl_mapping` | Always | Which image got which channel and time point |
| `results/out_all_masks.tsv.gz` | With `-t` | The contour and interior pixels of every cell |
| `….tif.out.tif`, next to each input image | Always | A copy of the image with the contours drawn; for the bright field, the cells encoded as `-l`, `-i`, `-w` or `-m` say |
| `COMBINE_….out.tif`, in the current folder | With `do_recombination` | The contours after merging buds; with images in a folder Cell-ID crashes instead (B29) |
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
The cell keeps its `cellID` through the time points while it is tracked. The columns, by
group:

| Group | Columns |
| --- | --- |
| Which cell, when, which channel | `cellID`, `t.frame`, `time`, `flag` |
| Position and shape, from the bright field | `xpos`, `ypos`, `a.tot`, `num.pix`, `fft.stat`, `perim`, `maj.axis`, `min.axis` |
| Fluorescence of the whole cell | `f.tot` (sum over the cell), `f.tot.p1` and `a.tot.p1` (contour 1 pixel wider), `f.tot.m1` to `f.tot.m3` and `a.tot.m1` to `a.tot.m3` (1 to 3 pixels narrower) |
| Background | `f.bg` (of the image, outside the cells), `f.local.bg`, `a.local.bg`, `a.local`, `f.local2.bg`, `a.local2.bg`, `a.local2` (around each cell) |
| Nucleus | `xpos.nucl`, `ypos.nucl`, `f.nucl`, `a.nucl`, `f.nucl1` to `f.nucl6`, `a.nucl1` to `a.nucl6`, `f.nucl.tag1` to `f.nucl.tag6` ([Measuring the nucleus](nucleus.md)) |
| Vacuole | `a.vacuole`, `f.vacuole` |
| Volume and surface estimates, from the shape | `rot.vol`, `con.vol`, `sphere.vol`, `a.surf` |

Sums are in the units of the image; areas, in pixels. Shape columns are the same in the
rows of every channel of a cell; fluorescence columns differ. Things to know before
analysing it:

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
- **`f.bg`** is 0 if the background is perfectly uniform (B03).
- **`time`** is 0 with `bf_fl_mapping list`.

## Channels (`flag`)

The channel number of each fluorescence image is decided by the **first three letters of
its file name** (C02): name images `YFP_…`, `CFP_…`, and check `out_bf_fl_mapping`, which
records which file got which flag. A channel listed for the first time after a repeated
one can get the number of another channel (B02).

## Masks

`-t` writes the contour and interior pixels of each cell to `out_all_masks.tsv.gz` (one
interior pixel per cell is missing, B12). In the bright-field `.out.tif`:

| Option | What the image holds |
| --- | --- |
| none | The image in 8 bits, with the contours drawn (`-l` is off by default, despite the help, B13) |
| `-l` | The image in 16 bits; each contour has the value `65535 - cellID - 1` (C70) |
| `-i` | The same for the contour and the interior (C71) |
| `-i -w` | The interior lowered by an offset (5000 by default), to tell it from the contour (C71) |
| `-m` | Only the masks, without the image (C72) |
