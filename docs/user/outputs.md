# Reading the results

## `out_all`

One row per cell, per time point and per fluorescence channel (`flag`). Things to know
before analysing it:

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
interior pixel per cell is missing, B12); `-l` and `-i` encode `65535 - cellID - 1` in
`BF.out.tif` (C70, C71). `-l` is off by default, despite what the help says (B13).
