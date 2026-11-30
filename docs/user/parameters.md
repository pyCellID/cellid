# Parameters

What the main parameters do, measured with the test suite (entries P01–P07).

## Tracking between time points

- **Drift of the whole field is compensated** (P01): before matching cells, Cell-ID finds
  the offset that best overlaps each image with the previous one. A drift of 30 pixels
  keeps every cell number.
- **`tracking_comparison`** (P02) is the minimum overlap (intersection over union) between
  a cell and its previous contour, after that correction. For cells 25 pixels wide:

  | `tracking_comparison` | A cell keeps its number if it moves up to |
  | --- | --- |
  | 0.1 | 16 pixels |
  | 0.2 | 12 pixels |
  | 0.5 | 6 pixels |

## `background_reject_factor`

Sets both thresholds (P03). On the first frame of the real test images:

| Factor | 0.1 | 0.25 | 0.5 | **0.75** | 1.0 | 1.5 | 2.0 | 3.0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Cells | 114 | 118 | 108 | **97** | 96 | 83 | 58 | 4 |

Cell-ID's own default is 3.0, used when the parameter name is misspelt (B04): a typo in
`parameters.txt` leaves almost no cells.

## Splitting fused cells

A region with a neck is split only if **both** conditions hold (P04): the ratio between the
path along the contour and the straight distance across the neck exceeds
`max_dist_over_waist`, and the cut is shorter than `max_split_over_minor` times the minor
axis of each half. With the usual 8 and 0.5, two fused round cells are never split, even
with a deep neck; with 4 and 1.0 they are. In practice cells are kept apart by the dark
ring between them in the bright field.

## Magnification and cell size

The size limits must match the size of the cells **in pixels**, which depends on the
objective and the camera (P08). The default `max_pixels_per_cell 2000` suits yeast at
about 40× (cells of 300–600 pixels). At 63× yeast cells cover 2000–4000 pixels: with the
default limits Cell-ID drops every real cell **without warning**. Check the median
`a.tot` against the expected area of a cell after every change of objective, and set
`max_pixels_per_cell` well above it (8000 worked at 63× with 77.5 nm pixels).

## Nucleus and size

- `nucleus_radius_1` … `_6`: radii of the discs measured around the nucleus (default 2 to
  7 pixels), cut by the cell contour; `a.nucl` is always the 4-pixel disc (P05).
- `force_nucleus_in_center`: puts the nucleus at the cell position instead of searching
  for the brightest spot (P06).
- `min_pixels_per_cell`, `max_pixels_per_cell`: compared with `a.tot`; regions under 75
  pixels are always dropped, whatever the minimum (C12, P07).
