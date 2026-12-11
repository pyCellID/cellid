# Image types

The `image_type` parameter says which kind of image is used **to find the cells** (the
images in the `-b` list). Cell-ID looks for a word inside the value:

| The value contains | Type | Meant for |
| --- | --- | --- |
| `bright` | Bright field (default) | Slightly defocused bright field |
| `confocal` | Confocal transmission | Transmitted-light image taken on a confocal |
| `decon` | MetaMorph deconvolution | Deconvolved image, bright cells on a dark background |
| `hex` | Hexagonal grid | Objects on a regular grid (not cells) |

If the value contains none of these words, **Cell-ID uses bright field without warning**.
Check the log for *"Searching … image for cells"*.

## What changes

| Step | Bright field | Confocal transmission | Deconvolution |
| --- | --- | --- | --- |
| Flattening (subtract the illumination plane, C17) | Yes | **No** | No |
| Threshold | mean ± factor × SD | Same as bright field | **Automatic search** |
| Pairing with fluorescence images | As `bf_fl_mapping` says | As `bf_fl_mapping` says | **Always by order** |

## Bright field and confocal transmission

Both need the same kind of image: the inside of each cell brighter than the image mean
plus `background_reject_factor` standard deviations, and its border darker than the mean
minus that amount — bright cells with a dark ring around them.

Confocal transmission is the bright-field algorithm **without the flattening**. With even
illumination both give the same cells (97 cells and median area 355 vs 354 on the real
test images); with an illumination gradient of ±3000 levels, bright field still finds the
25 synthetic cells and confocal transmission finds 27 (2 false ones).

### A real confocal experiment

On a confocal transmission image (Zeiss LSM 800, 63×), the cells were **darker** than the
background, with a bright halo (C18). With `confocal_transmission` and size limits for
63× (see [Parameters](parameters.md)), Cell-ID found only part of the cells and also
segmented halos and fragments. Check the contours (`-t` or `-l`) before trusting the
results of such images; how to segment them better is an open question (Q06).

## MetaMorph deconvolution

Until version 1.5.0, in this mode the search of regions wrote past the end of an internal
array (B20): depending on the system, Cell-ID aborted ("double free or corruption") or ran
with corrupted memory. Results of this mode obtained with those versions deserve a second
look.

For images deconvolved outside Cell-ID, where cells are bright on a dark background with no
ring. Instead of mean ± factor × SD, Cell-ID tries increasing thresholds (from 0.5 in steps
of 10) and counts small (< 20 pixels) and normal (150–1000 pixels) background regions; it
keeps the average of the threshold with the most small regions and the one with the best
normal-to-small ratio. These numbers are fixed in the code, and `background_reject_factor`
is not used. Images are always paired by list order. On a real bright field it finds no
cells: it is not meant for images with a ring.
