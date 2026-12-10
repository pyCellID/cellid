# Where each value comes from

For every column of `out_all`: the function that computes it, the image it is measured
on, the entries of the [behaviour catalogue](behavior.md) about it and the tests that
check it. The meaning of each column, for users, is in
[Reading the outputs](../user/outputs.md).

## The path of a value

Every value goes through the same steps, all called from `main()` in `cell.c`, once for
each fluorescence image:

1. **Segment the bright field**, only when its file changes: `find_cells()` finds the
   contour (`boundary[]`) and the interior pixels (`interior[]`) of every cell, and calls
   `calculate_global_stats_from_interior_and_boundary()`, which measures the shape and
   builds the moved contours (one pixel outside, one to three inside, +5 pixels and +half
   the minor axis).
2. **Measure the fluorescence image** on those contours: `internal_structure()` (nucleus,
   vacuole), `calculate_fluorescence_with_r_info()` (sums, annuli, local background) and
   `background_level()` (`f.bg`).
3. **Track**: `update_list_of_found_cells()` copies every value of the arrays of step 1
   and 2 into a `struct blob`, one per cell and image, and links it to the same cell in
   the previous image (`cellID`).
4. **Write**: `output_cells_single_file()` writes one row of `out_all` per `struct blob`;
   with `paw_output`, `output_cells()` writes the same numbers in six files (C74).

So the **shape** columns come from the bright field and are the same for every channel of
a time point; the **fluorescence** columns come from each fluorescence image.

The Doxygen comment of each function below names, under *Columns of out_all*, the columns
it produces ([C reference](c-reference.md)).

## Identity and time

| Column | Value | Computed in | Entries | Tests |
| --- | --- | --- | --- | --- |
| `cellID` | Number of the cell: kept from the matching cell of the previous image, or a new one | `update_list_of_found_cells()` | C16, C52, C53 | `test_tracking.py`, `test_real_data.py` |
| `t.frame` | How many images of this channel came before (from 0) | `main()` (`time_index`, `time_flag`) | C01 | `test_time_mapping.py`, `test_outputs.py` |
| `time` | Seconds since the first fluorescence image, from the date and time stored in each image; 0 with `bf_fl_mapping list` | `get_date_and_time()` (`date_and_time.c`), `main()` (`dt`) | C01, C60, P12 | `test_time_mapping.py`, `test_parameter_file.py` |
| `flag` | Channel: images whose names share the first three letters share it | `main()` (`flag[]`) | C02, C57 | `test_real_data.py`, `test_inputs.py` |
| `xpos`, `ypos` | Mean position of the interior pixels, rounded; `-999 - (mother's cellID)` for a recombined bud | `calculate_global_stats_from_interior_and_boundary()`; buds: `combine_cells_in_cs_array()` | C91, P06 | `test_geometry.py`, `test_recombination.py` |

## Shape (bright field)

| Column | Value | Computed in | Entries | Tests |
| --- | --- | --- | --- | --- |
| `num.pix` | Pixels inside the contour; the size limits apply to it | `find_cells()` | C12, C38, P07 | `test_columns.py` |
| `fft.stat` | Irregularity of the contour | `FFT_ratio()` (`fft_stats.c`) | C31, C34 | `test_geometry.py` |
| `perim`, `maj.axis`, `min.axis` | Perimeter and diameters, from 128 rays | `r_vs_theta_from_boundary()`, `statistics_from_r_vs_theta()` | C30, C35 | `test_columns.py`, `test_geometry.py` |
| `rot.vol` | Volume as a solid of revolution | `statistics_from_r_vs_theta()` | C36 | `test_columns.py` |
| `con.vol`, `sphere.vol` | Volumes from the distance to the contour and from overlapping spheres | `calculate_volume()` | C36, C62 | `test_columns.py` |
| `a.surf` | `sphere.vol` of the contour one pixel outside, minus `sphere.vol` | `calculate_volume()`, twice | C36 | `test_columns.py` |

## Fluorescence of the cell

| Column | Value | Computed in | Entries | Tests |
| --- | --- | --- | --- | --- |
| `f.tot`, `a.tot` | Sum of the fluorescence over the interior pixels inside the image, and their number | `calculate_fluorescence_with_r_info()` | C22, C38 | `test_fluorescence.py`, `test_geometry.py` |
| `f.tot.p1` … `a.tot.m3` | The same over the contours moved 1 pixel out and 1 to 3 pixels in | contours: `calculate_global_stats_from_interior_and_boundary()`; sums: `calculate_fluorescence_with_r_info()` | C32 | `test_fluorescence.py` |

With a FRET image, `a.tot` and `num.pix` are negative for the copy of a cell in the other
half of the image (`update_list_of_found_cells()`).

## Background

| Column | Value | Computed in | Entries | Tests |
| --- | --- | --- | --- | --- |
| `f.bg` | Mode of the pixels outside every cell, one per image: the average of the three highest bins of their histogram | `background_level()` | B03, B30, C95 | `test_fluorescence.py` |
| `f.local.bg`, `a.local`, `a.local.bg` | Mean fluorescence on the contour +5 pixels, leaving out pixels of cells widened by 1; pixels of the line, and those used | `calculate_fluorescence_with_r_info()` | C37 | `test_columns.py`, `test_fluorescence.py` |
| `f.local2.bg`, `a.local2`, `a.local2.bg` | The same on the contour + half the minor axis | `calculate_fluorescence_with_r_info()` | C37 | `test_columns.py` |

## Nucleus and vacuole

| Column | Value | Computed in | Entries | Tests |
| --- | --- | --- | --- | --- |
| `xpos.nucl`, `ypos.nucl` | Centre of the disc of `nucleus_radius_1` with the most fluorescence (or of the third image) | `internal_structure()` | C51, C54, C55, P06, P13, B24 | `test_nucleus.py`, `test_internal_structure.py` |
| `f.nucl1` … `f.nucl6`, `a.nucl1` … `a.nucl6` | Sum and pixels of the discs of `nucleus_radius_1` to `_6`, cut by the contour | `internal_structure()` | C50, P05 | `test_nucleus.py`, `test_nucleus_real.py` |
| `f.nucl`, `a.nucl` | The third disc again | `internal_structure()` | C50, P05 | `test_nucleus.py` |
| `f.nucl.tag1` … `f.nucl.tag6` | The same discs on the third image | `internal_structure()` | C56 | `test_internal_structure.py` |
| `a.vacuole`, `f.vacuole` | Pixels and fluorescence of the darkest region inside the contour 3 pixels in | `find_vacuole()` (`fl_dist.c`), from `calculate_fluorescence_with_r_info()` | C58 | `test_internal_structure.py` |
