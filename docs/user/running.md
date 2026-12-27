# How Cell-ID runs

What you give Cell-ID, what it does with each image, and what it writes at each step. The
log lines quoted here are the ones of the [tutorial](tutorial.md); follow them in your own
`log.txt` to see where a run went wrong.

## What you give it

Everything comes from the command line and from files it names:

```bash
cell -p parameters.txt -b bf.txt -f fl.txt -o results/out [options]
```

| Option | What it names | If it is missing |
| --- | --- | --- |
| `-p` | The [parameters](parameters.md) file | Cell-ID reads `parameters.txt` in the current folder; if there is none, it stops with exit code 7 (B05) |
| `-b` | The list of bright-field images, used to **find** the cells | Stops with exit code 7 and *"Couldnt open file (null)."* |
| `-f` | The list of fluorescence images, used to **measure** the cells | The same |
| `-o` | The prefix of the output files: `results/out` writes `results/out_all`… | Writes `Output_all`… in the current folder |
| `-g` | The list of third images, to place the nucleus ([Measuring the nucleus](nucleus.md)) | No third image |
| `-D`, `-F` | **Lists** of dark and flat images, not images: an image stops Cell-ID with exit code 8 (B06) | Reads `dark.txt` and `flat.txt` in the current folder, if they exist |
| `-l`, `-i`, `-w`, `-m` | How cells are encoded in the bright-field `.out.tif` ([Reading the results](outputs.md#masks)) | Plain 8-bit annotated images; `-l` is off |
| `-t` | Write the contour and interior pixels of every cell to a mask file | No mask file |
| `-z` | Write `time_of_t0.txt` with the time of the first image (C09) | Not written |

The lists hold one image path per line, without spaces (C05). Line *n* of `bf.txt` goes
with line *n* of `fl.txt` (with `bf_fl_mapping list`, C01), so each bright-field image is
repeated once per fluorescence channel. The folder of `-o` must exist: otherwise Cell-ID
stops with exit code 7 at the end, after having done all the work (C06).

## What it does

### 1. Read the settings

Cell-ID reads the parameters and echoes the values it will use:

```text
Using nucleus radii 2 3 4 5 6 7 px.
Searching brightfield image for cells.
Using parameters:
    max_dist_over_minor_axis=5.000000e-01
    ...
    background_reject_factor=7.500000e-01
```

**Check this block**: it shows the values Cell-ID will use, including its own for the
parameters you did not write (P10). A misspelt name, or a value it cannot read, stops Cell-ID
before this block, with the line of the error (P11).

### 2. Read the lists and number the channels

Each fluorescence image gets a channel number, the `flag`, from the first three letters of
its file name (C02):

```text
File images/YFP_Position01_time01.tif is given flag number 0
File images/CFP_Position01_time01.tif is given flag number 1
```

Then *"dark.txt not found"* and *"flat.txt not found"* say that no corrections are used.

### 3. Go through the fluorescence images, in order

Each fluorescence image is a block that starts with *"New Fluorescence image: …"*. In it:

1. **Corrections.** Dark and flat images, if any, are applied to the fluorescence image.
2. **Find the cells, if the bright field changed.** When the line has a new bright-field
   image (*"Doing new cell search."*, *"New brightfield image: …"*), Cell-ID segments it:
   it flattens the illumination, takes as cell the pixels brighter than the mean by
   `background_reject_factor` standard deviations and as border those darker by the same
   amount, splits pinched regions and drops
   regions outside the size limits ([Parameters](parameters.md)). Here it also measures the
   shape of each cell (`perim`, `fft.stat`, the axes and volumes), so the shape columns
   come from the bright field and are the same in every channel of a time point. The log
   gives the number of cells found: *"Total this time=97."* When the bright field is the
   same as in the previous line, the cells already found are reused.
3. **Align**, if asked ([Parameters](parameters.md#alignment)).
4. **Measure.** In the fluorescence image, Cell-ID measures the background outside the
   cells (*"Background in non-cells at time t=0 is 3.215192e+02"*, where `t` counts
   fluorescence images, not time points), places the nucleus of each cell
   ([Measuring the nucleus](nucleus.md)) and sums the fluorescence of each cell: *"Number
   found: 97"*.
5. **Track**, after a new cell search: the new cells are compared with those of the
   previous time point (*"Comparing new cells to known cells."*). Cell-ID first finds the
   shift of the whole field (*"Offset from previous image: (0,-1)."*, P01), then gives each
   new cell the number of the cell it overlaps enough (`tracking_comparison`), or a new
   number. *"Currently found total of 115 separate cells"* counts all the numbers given so
   far.
6. **Write the annotated images**: a copy of the fluorescence image, and of the bright
   field when it was new, with the contours drawn, **next to the input image**:
   *"Writing found cells and data to output file images/YFP_Position01_time01.tif.out.tif."*
   An existing `.out.tif` is replaced. If it cannot be written (the folder is read-only,
   say), the log says so (*"Couldn't output data to tif file …"*) and Cell-ID goes on.

### 4. Write the results

If `do_recombination` is on, Cell-ID merges the buds of each time point before searching
the next bright field, and those of the last one after the last image
([Parameters](parameters.md#recombination-of-buds)). Then it writes the tables: `out_all`, `out_bf_fl_mapping` and, with `-t`, the
mask file ([Reading the results](outputs.md)). The
log ends with *"CellID is done!"*, and the exit code is 0.

## When something goes wrong

The exit code says how the run ended (C06):

| Exit code | Meaning |
| --- | --- |
| 0 | Done (check the log anyway: most mistakes are silent) |
| 2 | The parameters file has errors; the log lists them, with their lines |
| 3 | The lists have different lengths: `-b` and `-f`, or `-g` and `-f` |
| 4 | An image cannot be opened: missing, not a TIFF, a path with a space, or not supported (more than one sample per pixel, tiled, too many pixels, a FRET split image of fewer than 200 rows), a flat (`-F`) included |
| 5 | A flat image (`-F`) has no acquisition time, when images are paired by time (the default `bf_fl_mapping`); with `bf_fl_mapping list` the time is not read |
| 6 | Images of different sizes, a flat (`-F`) included, or an image `hexagonal_grid` cannot use |
| 7 | A file cannot be opened: the parameters file, a missing `-b` or `-f`, the folder of `-o` does not exist, or an output file cannot be written |
| 8 | A list is beyond Cell-ID's limits or is not a list: more than 1000 images, a name longer than 499 characters, or an image given instead of a list; also an `-o` name longer than 499 characters |
| 9 | An internal error of Cell-ID (it should not happen: report it with the log) |

A run that crashes ends with a signal instead of an exit code (in a shell,
`echo $?` prints 139 for a segmentation fault). The last lines of the log say which image
Cell-ID was working on.
