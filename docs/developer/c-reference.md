# C reference

The functions of Cell-ID grouped by **module**: what each part of the program is
responsible for. The grouping comes from the Doxygen comments (`@ingroup`); the code itself
still lives in the files of Cell-ID 1.5.0, and the planned reorganization is described in
[Contributing](contributing.md) ("Code organization").

For the source code and call graphs of each function, see the full Doxygen manual.

## Core: the pipeline

Reads the configuration and runs every step, in order. Today this is `main()`.

```{eval-rst}
.. doxygengroup:: core
   :project: cellid
   :content-only:
```

## Input and output of files

TIFF images, acquisition dates and exposure times.

```{eval-rst}
.. doxygengroup:: io
   :project: cellid
   :content-only:
```

## Segmentation

Finding the cells in the bright field.

```{eval-rst}
.. doxygengroup:: segmentation
   :project: cellid
   :content-only:
```

## Regions

Grouping the neighbouring pixels of an image that meet a criterion (connected-component
labelling), used by segmentation, the vacuole and FRET.

```{eval-rst}
.. doxygengroup:: regions
   :project: cellid
   :content-only:
```

## Memory

`cellid_malloc()`, the one function through which Cell-ID reserves memory. The C test
programs link another version of it (`tests/c/memory_for_tests.c`) that can make a chosen
reservation fail, so that each check of a failed reservation can be tested.

```{eval-rst}
.. doxygengroup:: memory
   :project: cellid
   :content-only:
```

## Geometry

Lists of points, radii, perimeter, circularity, volumes and overlaps.

```{eval-rst}
.. doxygengroup:: geometry
   :project: cellid
   :content-only:
```

## Measurements

Fluorescence, nucleus, vacuole and background.

```{eval-rst}
.. doxygengroup:: measurements
   :project: cellid
   :content-only:
```

## Tracking

Following cells between time points; recombination.

```{eval-rst}
.. doxygengroup:: tracking
   :project: cellid
   :content-only:
```

## Corrections

Illumination, dark and flat images, alignment.

```{eval-rst}
.. doxygengroup:: corrections
   :project: cellid
   :content-only:
```

## Outputs

out_all, masks, PAW, individual cells, annotated images.

```{eval-rst}
.. doxygengroup:: output
   :project: cellid
   :content-only:
```

## FRET split images

Images whose halves hold two channels.

```{eval-rst}
.. doxygengroup:: fret
   :project: cellid
   :content-only:
```

## Legacy: unused code

Functions nothing calls; candidates for removal in the next major version.

```{eval-rst}
.. doxygengroup:: legacy
   :project: cellid
   :content-only:
```
