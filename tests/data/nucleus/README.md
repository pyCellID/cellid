# Nucleus example

A crop of a wide-field experiment on yeast, with a nuclear marker: one field, one time
point, one focal plane.

| | |
| --- | --- |
| Acquisition | Wide-field fluorescence microscope, MetaSeries; 14-bit camera |
| Region | pixels [0:512, 16:528] of a 1024 × 1376 image; 67 cells |
| Format | 16-bit TIFF, lossless zlib compression; original metadata removed |

| File prefix | Channel | Signal |
| --- | --- | --- |
| `BF` | Bright field | Image used to find the cells |
| `CFP` | CFP | Histone tagged with CFP: **marks the nucleus** |
| `YFP` | YFP | Ste12 tagged with YFP (mostly nuclear) |
| `RFP` | mCherry | Prm1 tagged with mCherry (not nuclear) |

The histone marks the nucleus independently of the other channels, so it is used as the
reference to check where Cell-ID places the nucleus (`tests/test_nucleus_real.py`), and as
a third image (`-g`, `third_image nuclear_label`) to place it for the other channels.
