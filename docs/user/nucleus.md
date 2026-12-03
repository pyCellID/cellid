# Measuring the nucleus

How Cell-ID locates the nucleus of each cell and measures fluorescence in it, and how to
do it reliably with a nuclear marker. Every command and number on this page was produced
with the example images in `tests/data/nucleus` (67 yeast cells; a histone tagged with CFP
marks the nucleus, Ste12-YFP is mostly nuclear, Prm1-mCherry is not).

## How Cell-ID finds the nucleus

In each cell, Cell-ID places the nucleus where the disc of radius `nucleus_radius_1` (2
pixels by default) gathers the most fluorescence, and writes its position in `xpos.nucl`
and `ypos.nucl`. Around that position it sums the fluorescence in discs of growing radius
([Parameters](parameters.md#the-nucleus)):

| Columns | Meaning |
| --- | --- |
| `f.nucl1` … `f.nucl6`, `a.nucl1` … `a.nucl6` | Discs of radius `nucleus_radius_1` … `_6` (2 to 7 pixels by default), cut by the cell contour |
| `f.nucl`, `a.nucl` | The same as the third disc (`nucleus_radius_3`, 4 pixels by default) |
| `f.nucl.tag1` … `f.nucl.tag6` | The same discs measured on the third image, when there is one |

By default the nucleus is searched in **each fluorescence image separately**. That works
when the channel itself marks the nucleus, and fails when it does not:

| Channel where the nucleus is searched | Distance to the centre of the histone |
| --- | --- |
| Histone-CFP (nuclear marker) | median 0.7 pixels; 91% of cells within 3 pixels |
| Ste12-YFP (mostly nuclear) | median 1.6 pixels; 79% within 3 pixels |
| Prm1-mCherry (not nuclear) | median 6.7 pixels: the "nucleus" lands anywhere |

## Use a nuclear marker as third image

With a third image (`-g`) and `third_image nuclear_label`, the nucleus is placed where the
**third image** is brightest, and every channel is measured at that same position. With
the histone as third image, Ste12-YFP and Prm1-mCherry get exactly the nucleus of the
histone in all 67 cells.

In a working folder with the images in `images/`, the three lists need **one line per
fluorescence image**, in the same order. `bf.txt`:

```text
images/BF_Position01_time01.tif
images/BF_Position01_time01.tif
```

`fl.txt`:

```text
images/YFP_Position01_time01.tif
images/RFP_Position01_time01.tif
```

`third.txt`:

```text
images/CFP_Position01_time01.tif
images/CFP_Position01_time01.tif
```

`parameters.txt`: the usual parameters plus one line:

```text
third_image nuclear_label
```

Then:

```bash
~/cellid/cell -p parameters.txt -b bf.txt -f fl.txt -g third.txt -o results/out > results/log.txt
grep "Third image" results/log.txt
```

The log must say *"Third image will be used to label nucleus."* If the third-image list
has fewer lines than the fluorescence list, Cell-ID stops with exit code 4 and the
message *"Couldn't open (null) file"* (B19).

## Measure nuclear enrichment

With pandas, the fluorescence per pixel above the background, in the nucleus and in the
whole cell:

```python
import pandas as pd

cells = pd.read_csv("results/out_all", sep="\t")
cells.columns = cells.columns.str.strip()
cells = cells[cells["xpos"] >= 0]          # drop recombined buds, if any

# Mean fluorescence per pixel above the background, in the nucleus (4-pixel
# disc around the nucleus) and in the whole cell
cells["nucleus"] = cells["f.nucl"] / cells["a.nucl"] - cells["f.bg"]
cells["cell"] = cells["f.tot"] / cells["a.tot"] - cells["f.bg"]
cells["nuclear enrichment"] = cells["nucleus"] / cells["cell"]

channels = {0: "YFP", 1: "RFP"}
summary = cells.groupby("flag")[["nucleus", "cell", "nuclear enrichment"]].median()
print(summary.rename(index=channels).round(2))
```

```text
      nucleus    cell  nuclear enrichment
flag
YFP    364.73  193.57                1.86
RFP    121.44  100.09                1.04
```

Ste12-YFP is almost twice as concentrated in the nucleus as in the whole cell; Prm1-mCherry
is not enriched.

## Things to keep in mind

- **Choose the radius for your magnification.** The discs are in pixels: 4 pixels fits a
  yeast nucleus in the example images, where cells cover about 350 pixels. At other
  magnifications, adjust `nucleus_radius_1` … `_6`
  (P05).
- **The focal plane matters little.** Between four planes of the histone, the nucleus
  moved by 1 pixel or less in most cells, and by more than 3 in 6–11% of them.
- **A nucleus larger than the search disc** can be placed one pixel above its centre,
  because several positions tie (C51).
- **`force_nucleus_in_center`** skips the search and uses the centre of the cell (P06):
  useful only when no channel marks the nucleus.
