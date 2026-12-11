# Tutorial: your first experiment

From images to a table of single-cell measurements, with the real images that come with
this repository: a yeast time course with **3 time points**, a **bright-field** image and
**two fluorescence channels** (YFP and CFP) at each one. It takes about 15 minutes.

It works on Linux, macOS and Windows. The build steps for each system are the ones the
continuous integration runs on every change; every other command and number on this page
was produced by running exactly these steps.

## 1. Build Cell-ID

Cell-ID is a C program that needs a compiler, `make` and the TIFF library (libtiff).
Follow the steps for your system; all of them end with the same check.

### Linux

On Ubuntu or Debian:

```bash
sudo apt install build-essential libtiff-dev zlib1g-dev git
```

On Fedora: `sudo dnf install gcc make libtiff-devel zlib-devel git`. Then:

```bash
git clone https://github.com/pyCellID/cellid.git
cd cellid
make
```

### macOS

Install Apple's command-line tools (compiler, `make` and `git`) and, from
[Homebrew](https://brew.sh), libtiff:

```bash
xcode-select --install
brew install libtiff
```

Homebrew keeps its libraries in its own folder, so `make` has to be told where:

```bash
git clone https://github.com/pyCellID/cellid.git
cd cellid
make CPPFLAGS="-I$(brew --prefix)/include" LDFLAGS="-L$(brew --prefix)/lib"
```

### Windows

Two options:

- **WSL (recommended).** It runs Ubuntu inside Windows. In PowerShell, run `wsl --install`,
  restart, open the *Ubuntu* app and follow the Linux steps. Your Windows files are under
  `/mnt/c/`.
- **MSYS2 (native).** Install [MSYS2](https://www.msys2.org), open the **MSYS2 UCRT64**
  terminal and run:

  ```bash
  pacman -S make git mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-libtiff
  git clone https://github.com/pyCellID/cellid.git
  cd cellid
  make
  ```

  The program is called `cell.exe`; in the MSYS2 terminal it runs as `cell` too. The
  rest of the tutorial uses the same commands.

### Check the build

`make` prints some compiler warnings from the original code; what matters is that the
program `cell` (`cell.exe` on Windows) appears in the folder. Then run the minimal test:

```bash
./tests/smoke.sh            # on Windows (MSYS2): ./tests/smoke.sh ./cell.exe
```

It must print `OK: 25 cells found`.

## 2. Prepare a working folder

Cell-ID writes annotated images **next to the input images**, so work on a copy:

```bash
mkdir -p ~/cellid-tutorial/images ~/cellid-tutorial/results
cp tests/data/real/*.tif ~/cellid-tutorial/images/
cd ~/cellid-tutorial
```

The nine images are named `CHANNEL_PositionNN_timeNN.tif`. **The first three letters of
each fluorescence file name decide its channel**, so every YFP image must start with
`YFP` and every CFP image with `CFP`.

## 3. Write the image lists

Cell-ID reads two lists: the bright-field images, used to **find** the cells (`bf.txt`), and
the fluorescence images, used to **measure** them (`fl.txt`). Line *n* of one list goes
with line *n* of the other, so each bright-field image is repeated once per channel.

`bf.txt`:

```text
images/BF_Position01_time01.tif
images/BF_Position01_time01.tif
images/BF_Position01_time02.tif
images/BF_Position01_time02.tif
images/BF_Position01_time03.tif
images/BF_Position01_time03.tif
```

`fl.txt`:

```text
images/YFP_Position01_time01.tif
images/CFP_Position01_time01.tif
images/YFP_Position01_time02.tif
images/CFP_Position01_time02.tif
images/YFP_Position01_time03.tif
images/CFP_Position01_time03.tif
```

No spaces in the paths: Cell-ID reads the lists word by word.

## 4. Write the parameters

`parameters.txt`:

```text
max_split_over_minor 0.5
max_dist_over_waist 8
max_pixels_per_cell 2000
min_pixels_per_cell 75
background_reject_factor 0.75
tracking_comparison 0.2
image_type brightfield
bf_fl_mapping list
```

These are the values the test suite uses, a good starting point for yeast in bright field.
Two of them deserve care:

- **`bf_fl_mapping list`** pairs the images by their position in the lists. Without it,
  Cell-ID tries to pair them by acquisition time, which fails with most images.
- **Write every parameter.** One you leave out takes Cell-ID's own value; for
  `background_reject_factor` that value (3.0) finds almost no cells. A misspelt name stops
  Cell-ID with the line of the error.

What each parameter does is described in [Parameters](parameters.md).

## 5. Run Cell-ID

```bash
~/cellid/cell -p parameters.txt -b bf.txt -f fl.txt -o results/out -l -t > results/log.txt
echo $?
```

(Use the path where you cloned `cellid`.) The options name the parameters (`-p`), the two
lists (`-b`, `-f`) and the prefix of the output files (`-o results/out`, so the tables go to
`results/`); `-l` encodes each cell's number in the annotated bright-field images and `-t`
writes the pixels of every cell to a mask file. The log is printed to the screen, so we
save it. The run takes a few seconds, and `echo $?` must print **0**: any other number
means something went wrong, and the end of `results/log.txt` says what.

## 6. Check what happened

Three quick checks in the log:

```bash
grep "Searching" results/log.txt
grep "background_reject_factor=" results/log.txt
grep "is given flag" results/log.txt
```

```text
Searching brightfield image for cells.
    background_reject_factor=7.500000e-01
File images/YFP_Position01_time01.tif is given flag number 0
File images/CFP_Position01_time01.tif is given flag number 1
File images/YFP_Position01_time02.tif is given flag number 0
File images/CFP_Position01_time02.tif is given flag number 1
File images/YFP_Position01_time03.tif is given flag number 0
File images/CFP_Position01_time03.tif is given flag number 1
```

The image type and the parameters are the ones we asked for, and each channel kept its own
number in every time point: YFP is flag 0 and CFP is flag 1. [How Cell-ID runs](running.md)
explains the rest of the log, step by step.

## 7. Look at the results

`results/` now holds:

| File | Contents |
| --- | --- |
| `out_all` | The measurements: one row per cell, time point and channel, 56 columns |
| `out_bf_fl_mapping` | Which image got which channel number and time point |
| `out_all_masks.tsv.gz` | The contour and interior pixels of every cell (from `-t`) |
| `log.txt` | Everything Cell-ID reported |

and next to each input image there is an annotated copy, `….tif.out.tif`, with the
contours drawn on it (with `-l`, the bright-field copies also encode each cell's number).
Running Cell-ID again replaces them. This is what Cell-ID found in the first time point:

![Bright field and the contours found by Cell-ID](images/tutorial-contours.png)

It found 97 cells in the first time point, 110 in the second and 109 in the third.

## 8. A first analysis

`out_all` is a tab-separated table, readable from any language. With Python and pandas
(`analyse.py`):

```python
import pandas as pd

# 1. Read the table; column names come padded with spaces
cells = pd.read_csv("results/out_all", sep="\t")
cells.columns = cells.columns.str.strip()

# 2. Translate the channel numbers (flag) into names, using the mapping file
mapping = pd.read_csv("results/out_bf_fl_mapping", sep="\t")
mapping.columns = mapping.columns.str.strip()
names = (mapping.assign(channel=mapping["fluor"].str.extract(r"([A-Z]+)_", expand=False))
                .drop_duplicates("flag").set_index("flag")["channel"])
cells["channel"] = cells["flag"].map(names)

# 3. Drop recombined buds (none here, but always check) and keep round cells
cells = cells[cells["xpos"] >= 0]
cells = cells[cells["fft.stat"] < 0.3]

# 4. Cells per time point (one channel is enough to count them)
print(cells[cells["channel"] == "YFP"].groupby("t.frame")["cellID"].count())

# 5. Mean fluorescence per pixel above the background, by channel and time point
cells["f.per.pixel"] = cells["f.tot"] / cells["a.tot"] - cells["f.bg"]
print(cells.pivot_table(index="t.frame", columns="channel", values="f.per.pixel").round(1))

# 6. How many cells were followed through the three time points
frames = cells[cells["channel"] == "YFP"].groupby("cellID")["t.frame"].nunique()
print("followed through all time points:", (frames == 3).sum(), "of", len(frames))
```

```text
t.frame
0    88
1    92
2    96
Name: cellID, dtype: int64
channel    CFP    YFP
t.frame
0        133.1  298.9
1        139.2  233.3
2        145.4  222.6
followed through all time points: 67 of 118
```

The filter `fft.stat < 0.3` removed the most irregular objects (97 → 88 in the first time
point). The sums of `out_all` include the background, so step 5 subtracts `f.bg`, the
background of each image: without it, YFP and CFP would look alike (620.4 and 563.6 in the
first time point), because most of each number is background (321.5 and 430.5). The time
points are numbered from 0 (`t.frame`), and the `time` column is 0 because the images were
paired by list.

## Where to go next

- [How Cell-ID runs](running.md): every option, every step and what it writes.
- [Image types](image-types.md): bright field, confocal transmission or deconvolved images.
- [Parameters](parameters.md): how many cells are found and how far each one can move.
- [Reading the results](outputs.md): what each kind of column means, and its traps.
- [Checklist](checklist.md): what to verify before running Cell-ID on your own images.
