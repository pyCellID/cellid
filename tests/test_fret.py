"""FRET split images (``fret`` parameter) on a synthetic split image.

The image holds the same cells twice, in a top and a bottom half, with a dark
band between the halves in the fluorescence image, as with a beam splitter.
"""

import numpy as np
import pytest

from cellid_testing import outputs, runner, synth

HALF = 224  # side of each half: a 4 x 4 grid of cells, 56 pixels apart
GAP = 40  # dark band between the halves
SHIFT = (2, 1)  # the bottom half is shifted by (x, y) pixels


@pytest.fixture(scope="module")
def split_images():
    cells, _ = synth.grid("circle", 4, 56, seed=3)
    bottom = [synth.Cell(c.kind, c.cx + SHIFT[0], c.cy + HALF + GAP + SHIFT[1], c.size)
              for c in cells]
    shape = (2 * HALF + GAP, HALF)
    images = {}
    for t in (1, 2):
        fl = synth.fluorescence(shape, cells + bottom, background=1500, inside=3000)
        fl[HALF:HALF + GAP, :] = 200
        images[f"BF_t{t}.tif"] = synth.brightfield(shape, cells + bottom, seed=t)
        images[f"FL_t{t}.tif"] = fl
    return len(cells), images


def run_split(run, split_images, times):
    _, images = split_images
    bf = [f"BF_t{t}.tif" for t in times]
    fl = [f"FL_t{t}.tif" for t in times]
    return run(images, bf, fl,
               parameters=dict(runner.DEFAULT_PARAMETERS, fret="bf_bottom_and_top"))


def test_split_image_numbers_the_copies_from_1000(run, split_images):
    n, _ = split_images
    result = run_split(run, split_images, [1])
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    bottom = table[table["cellID"] < 1000].set_index("cellID")
    top = table[table["cellID"] >= 1000].set_index("cellID")
    assert sorted(bottom.index) == list(range(n))
    assert sorted(top.index) == [i + 1000 for i in range(n)]
    # Each copy is the same cell seen in the other half.
    top.index = top.index - 1000
    assert (bottom["ypos"] > HALF + GAP).all()
    assert (top["ypos"] < HALF).all()
    assert ((bottom["a.tot"] - top["a.tot"]).abs() <= 2).all()


def test_split_images_over_time_keep_their_numbers(run, split_images):
    # B31: until 1.5.1 the copies (numbered from 1000) stopped Cell-ID at the
    # second time point with exit code 1 and no out_all.
    n, _ = split_images
    result = run_split(run, split_images, [1, 2])
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    first = table[table["t.frame"] == 0].set_index("cellID")
    second = table[table["t.frame"] == 1].set_index("cellID")
    assert len(first) == 2 * n
    assert sorted(first.index) == sorted(second.index)
    assert np.array_equal(first.loc[second.index, ["xpos", "ypos"]].to_numpy(),
                          second[["xpos", "ypos"]].to_numpy())


def test_split_image_with_the_nucleus_in_the_bottom_half(run, split_images):
    """Characterization: with "fret nuclear_bottom" the nucleus is searched in
    the lower half of the fluorescence image (internal_structure() with its
    lower part); the run ends and writes the nucleus columns."""
    n, images = split_images
    lines = [f"{k} {v}" for k, v in runner.DEFAULT_PARAMETERS.items()]
    lines += ["fret bf_bottom_and_top", "fret nuclear_bottom"]  # fret twice: a dict cannot
    result = run(images, ["BF_t1.tif"], ["FL_t1.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": "\n".join(lines) + "\n"})
    assert result.returncode == 0, result.log
    assert "Using bottom part of nuclear-image for nucleus." in result.log
    table = outputs.read_out_all(result.out_all)
    assert len(table) == 2 * n
    assert table["f.nucl"].notna().all()
