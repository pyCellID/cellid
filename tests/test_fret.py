"""FRET split images (``fret`` parameter) on a synthetic split image.

The image holds the same cells twice, in a top and a bottom half, with a dark
band between the halves in the fluorescence image, as with a beam splitter.
"""

import numpy as np
import pytest
import tifffile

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


def one_half_image(half):
    """The bright field has cells only in one half; the other half is dark, as
    the one-half modes expect (C105). The fluorescence has both halves."""
    cells, _ = synth.grid("circle", 4, 56, seed=3)
    bottom = [synth.Cell(c.kind, c.cx + SHIFT[0], c.cy + HALF + GAP + SHIFT[1], c.size)
              for c in cells]
    shape = (2 * HALF + GAP, HALF)
    fl = synth.fluorescence(shape, cells + bottom, background=1500, inside=3000)
    fl[HALF:HALF + GAP, :] = 200
    bf = synth.brightfield(shape, bottom if half == "bottom" else cells, seed=1).astype(float)
    dark = slice(0, HALF + GAP) if half == "bottom" else slice(HALF, None)
    bf[dark, :] = np.random.default_rng(2).normal(300, 10, bf[dark, :].shape)
    return len(cells), {"BF_t1.tif": np.clip(bf, 0, 65535).astype(np.uint16), "FL_t1.tif": fl}


@pytest.mark.parametrize("half", ["bottom", "top"])
def test_one_half_mode_copies_its_cells_to_the_other_half(run, half):
    """Characterization (C105): with "fret bf_bottom_only" or "bf_top_only" the
    cells are searched in that half, numbered from 0, and copied to the other
    half with the same number plus 1000. A copy has a.tot and num.pix negative,
    the mark of a copy (update_list_of_found_cells())."""
    n, images = one_half_image(half)
    result = run(images, ["BF_t1.tif"], ["FL_t1.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, fret=f"bf_{half}_only"))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    found = table[table["cellID"] < 1000].set_index("cellID")
    copies = table[table["cellID"] >= 1000].set_index("cellID")
    assert sorted(found.index) == list(range(n))
    assert sorted(copies.index) == [i + 1000 for i in range(n)]
    in_bottom = found["ypos"] > HALF + GAP
    assert in_bottom.all() if half == "bottom" else (found["ypos"] < HALF).all()
    assert (copies["a.tot"] < 0).all() and (copies["num.pix"] < 0).all()
    copies.index = copies.index - 1000
    area = -copies.loc[found.index, "a.tot"]
    assert ((area - found["a.tot"]).abs() <= 0.1 * found["a.tot"]).all()


def split_image_with(extra_top=(), extra_bottom=(), shift_cell=None, bottom_size=None):
    """The split image of split_images(), with extra cells in one half, or one
    cell of the bottom half moved by shift_cell = (index, pixels in x), with
    radius bottom_size if given."""
    cells, _ = synth.grid("circle", 4, 56, seed=3)
    top = list(cells) + [synth.Cell("circle", x, y, 11.0) for x, y in extra_top]
    bottom = []
    for i, c in enumerate(cells):
        moved = shift_cell and i == shift_cell[0]
        dx = shift_cell[1] if moved else 0
        size = bottom_size if moved and bottom_size else c.size
        bottom.append(synth.Cell(c.kind, c.cx + SHIFT[0] + dx, c.cy + HALF + GAP + SHIFT[1], size))
    bottom += [synth.Cell("circle", x, y + HALF + GAP, 11.0) for x, y in extra_bottom]
    shape = (2 * HALF + GAP, HALF)
    fl = synth.fluorescence(shape, top + bottom, background=1500, inside=3000)
    fl[HALF:HALF + GAP, :] = 200
    return len(cells), {"BF_t1.tif": synth.brightfield(shape, top + bottom, seed=1), "FL_t1.tif": fl}


@pytest.mark.parametrize("extra, n_more", [
    (dict(extra_top=[(112, 205)]), 1),
    (dict(extra_bottom=[(112, 205)]), 1),
    (dict(shift_cell=(5, 20)), 0),
    (dict(shift_cell=(5, 16), bottom_size=8.0), 0),
], ids=["only in the top half", "only in the bottom half", "moved in the bottom half",
        "moved and smaller in the bottom half"])
def test_cell_without_a_match_in_the_other_half(run, extra, n_more):
    """Characterization: with "fret bf_bottom_and_top" a cell found in one half
    without a match in the other is copied to the other half, so every cell
    still has its copy (cellID + 1000)."""
    n, images = split_image_with(**extra)
    result = run(images, ["BF_t1.tif"], ["FL_t1.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, fret="bf_bottom_and_top"))
    assert result.returncode == 0, result.log
    ids = set(outputs.read_out_all(result.out_all)["cellID"])
    assert ids == set(range(n + n_more)) | {i + 1000 for i in range(n + n_more)}


@pytest.mark.parametrize("half", ["top", "bottom"])
def test_cell_on_the_split_line_is_not_found(run, half):
    """Characterization: a cell that touches the band between the halves is
    dropped (its contour has a neighbour in the other region): from above, the
    neighbour below it; from below, the neighbour above it."""
    if half == "top":
        n, images = split_image_with(extra_top=[(112, HALF - 4)])
        y = HALF - 4
    else:
        n, images = split_image_with(extra_bottom=[(112, 4)])
        y = HALF + GAP + 4
    result = run(images, ["BF_t1.tif"], ["FL_t1.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, fret="bf_bottom_and_top"))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    assert len(table) == 2 * n
    assert not (((table["xpos"] - 112).abs() < 8) & ((table["ypos"] - y).abs() < 8)).any()


def test_offset_fit_is_skipped_with_three_matches(run):
    """Characterization: the offset between the halves is fitted again from the
    cells that match; with three matches or fewer the fit is skipped and the
    first offset is kept. The cells and their copies are still found."""
    top = [synth.Cell("circle", 40 + 48 * i, 112, 11.0) for i in range(3)]
    bottom = [synth.Cell(c.kind, c.cx + SHIFT[0], c.cy + HALF + GAP + SHIFT[1], c.size) for c in top]
    shape = (2 * HALF + GAP, HALF)
    fl = synth.fluorescence(shape, top + bottom, background=1500, inside=3000)
    fl[HALF:HALF + GAP, :] = 200
    images = {"BF_t1.tif": synth.brightfield(shape, top + bottom, seed=1), "FL_t1.tif": fl}
    result = run(images, ["BF_t1.tif"], ["FL_t1.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, fret="bf_bottom_and_top"))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all).set_index("cellID")
    assert sorted(table.index) == [0, 1, 2, 1000, 1001, 1002]
    for i in range(3):
        assert table.loc[i, "ypos"] > HALF + GAP
        assert table.loc[i + 1000, "ypos"] < HALF
        assert abs(table.loc[i, "xpos"] - table.loc[i + 1000, "xpos"] - SHIFT[0]) <= 1.5


@pytest.mark.parametrize("third", ["nuclear_label", "vacuole_label"])
def test_third_image_marks_the_nucleus_alike_in_both_halves(run, split_images, third):
    """B53: the third image's .out.tif draws the nucleus of a cell and of its copy
    in the other half alike. Until 1.6.0 the copy was marked for every third image
    type, while the half searched only with nuclear_label: with vacuole_label, one
    half showed a disc in every cell and the other none."""
    _, images = split_images
    images = dict(images, **{"TH.tif": images["FL_t1.tif"].copy()})
    result = run(images, ["BF_t1.tif"], ["FL_t1.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, fret="bf_bottom_and_top", third_image=third),
                 text_files={"third.txt": "TH.tif\n"}, extra_args=("-g", "third.txt"))
    assert result.returncode == 0, result.log
    drawn = tifffile.imread(result.workdir / "TH.tif.out.tif")
    middle = HALF + GAP // 2
    top, bottom = drawn[:middle], drawn[middle:]
    # The halves hold the same cells, so they have as many pixels drawn at the
    # brightest value (contours and nucleus marks).
    assert (top == drawn.max()).sum() == (bottom == drawn.max()).sum()
