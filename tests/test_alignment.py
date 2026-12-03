"""Alignment of fluorescence images and of individual cells.

Cell-ID can shift each fluorescence image to compensate for small stage
repositioning errors (``align_fl_to_bf``, ``align_fl_to_first``) and move each
cell's contour to follow cells that moved slightly between the bright-field
and the fluorescence image (``align_individual_cells``).
"""

import pytest

from cellid_testing import outputs, runner, synth

GEOMETRY = ["cellID", "xpos", "ypos", "a.tot", "perim", "maj.axis", "min.axis", "fft.stat"]


@pytest.fixture(scope="module")
def scene():
    cells, shape = synth.grid("circle", 5, 56, seed=11)
    return cells, shape, synth.brightfield(shape, cells, seed=11)


def fluorescence(cells, shape, dx=0, dy=0):
    moved = [synth.Cell(c.kind, c.cx + dx, c.cy + dy, c.size) for c in cells]
    return synth.fluorescence(shape, moved, background=1000, inside=3000)


def parameters(**options):
    return dict(runner.DEFAULT_PARAMETERS, **options)


def measure(run, scene, fl, **options):
    _, _, bf = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"], parameters=parameters(**options))
    assert result.returncode == 0, result.log
    return result, outputs.read_out_all(result.out_all)


@pytest.mark.parametrize("dx, dy", [(0, 0), (2, 1), (3, -2), (-4, 3), (6, 0), (10, 5)])
def test_fluorescence_is_realigned_to_the_bright_field(run, scene, dx, dy):
    cells, shape, _ = scene
    _, reference = measure(run, scene, fluorescence(cells, shape))
    result, aligned = measure(run, scene, fluorescence(cells, shape, dx, dy), align_fl_to_bf=True)
    assert outputs.logged_offsets(result.log) == [(dx, dy)]
    assert (aligned["f.tot"].values == reference["f.tot"].values).all()


def test_large_shifts_are_not_recovered(run, scene):
    """Characterization: align_image() starts at offset (0, 0) and walks
    downhill one pixel at a time, so it finds the nearest local optimum. With
    cells 56 pixels apart, a 20-pixel shift ends at the wrong offset."""
    cells, shape, _ = scene
    result, _ = measure(run, scene, fluorescence(cells, shape, 20, 0), align_fl_to_bf=True)
    assert outputs.logged_offsets(result.log) != [(20, 0)]


def test_later_images_are_aligned_to_the_first(run, scene):
    cells, shape, bf = scene
    images = {
        "BF_t1.tif": bf,
        "BF_t2.tif": bf,
        "FL_t1.tif": fluorescence(cells, shape),
        "FL_t2.tif": fluorescence(cells, shape, 3, -2),
    }
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=parameters(align_fl_to_first=True))
    assert result.returncode == 0, result.log
    assert outputs.logged_offsets(result.log) == [(3, -2)]
    table = outputs.read_out_all(result.out_all)
    first = table[table["t.frame"] == 0].set_index("cellID")["f.tot"]
    second = table[table["t.frame"] == 1].set_index("cellID")["f.tot"]
    assert (second.reindex(first.index) == first).all()


def test_each_cell_is_realigned_individually(run, scene):
    """Each cell moved up to 2 pixels in its own direction between the
    bright-field and the fluorescence image."""
    cells, shape, _ = scene
    _, reference = measure(run, scene, fluorescence(cells, shape))
    shifts = [((i % 5) - 2, (i // 5) % 5 - 2) for i in range(len(cells))]
    moved = [synth.Cell(c.kind, c.cx + dx, c.cy + dy, c.size) for c, (dx, dy) in zip(cells, shifts)]
    fl = synth.fluorescence(shape, moved, background=1000, inside=3000)
    _, aligned = measure(run, scene, fl, align_individual_cells=True)
    assert (aligned["f.tot"].values == reference["f.tot"].values).all()


@pytest.mark.parametrize(
    "option", ["align_fl_to_bf", "align_individual_cells", "align_individual_cells_boundary"]
)
def test_alignment_never_changes_the_geometry(run, scene, option):
    """Alignment moves fluorescence, not cells: contours and shapes are the
    ones found in the bright-field image."""
    cells, shape, _ = scene
    fl = fluorescence(cells, shape, 2, 1)
    _, plain = measure(run, scene, fl)
    _, aligned = measure(run, scene, fl, **{option: True})
    assert aligned[GEOMETRY].equals(plain[GEOMETRY])


# --- Parameter reference: how the alignment parameters are read and what
# --- they do on real images (docs/user/parameters.md, "Alignment").


@pytest.fixture(scope="module")
def real(data_dir):
    """Bright field and both channels of the first time point of the real course."""
    import tifffile

    folder = data_dir / "real"
    return {name: tifffile.imread(folder / f"{name}_Position01_time01.tif") for name in ("BF", "YFP", "CFP")}


def shifted(image, dx, dy):
    """The image with its content moved by (dx, dy) pixels."""
    import numpy as np

    return np.roll(np.roll(image, dy, axis=0), dx, axis=1)


def test_every_fluorescence_image_is_aligned_to_its_bright_field(run, scene):
    """P15: with align_fl_to_bf every fluorescence image is aligned (one
    offset per image), although the log says "first FL files"."""
    cells, shape, bf = scene
    images = {
        "BF_t1.tif": bf,
        "BF_t2.tif": bf,
        "YFP_t1.tif": fluorescence(cells, shape, 2, 1),
        "CFP_t1.tif": fluorescence(cells, shape, -3, 0),
        "YFP_t2.tif": fluorescence(cells, shape, 0, 4),
        "CFP_t2.tif": fluorescence(cells, shape, 1, -1),
    }
    bfs = ["BF_t1.tif", "BF_t1.tif", "BF_t2.tif", "BF_t2.tif"]
    fls = ["YFP_t1.tif", "CFP_t1.tif", "YFP_t2.tif", "CFP_t2.tif"]
    result = run(images, bfs, fls, parameters=parameters(align_fl_to_bf=True))
    assert result.returncode == 0, result.log
    assert outputs.logged_offsets(result.log) == [(2, 1), (-3, 0), (0, 4), (1, -1)]
    assert "Will align first FL files to brightfield." in result.log


@pytest.mark.parametrize("last, offsets", [("align_fl_to_bf", 2), ("align_fl_to_first", 1)])
def test_the_last_alignment_line_wins(run, scene, last, offsets):
    """P16: align_fl_to_bf and align_fl_to_first exclude each other; the line
    written last is used. With two images, aligning to the bright field logs
    two offsets and aligning to the first image only one."""
    cells, shape, bf = scene
    first = "align_fl_to_first" if last == "align_fl_to_bf" else "align_fl_to_bf"
    images = {"BF_t1.tif": bf, "BF_t2.tif": bf,
              "FL_t1.tif": fluorescence(cells, shape), "FL_t2.tif": fluorescence(cells, shape, 2, 0)}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=parameters(**{first: True, last: True}))
    assert result.returncode == 0, result.log
    assert len(outputs.logged_offsets(result.log)) == offsets


def test_the_boundary_variant_switches_on_individual_alignment(run, scene):
    """P16: align_individual_cells_boundary alone is enough."""
    cells, shape, _ = scene
    result, _ = measure(run, scene, fluorescence(cells, shape), align_individual_cells_boundary=True)
    assert "Will wiggle each cell around to re-align with BF using boundary." in result.log


@pytest.mark.parametrize("channel", ["YFP", "CFP"])
@pytest.mark.parametrize("dx, dy", [(3, -2), (6, 4), (-8, 0), (12, 0)])
def test_real_images_are_realigned(run, real, channel, dx, dy):
    """C47: on real images, a shifted fluorescence image is put back exactly
    when aligned to an unshifted copy of itself (align_fl_to_first). Aligned to
    the bright field, YFP is exact and CFP ends one pixel off in each axis, the
    offset it also gets without any shift."""
    fl = real[channel]
    to_first = run({"BF.tif": real["BF"], "FL0.tif": fl, "FL.tif": shifted(fl, dx, dy)},
                   ["BF.tif", "BF.tif"], ["FL0.tif", "FL.tif"], parameters=parameters(align_fl_to_first=True))
    assert outputs.logged_offsets(to_first.log) == [(dx, dy)]
    to_bf = run({"BF.tif": real["BF"], "FL.tif": shifted(fl, dx, dy)}, ["BF.tif"], ["FL.tif"],
                parameters=parameters(align_fl_to_bf=True))
    bias = (0, 0) if channel == "YFP" else (1, -1)
    [(ox, oy)] = outputs.logged_offsets(to_bf.log)
    assert abs(ox - dx - bias[0]) <= 1 and abs(oy - dy - bias[1]) <= 1
    if channel == "YFP":
        assert (ox, oy) == (dx, dy)


def test_align_fl_to_first_undoes_a_stage_drift(run, real):
    """P17: when the stage moves between time points, the bright field and the
    fluorescence move together and the cells are found where they are.
    align_fl_to_first still moves the fluorescence back to the first image, so
    it no longer matches the cells. Plain runs and align_fl_to_bf measure the
    moved cells as before, within 5% (the contours themselves vary a little
    when the image moves, C33)."""
    images = {"BF_t1.tif": real["BF"], "BF_t2.tif": shifted(real["BF"], 5, 0),
              "FL_t1.tif": real["YFP"], "FL_t2.tif": shifted(real["YFP"], 5, 0)}

    def change(**options):
        result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"], parameters=parameters(**options))
        assert result.returncode == 0, result.log
        table = outputs.read_out_all(result.out_all)
        first = table[table["t.frame"] == 0].set_index("cellID")["f.tot"]
        second = table[table["t.frame"] == 1].set_index("cellID")["f.tot"]
        return result, (second.reindex(first.index) / first - 1).abs()

    for options in ({}, {"align_fl_to_bf": True}):
        _, difference = change(**options)
        assert (difference < 0.05).all()
    result, difference = change(align_fl_to_first=True)
    assert outputs.logged_offsets(result.log) == [(5, 0)]
    assert (difference > 0.05).mean() > 0.2


def test_individual_alignment_moves_cells_that_did_not_move(run, real):
    """C48: on a real image where nothing moved, align_individual_cells moves
    each contour to where it gathers the most fluorescence (up to 10 pixels).
    On YFP, where a few cells are much brighter than the rest, dim cells are
    pulled towards bright neighbours: f.tot goes up by more than 10% in
    about one cell in nine. On CFP, more even, it changes by less than 10%."""

    def ratio(channel, **options):
        tables = []
        for opts in ({}, options):
            result = run({"BF.tif": real["BF"], "FL.tif": real[channel]}, ["BF.tif"], ["FL.tif"],
                         parameters=parameters(**opts))
            assert result.returncode == 0, result.log
            tables.append(outputs.read_out_all(result.out_all).set_index("cellID")["f.tot"])
        return tables[1] / tables[0] - 1

    yfp = ratio("YFP", align_individual_cells=True)
    assert (yfp > -0.01).all()
    assert 0.08 < (yfp > 0.10).mean() < 0.15
    assert yfp.max() > 0.5
    cfp = ratio("CFP", align_individual_cells=True)
    assert (cfp.abs() < 0.10).all()


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B25 (docs/behavior.md): align_individual_cells tracks the moved "
    "contours, so cells that did not move get new numbers",
)
@pytest.mark.parametrize("option", ["align_individual_cells", "align_individual_cells_boundary"])
def test_individual_alignment_keeps_cell_numbers(run, real, option):
    """The same images at two time points: every cell should keep its number."""
    images = {"BF_t1.tif": real["BF"], "BF_t2.tif": real["BF"].copy(),
              "FL_t1.tif": real["YFP"], "FL_t2.tif": real["YFP"].copy()}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=parameters(**{option: True}))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    first = set(table[table["t.frame"] == 0].cellID)
    assert set(table[table["t.frame"] == 1].cellID) == first


def test_without_individual_alignment_cell_numbers_are_kept(run, real):
    """Control for B25: the same run without alignment keeps every number."""
    images = {"BF_t1.tif": real["BF"], "BF_t2.tif": real["BF"].copy(),
              "FL_t1.tif": real["YFP"], "FL_t2.tif": real["YFP"].copy()}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"])
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    assert set(table[table["t.frame"] == 1].cellID) == set(table[table["t.frame"] == 0].cellID)
