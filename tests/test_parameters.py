"""How the main parameters change the results.

Each test varies one parameter (or one pair) and records where its effect
starts. They document the parameters' real meaning and give the reference
points for a future method to explore parameters.
"""

import numpy as np
import pytest
import tifffile

from cellid_testing import outputs, runner, synth
from cellid_testing.matching import match_cells


def parameters(**options):
    return dict(runner.DEFAULT_PARAMETERS, **options)


def disc_area(radius):
    yy, xx = np.mgrid[-radius : radius + 1, -radius : radius + 1]
    return int((xx**2 + yy**2 <= radius**2).sum())


# --- tracking_comparison ---------------------------------------------------

TRACK_SHAPE = (240, 320)
TRACK_CELLS = [synth.Cell("circle", x, y, 11.0) for y in (60, 170) for x in (60, 160, 260)]


def two_time_points(run, first, second, **options):
    fl = synth.flat(TRACK_SHAPE, 1000)
    images = {"BF_t1.tif": synth.brightfield(TRACK_SHAPE, first, seed=1),
              "BF_t2.tif": synth.brightfield(TRACK_SHAPE, second, seed=2),
              "FL_t1.tif": fl, "FL_t2.tif": fl}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=parameters(**options))
    assert result.returncode == 0, result.log
    return outputs.read_out_all(result.out_all)


def id_at(table, frame, x, y):
    rows = table[(table["t.frame"] == frame) & ((table["xpos"] - x).abs() <= 2)
                 & ((table["ypos"] - y).abs() <= 2)]
    return set(rows["cellID"])


def test_drift_of_the_whole_field_is_compensated(run):
    """Before matching cells, Cell-ID finds the offset that best overlaps the
    whole image with the previous one: a drift of 30 pixels (more than a cell
    diameter) keeps every number."""
    moved = [synth.Cell(c.kind, c.cx + 30, c.cy, c.size) for c in TRACK_CELLS[:3]]
    moved += [synth.Cell(c.kind, c.cx + 30, c.cy, c.size) for c in TRACK_CELLS[3:]]
    table = two_time_points(run, TRACK_CELLS[:5], moved[:5])
    first = table[table["t.frame"] == 0].sort_values("xpos")
    second = table[table["t.frame"] == 1].sort_values("xpos")
    assert set(first["cellID"]) == set(second["cellID"])


@pytest.mark.parametrize(
    "threshold, kept, lost", [(0.2, 12, 14), (0.5, 6, 8)],
)
def test_tracking_comparison_is_the_minimum_overlap(run, threshold, kept, lost):
    """A cell that moves on its own keeps its number while the overlap with its
    previous contour (intersection over union) is at least tracking_comparison.
    For cells 25 pixels wide: 0.2 tolerates 12 pixels, 0.5 tolerates 6."""
    for shift, expected in ((kept, True), (lost, False)):
        second = [synth.Cell(c.kind, c.cx + (shift if i == 4 else 0), c.cy, c.size)
                  for i, c in enumerate(TRACK_CELLS)]
        table = two_time_points(run, TRACK_CELLS, second, tracking_comparison=threshold)
        before = id_at(table, 0, 160, 170)
        after = id_at(table, 1, 160 + shift, 170)
        assert (before == after) is expected, shift


# --- background_reject_factor ----------------------------------------------

@pytest.fixture(scope="module")
def real_first_frame(data_dir):
    real = data_dir / "real"
    return (tifffile.imread(real / "BF_Position01_time01.tif"),
            tifffile.imread(real / "YFP_Position01_time01.tif"))


def count_cells(run, bf, fl, **options):
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=parameters(**options))
    if not result.out_all.exists():
        return 0
    return len(outputs.read_out_all(result.out_all))


def test_background_reject_factor_on_real_images(run, real_first_frame):
    """Characterization on the real crop: 0.75 finds 97 cells; 2.0 finds 58;
    3.0 (Cell-ID's own default, used when the name is misspelt, B04) only 4."""
    bf, fl = real_first_frame
    counts = {f: count_cells(run, bf, fl, background_reject_factor=f) for f in (0.75, 2.0, 3.0)}
    assert counts[0.75] == 97
    assert counts[2.0] < counts[0.75]
    assert counts[3.0] < 10


# --- max_dist_over_waist and max_split_over_minor ---------------------------

class Doublet:
    """Two equal circles fused into one region, with a neck between them."""

    def __init__(self, distance):
        self.parts = (synth.Cell("circle", 50, 40, 11.0), synth.Cell("circle", 50 + distance, 40, 11.0))

    def mask(self, shape):
        return self.parts[0].mask(shape) | self.parts[1].mask(shape)


def doublet_cells(run, distance, **options):
    shape = (80, 120)
    images = {"BF.tif": synth.brightfield(shape, [Doublet(distance)], seed=5),
              "FL.tif": synth.flat(shape, 1000)}
    result = run(images, ["BF.tif"], ["FL.tif"], parameters=parameters(**options))
    return len(outputs.read_out_all(result.out_all))


def test_fused_doublets_are_not_split_with_the_usual_parameters(run):
    """Characterization: with max_dist_over_waist 8 and max_split_over_minor 0.5,
    two fused circles are kept as one cell even with a deep neck (9 pixels
    wide for 22-pixel circles). Cells are separated by the dark ring between
    them, not by the split."""
    assert doublet_cells(run, 20) == 1


def test_fused_doublets_split_with_permissive_parameters(run):
    """Both conditions must allow the split: a pinch ratio above
    max_dist_over_waist (5.3 here) and a cut shorter than max_split_over_minor
    times the minor axis of each half (12 / 23 = 0.52 here)."""
    assert doublet_cells(run, 20, max_dist_over_waist=4, max_split_over_minor=1.0) == 2
    assert doublet_cells(run, 20, max_dist_over_waist=4, max_split_over_minor=0.5) == 1
    assert doublet_cells(run, 20, max_dist_over_waist=6, max_split_over_minor=1.0) == 1


# --- nucleus radii and position ---------------------------------------------

@pytest.fixture(scope="module")
def nucleus_scene():
    cells, shape = synth.grid("circle", 3, 56, seed=31)
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    fl = synth.fluorescence(shape, cells, background=1000, inside=2000).astype(float)
    for c in cells:
        fl[(xx - round(c.cx) - 4) ** 2 + (yy - round(c.cy) - 3) ** 2 <= 2] = 6000
    return cells, shape, synth.brightfield(shape, cells, seed=31), fl.astype(np.uint16)


def nucleus_table(run, scene, **options):
    _, _, bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=parameters(**options))
    return outputs.read_out_all(result.out_all)


def test_default_nucleus_radii(run, nucleus_scene):
    """a.nucl1 to a.nucl6 are discs of radius 2 to 7 around the nucleus, cut
    by the cell's contour (here the 7-pixel disc loses 4 pixels); a.nucl is
    the 4-pixel disc."""
    table = nucleus_table(run, nucleus_scene)
    row = table.iloc[0]
    assert [row[f"a.nucl{i}"] for i in range(1, 6)] == [disc_area(r) for r in range(2, 7)]
    assert disc_area(6) < row["a.nucl6"] <= disc_area(7)
    assert row["a.nucl"] == disc_area(4)


def test_nucleus_radii_are_configurable(run, nucleus_scene):
    radii = {f"nucleus_radius_{i}": i for i in range(1, 7)}
    table = nucleus_table(run, nucleus_scene, **radii)
    assert [table[f"a.nucl{i}"].iloc[0] for i in range(1, 7)] == [disc_area(r) for r in range(1, 7)]


def test_nucleus_can_be_forced_to_the_cell_centre(run, nucleus_scene):
    table = nucleus_table(run, nucleus_scene, force_nucleus_in_center=True)
    assert (table["xpos.nucl"] == table["xpos"]).all()
    assert (table["ypos.nucl"] == table["ypos"]).all()


# --- cell size limits --------------------------------------------------------

@pytest.mark.parametrize("minimum, maximum, expected", [(75, 2000, 9), (75, 400, 0), (450, 2000, 0)])
def test_size_limits_apply_to_num_pix(run, nucleus_scene, minimum, maximum, expected):
    """The size limits compare num.pix (430-435 pixels here, equal to a.tot)."""
    _, _, bf, fl = nucleus_scene
    assert count_cells(run, bf, fl, min_pixels_per_cell=minimum, max_pixels_per_cell=maximum) == expected


# --- size limits and magnification ------------------------------------------

def test_default_size_limit_drops_cells_imaged_at_high_magnification(run):
    """Characterization (P08): cells 60 pixels across (about 2800 pixels in
    area, as yeast at 63x) exceed the default max_pixels_per_cell 2000 and are
    all dropped without warning; with 8000 they are found."""
    cells, shape = synth.grid("circle", 3, 120, size=30.0, seed=2)
    images = {"BF.tif": synth.brightfield(shape, cells, seed=2), "FL.tif": synth.flat(shape, 1000)}

    def found(**options):
        result = run(images, ["BF.tif"], ["FL.tif"], parameters=parameters(**options))
        assert result.returncode == 0, result.log
        return len(outputs.read_out_all(result.out_all))

    assert found() == 0
    assert found(max_pixels_per_cell=8000) == len(cells)
