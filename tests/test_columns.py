"""What the shape, volume and local-background columns of out_all measure,
on synthetic cells of known size (docs/user/outputs.md, "Columns of out_all").

Sizes are compared with the radius of a circle of the same area as the cell,
sqrt(a.tot / pi), because the contour includes about half of the dark ring
(C22)."""

import numpy as np
import pytest
import tifffile

from cellid_testing import outputs, runner, synth

PARAMETERS = dict(runner.DEFAULT_PARAMETERS, max_pixels_per_cell=5000)


def measure(run, cells, shape, seed):
    bf = synth.brightfield(shape, cells, seed=seed)
    fl = synth.fluorescence(shape, cells, background=1000, inside=3000)
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"], parameters=PARAMETERS)
    assert result.returncode == 0, result.log
    return outputs.read_out_all(result.out_all)


@pytest.fixture(params=[8, 11, 15, 20])
def round_cells(request, run):
    radius = request.param
    cells, shape = synth.grid("circle", 3, 5 * radius + 10, size=float(radius), seed=3)
    table = measure(run, cells, shape, 3)
    assert len(table) == 9
    return table, np.sqrt(table["a.tot"] / np.pi)


@pytest.fixture
def elongated_cells(run):
    cells, shape = synth.grid("ellipse", 3, 70, size=13.0, angles_deg=(0, 45, 90), seed=4)
    table = measure(run, cells, shape, 4)
    assert len(table) == 9
    return table


def test_axes_are_full_lengths(round_cells):
    """C35: maj.axis and min.axis are diameters, not radii."""
    table, radius = round_cells
    assert ((table["maj.axis"] / (2 * radius)).between(0.97, 1.03)).all()
    assert ((table["min.axis"] / (2 * radius)).between(0.93, 1.01)).all()


def test_volumes_of_round_cells(round_cells):
    """C36: on round cells, con.vol is within 3% of the volume of a sphere of
    the same radius, sphere.vol 1-8% above it and rot.vol 5-12% below it;
    a.surf is within about 11% of its surface. All in pixel units."""
    table, radius = round_cells
    volume = 4 / 3 * np.pi * radius**3
    surface = 4 * np.pi * radius**2
    assert ((table["con.vol"] / volume).between(0.97, 1.03)).all()
    assert ((table["sphere.vol"] / volume).between(1.0, 1.09)).all()
    assert ((table["rot.vol"] / volume).between(0.87, 0.96)).all()
    assert ((table["a.surf"] / surface).between(0.88, 1.12)).all()


def test_volumes_of_elongated_cells(elongated_cells):
    """C36: on 2:1 ellipses, rot.vol is within 7% of the prolate spheroid with
    the same axes; con.vol overestimates it by 20-40% and sphere.vol by 8-25%."""
    table = elongated_cells
    a, b = table["maj.axis"] / 2, table["min.axis"] / 2
    spheroid = 4 / 3 * np.pi * a * b * b
    assert ((table["rot.vol"] / spheroid).between(0.93, 1.07)).all()
    assert ((table["con.vol"] / spheroid).between(1.2, 1.4)).all()
    assert ((table["sphere.vol"] / spheroid).between(1.08, 1.25)).all()


def test_local_background_of_isolated_cells(round_cells):
    """C37: f.local.bg is the mean fluorescence on a line 5 pixels outside the
    contour and f.local2.bg on a line half the minor axis outside; a.local and
    a.local2 count the pixels of each line, a.local.bg and a.local2.bg those
    outside every cell. Isolated cells: every pixel counts, and the value is
    the background (1000)."""
    table, _ = round_cells
    assert (table["f.local.bg"] == 1000).all() and (table["f.local2.bg"] == 1000).all()
    assert (table["a.local.bg"] == table["a.local"]).all()
    assert (table["a.local2.bg"] == table["a.local2"]).all()


def test_local_background_skips_neighbouring_cells(run):
    """C37: where the line crosses a neighbour, its pixels are left out, so
    the local background stays the background."""
    cells = [synth.Cell("circle", 40, 40, 11.0), synth.Cell("circle", 70, 40, 11.0)]
    bf = synth.brightfield((80, 110), cells, seed=7)
    fl = synth.fluorescence((80, 110), cells, background=1000, inside=3000)
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    assert len(table) == 2
    assert (table["a.local.bg"] < table["a.local"]).all()
    assert (table["f.local.bg"] == 1000).all()


def test_num_pix_and_a_tot_agree_on_real_cells(run, data_dir):
    """C38: num.pix counts the pixels of the cell and a.tot those summed in
    f.tot (inside the image); since cells touching the edge are discarded
    (C13), both are equal in all 97 real cells."""
    folder = data_dir / "real"
    images = {"BF.tif": tifffile.imread(folder / "BF_Position01_time01.tif"),
              "FL.tif": tifffile.imread(folder / "YFP_Position01_time01.tif")}
    result = run(images, ["BF.tif"], ["FL.tif"])
    table = outputs.read_out_all(result.out_all)
    assert len(table) == 97
    assert (table["a.tot"] == table["num.pix"]).all()
