"""How Cell-ID settles and prints the configuration of a run
(settle_configuration() in src/cell.c): the image type, the side of a FRET
image, the third image.

Characterization tests: they pin down the log of today, before and after the
code was moved out of main() (docs/developer/reorganization.md, stage 3).
They look only at the configuration printed before any image is read.
"""

import pytest

from cellid_testing import runner, synth


def one_image():
    cells, shape = synth.grid("circle", 2, 56, seed=8)
    return synth.brightfield(shape, cells, seed=8), synth.flat(shape, 1000)


def configured(run, extra_args=(), text_files=None, **parameters):
    bf, fl = one_image()
    images = {"BF.tif": bf, "FL.tif": fl, "TH.tif": fl}
    return run(images, ["BF.tif"], ["FL.tif"],
               parameters=dict(runner.DEFAULT_PARAMETERS, **parameters),
               text_files=text_files, extra_args=extra_args).log


@pytest.mark.parametrize("fret, line", [
    ("bf_top_only", "Cells on top part of BF image only."),
    ("bf_bottom_only", "Cells on bottom part of BF image only."),
    ("bf_bottom_and_top", "Cells on bottom and top part of BF image."),
])
def test_side_of_a_fret_image(run, fret, line):
    log = configured(run, fret=fret)
    assert "Searching a split FRET image." in log
    assert line in log


def test_nucleus_side_of_a_fret_image(run):
    log = configured(run, fret="nuclear_bottom")
    assert "Using bottom part of nuclear-image for nucleus." in log


def test_nucleus_side_defaults_to_the_top_even_with_a_third_image(run):
    """Q09: the default side depends on third_image_type, which is settled
    later in the same function, so it is always the top."""
    log = configured(run, ("-g", "third.txt"), {"third.txt": "TH.tif\n"},
                     fret="bf_bottom_and_top", third_image="nuclear_label")
    assert "Using top part of nuclear-image for nucleus." in log


def test_hexagonal_grid(run):
    log = configured(run, image_type="hexagonal_grid")
    assert "Searching hexagonal_grid image type for cells." in log


@pytest.mark.parametrize("shape", [(112, 112), (128, 64)])
def test_hexagonal_grid_needs_a_square_image_with_a_power_of_2_side(run, shape):
    """B44: its Fourier transform needs a square image whose side is a power of
    2. Any other image stops Cell-ID with exit code 6; it crashed."""
    bf = synth.brightfield(shape, [synth.Cell("circle", 32, 32, 10.0)], seed=8)
    result = run({"BF.tif": bf, "FL.tif": synth.flat(shape, 1000)}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="hexagonal_grid"))
    assert result.returncode == 6, result.log
    assert "needs a square image whose side is a" in result.log


def test_hexagonal_grid_runs_on_a_square_image_with_a_power_of_2_side(run):
    """Characterization: on a 64 x 64 image it calculates its cut and ends with
    0. These cells are not a hexagonal grid, so it finds none."""
    grid, shape = synth.grid("circle", 2, 32, seed=8)
    bf, fl = synth.brightfield(shape, grid, seed=8), synth.flat(shape, 1000)
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="hexagonal_grid"))
    assert shape == (64, 64)
    assert result.returncode == 0, result.log
    assert "Cut=" in result.log


def test_cut_max_and_min_are_printed_only_for_the_hexagonal_grid(run):
    """B39: max1 and min1 are set only by the hexagonal grid; the log printed
    them for every image type, whatever was in memory."""
    grid, shape = synth.grid("circle", 2, 32, seed=8)
    bf, fl = synth.brightfield(shape, grid, seed=8), synth.flat(shape, 1000)
    logs = {}
    for image_type in ("brightfield", "hexagonal_grid"):
        result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                     parameters=dict(runner.DEFAULT_PARAMETERS, image_type=image_type))
        assert result.returncode == 0, result.log
        logs[image_type] = result.log
    assert "Cut-max=" not in logs["brightfield"]
    assert "Cut-max=" in logs["hexagonal_grid"]


def test_third_list_without_its_type(run):
    log = configured(run, ("-g", "third.txt"), {"third.txt": "TH.tif\n"})
    assert "Unknown third image type, ignoring third images." in log
