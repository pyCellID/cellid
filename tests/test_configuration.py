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


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B44 (docs/behavior.md): with image_type hexagonal_grid, find_cells() "
    "crashes unless the image is square with a side that is a power of 2",
)
def test_hexagonal_grid_does_not_crash(run):
    bf, fl = one_image()
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="hexagonal_grid"))
    assert not result.crashed, result.log


def test_third_list_without_its_type(run):
    log = configured(run, ("-g", "third.txt"), {"third.txt": "TH.tif\n"})
    assert "Unknown third image type, ignoring third images." in log
