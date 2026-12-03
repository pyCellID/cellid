"""Image types other than bright field: confocal transmission and MetaMorph
deconvolution, on synthetic images."""

import numpy as np
import pytest

from cellid_testing import outputs, runner, synth
from cellid_testing.matching import match_cells


@pytest.fixture(scope="module")
def scene():
    cells, shape = synth.grid("circle", 5, 56, seed=9)
    return cells, shape, synth.brightfield(shape, cells, seed=9).astype(float)


def found(run, scene, image, image_type):
    cells, shape, _ = scene
    result = run({"SEG.tif": np.clip(image, 0, 65535).astype(np.uint16),
                  "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type=image_type))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    real = [row for _, row in match_cells(table, cells, shape) if row is not None]
    return table, real, result.log


def test_confocal_transmission_is_bright_field_without_flattening(run, scene):
    """With even illumination both types find the same cells; with a gradient of
    +-8000 levels, bright field (flattened, C17) still finds the 25 cells and
    confocal transmission does not."""
    cells, shape, bf = scene
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    gradient = 16000 * (xx / (shape[1] - 1) - 0.5)
    even_bf, _, _ = found(run, scene, bf, "brightfield")
    even_confocal, _, _ = found(run, scene, bf, "confocal_transmission")
    assert even_confocal[["xpos", "ypos"]].equals(even_bf[["xpos", "ypos"]])
    _, bf_cells, _ = found(run, scene, bf + gradient, "brightfield")
    _, confocal_cells, _ = found(run, scene, bf + gradient, "confocal_transmission")
    assert len(bf_cells) == len(cells)
    assert len(confocal_cells) < len(cells)


def test_deconvolution_type_finds_bright_cells_on_a_dark_background(run, scene):
    """Known bug B20: in this mode the region search writes past the end of its
    stack. Depending on the system and the build, Cell-ID then runs normally,
    aborts ("double free or corruption") or is stopped by the sanitizers. Where
    it runs, it finds the cells."""
    cells, shape, _ = scene
    image = np.full(shape, 100.0)
    for cell in cells:
        image[cell.mask(shape)] = 2000
    image += np.random.default_rng(0).normal(0, 20, shape)
    result = run({"SEG.tif": np.clip(image, 0, 65535).astype(np.uint16),
                  "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="metamorph_deconvolution"))
    if result.crashed or result.returncode != 0:
        pytest.xfail("Known bug B20 (docs/behavior.md): the region search overflows its "
                     "stack in metamorph_deconvolution mode")
    assert "Searching metamorph_deconvolution image for cells" in result.log
    table = outputs.read_out_all(result.out_all)
    real = [row for _, row in match_cells(table, cells, shape) if row is not None]
    assert len(real) == len(cells)
