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
    """The background is one region as large as the image; until 1.5.0 its
    search wrote one place past the end of the stack (B20)."""
    cells, shape, _ = scene
    image = np.full(shape, 100.0)
    for cell in cells:
        image[cell.mask(shape)] = 2000
    image += np.random.default_rng(0).normal(0, 20, shape)
    result = run({"SEG.tif": np.clip(image, 0, 65535).astype(np.uint16),
                  "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="metamorph_deconvolution"))
    assert not result.crashed
    assert result.returncode == 0
    assert "Searching metamorph_deconvolution image for cells" in result.log
    table = outputs.read_out_all(result.out_all)
    real = [row for _, row in match_cells(table, cells, shape) if row is not None]
    assert len(real) == len(cells)


def test_deconvolution_type_drops_cells_cut_by_a_zero_border(run, scene):
    """Characterization: when the border of a deconvolved image is 0, the cells
    that reach that border are removed with it (half-cells); the others are
    found."""
    cells, shape, _ = scene
    image = np.full(shape, 100.0)
    for cell in cells:
        image[cell.mask(shape)] = 2000
    image[synth.Cell("circle", 14, 56, 11.0).mask(shape)] = 2000  # between two rows
    image += np.random.default_rng(0).normal(0, 20, shape)
    image[:10, :] = 0
    image[-10:, :] = 0
    image[:, :10] = 0
    image[:, -10:] = 0
    result = run({"SEG.tif": np.clip(image, 0, 65535).astype(np.uint16),
                  "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="metamorph_deconvolution"),
                 timeout=30)
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    real = [row for _, row in match_cells(table, cells, shape) if row is not None]
    assert len(real) == len(cells) == len(table)
    assert not ((table["xpos"] < 20) & ((table["ypos"] - 56).abs() < 10)).any()


@pytest.mark.parametrize("shape", [(320, 200), (200, 320)], ids=["taller", "wider"])
def test_deconvolution_type_drops_cells_cut_by_the_zero_border_of_a_rectangle(run, shape):
    """B52: the zero border is searched in rings of the image, not of a square of
    side xmax. On a taller image the rows below that square were never walked,
    so a cell cut by the bottom border was kept; on a wider one the search read
    past the image (AddressSanitizer: heap-buffer-overflow)."""
    height, width = shape
    cells = [synth.Cell("circle", x, y, 11.0)
             for x in range(40, width - 30, 56) for y in range(40, height - 30, 56)]
    cut = [synth.Cell("circle", width - 8, 100, 11.0), synth.Cell("circle", 100, height - 8, 11.0)]
    image = np.full(shape, 100.0)
    for cell in cells + cut:
        image[cell.mask(shape)] = 2000
    image += np.random.default_rng(0).normal(0, 20, shape)
    image[:10, :] = 0
    image[-10:, :] = 0
    image[:, :10] = 0
    image[:, -10:] = 0
    result = run({"SEG.tif": np.clip(image, 0, 65535).astype(np.uint16),
                  "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="metamorph_deconvolution"),
                 timeout=30)
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    real = [row for _, row in match_cells(table, cells, shape) if row is not None]
    assert len(real) == len(cells) == len(table)


def test_deconvolution_type_finds_cells_larger_than_1000_pixels(run):
    """Nine cells of about 1500 pixels: no region falls between 150 and 1000
    pixels while the cut is searched, so the cut is the one with most very
    small regions; it used a value never set (B50)."""
    cells, shape = synth.grid("circle", 3, 80, seed=9)
    cells = [synth.Cell("circle", c.cx, c.cy, 22.0) for c in cells]
    image = np.full(shape, 100.0)
    for cell in cells:
        image[cell.mask(shape)] = 2000
    image += np.random.default_rng(0).normal(0, 20, shape)
    result = run({"SEG.tif": np.clip(image, 0, 65535).astype(np.uint16),
                  "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="metamorph_deconvolution"),
                 timeout=30)
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    real = [row for _, row in match_cells(table, cells, shape) if row is not None]
    assert len(real) == len(cells)


def test_deconvolution_type_on_an_image_without_noise_ends(run, scene):
    """Without noise there is no very small region at any cut: the search stops
    past the brightest pixel and the image gives no cells, with a warning. It
    never ended (B47)."""
    cells, shape, _ = scene
    image = np.full(shape, 100, dtype=np.uint16)
    for cell in cells:
        image[cell.mask(shape)] = 2000
    result = run({"SEG.tif": image, "FL.tif": synth.flat(shape, 1000)}, ["SEG.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, image_type="metamorph_deconvolution"),
                 timeout=20)
    assert result.returncode == 0, result.log
    assert "has no very small regions" in result.log
    assert "bright-field image are not finite" not in result.log
    assert len(outputs.read_out_all(result.out_all)) == 0