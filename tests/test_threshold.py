"""The bright-field threshold: flattening, zero pixels and precision.

For bright-field images, find_cells() first subtracts the best-fitting plane
from the image (flatten_image(), linear in x and y, overwriting it), then
computes the mean and standard deviation that set the two thresholds
(calculate_cut()).
"""

import re

import numpy as np
import pytest

from cellid_testing import outputs, synth
from cellid_testing.matching import match_cells


@pytest.fixture(scope="module")
def reference():
    bf, fl, _ = synth.reference_images()
    return bf.astype(float), fl


def segment(run, bf, fl):
    result = run({"BF.tif": np.clip(bf, 0, 65535).astype(np.uint16), "FL.tif": fl},
                 ["BF.tif"], ["FL.tif"])
    return result


def ramp(shape, amplitude_x, amplitude_y=0.0):
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    return (amplitude_x * (xx / (shape[1] - 1) - 0.5)
            + amplitude_y * (yy / (shape[0] - 1) - 0.5))


@pytest.mark.parametrize("ax, ay", [(6000, 0), (3000, 3000), (16000, 0)])
def test_linear_illumination_gradients_are_removed(run, reference, ax, ay):
    """An illumination gradient of up to +-8000 levels across the image does
    not change a single cell: the plane is subtracted before the threshold."""
    bf, fl = reference
    plain = segment(run, bf, fl)
    graded = segment(run, bf + ramp(bf.shape, ax, ay), fl)
    a = outputs.read_out_all(plain.out_all)
    b = outputs.read_out_all(graded.out_all)
    assert b[["xpos", "ypos", "a.tot"]].equals(a[["xpos", "ypos", "a.tot"]])
    assert outputs.threshold_stats(graded.log)[1] == pytest.approx(
        outputs.threshold_stats(plain.log)[1], rel=0.01)


def test_zero_pixels_are_changed_by_the_flattening(run, reference):
    """calculate_cut() skips pixels <= 0.1, but it runs after the flattening,
    which shifts every pixel: a row of zeros is no longer zero and is counted.
    This is why the threshold of real images differs from the raw image's
    statistics (Q01)."""
    bf, fl = reference
    zeroed = bf.copy()
    zeroed[0, :] = 0
    result = segment(run, zeroed, fl)
    used = float(re.search(r"mean, sig and scale \(before scaling\): \S+, \S+, (\S+)",
                           result.log).group(1))
    assert used == zeroed.size  # no pixel is skipped


def near_uniform(level):
    rng = np.random.default_rng(0)
    return np.clip(np.round(level + rng.normal(0, 1, (200, 200))), 0, 65535)


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B08 (docs/behavior.md): squares are computed in float, so the SD of "
    "bright, nearly uniform images is wrong (3.4 instead of 1.0 at 36000)",
)
@pytest.mark.parametrize("level", [36000, 60000])
def test_sd_of_a_bright_nearly_uniform_image(run, level):
    image = near_uniform(level)
    result = segment(run, image, synth.flat(image.shape, 1000))
    _, sd = outputs.threshold_stats(result.log)
    assert sd == pytest.approx(image.std(), rel=0.05)


@pytest.mark.parametrize("image", [near_uniform(65000), np.zeros((200, 200))],
                         ids=["very-bright-uniform", "black"])
def test_image_without_finite_thresholds_is_skipped_with_a_warning(run, image):
    """B18: on a very bright, nearly uniform image the variance comes out
    negative (B08), and on a black one there are no pixels to average: the
    thresholds are NaN. The image gives no cells and the run goes on; since
    1.5.1 the log says so. Until 1.5.0 the very bright image crashed Cell-ID,
    through B20."""
    result = segment(run, image, synth.flat(image.shape, 1000))
    cuts = re.search(r"BF-cut-low=(\S+), BF-cut-high=(\S+)", result.log)
    assert not result.crashed
    assert result.returncode == 0
    assert cuts is not None and "nan" in cuts.group(0).lower()
    assert "the thresholds of this bright-field image are not finite" in result.log
    assert len(outputs.read_out_all(result.out_all)) == 0


SATURATED = 65535


@pytest.fixture(scope="module")
def reference_cells():
    """The reference images with their 25 cells (the ``reference`` fixture of
    this module keeps only the images)."""
    bf, fl, cells = synth.reference_images()
    return {"bf": bf, "fl": fl, "cells": cells}


def run_reference(run, reference_cells, bf):
    result = run({"BF.tif": bf, "FL.tif": reference_cells["fl"]}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    pairs = match_cells(table, reference_cells["cells"], bf.shape)
    return table, pairs


def test_scattered_saturated_pixels_leave_the_cells_as_they_are(run, reference_cells):
    """C100: 100 saturated pixels (0.13% of the image), scattered at random,
    move the thresholds a little (they raise the mean and the SD); every cell
    is found, nothing else is, and the areas stay within 1%."""
    bf = reference_cells["bf"].astype(np.uint16)
    _, before = run_reference(run, reference_cells, bf)
    spotted = bf.copy()
    spotted.flat[np.random.default_rng(1).choice(bf.size, 100, replace=False)] = SATURATED
    table, after = run_reference(run, reference_cells, spotted)
    assert len(table) == len(reference_cells["cells"])
    for (_, old), (_, new) in zip(before, after):
        assert new is not None
        assert abs(new["a.tot"] - old["a.tot"]) <= 0.01 * old["a.tot"]


@pytest.mark.parametrize("radius, found", [(3, False), (8, True)])
def test_saturated_region_of_cell_size_is_found_as_a_cell(run, reference_cells, radius, found):
    """C100: a saturated region (an artifact: debris, an aggregate) in a gap
    between cells is found as one more round cell when it has at least
    min_pixels_per_cell pixels (75), although it has no dark ring; a smaller
    one is dropped. The real cells do not change."""
    bf = reference_cells["bf"].astype(np.uint16)
    _, before = run_reference(run, reference_cells, bf)
    yy, xx = np.mgrid[0 : bf.shape[0], 0 : bf.shape[1]]
    spot = np.hypot(xx - 224, yy - 224) <= radius  # a gap between the cells
    spotted = bf.copy()
    spotted[spot] = SATURATED
    table, after = run_reference(run, reference_cells, spotted)
    assert len(table) == len(reference_cells["cells"]) + int(found)
    for (_, old), (_, new) in zip(before, after):
        assert new is not None and new["a.tot"] == old["a.tot"]
    if found:
        artifact = table[(table["xpos"] == 224) & (table["ypos"] == 224)]
        assert len(artifact) == 1
        assert artifact["fft.stat"].iloc[0] < 0.05  # as round as a real cell (C34)
