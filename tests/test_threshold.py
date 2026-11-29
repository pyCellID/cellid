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


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B18 (docs/behavior.md): on a nearly saturated, uniform image the "
    "variance comes out negative and the thresholds are NaN (on Linux, Cell-ID then crashes)",
)
def test_nearly_saturated_uniform_image_gives_finite_thresholds(run):
    image = near_uniform(65000)
    result = segment(run, image, synth.flat(image.shape, 1000))
    cuts = re.search(r"BF-cut-low=(\S+), BF-cut-high=(\S+)", result.log)
    assert not result.crashed
    assert cuts is not None and "nan" not in cuts.group(0).lower()
