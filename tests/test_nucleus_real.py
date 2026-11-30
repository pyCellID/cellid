"""The nucleus on real images, with a histone marker as reference
(tests/data/nucleus)."""

import numpy as np
import pytest
import tifffile

from cellid_testing import outputs, runner

BF, HISTONE, STE12, PRM1 = (f"{c}_Position01_time01.tif" for c in ("BF", "CFP", "YFP", "RFP"))
NUCLEAR_LABEL = dict(runner.DEFAULT_PARAMETERS, third_image="nuclear_label")


@pytest.fixture(scope="module")
def images(data_dir):
    return {p.name: tifffile.imread(p) for p in (data_dir / "nucleus").glob("*.tif")}


@pytest.fixture(scope="module")
def own_channel(cell_binary, tmp_path_factory, images):
    """Nucleus searched in each channel's own image."""
    result = runner.run_cellid(cell_binary, tmp_path_factory.mktemp("own"), images,
                               [BF] * 3, [HISTONE, STE12, PRM1], extra_args=("-t",))
    assert result.returncode == 0, result.log
    return result


def histone_centres(result, histone):
    """Centre of each nucleus from the histone image, computed independently of
    Cell-ID: weighted centre of the brightest 10% of each cell's pixels."""
    masks = outputs.read_masks(result.masks)
    interior = masks[(masks["pixtype"] == "i") & (masks["flag"] == 0)]
    centres = {}
    for cell, pixels in interior.groupby("cellID"):
        values = histone[pixels["y"].to_numpy(), pixels["x"].to_numpy()].astype(float)
        weight = np.clip(values - np.percentile(values, 90), 0, None)
        if weight.sum() > 0:
            centres[cell] = (np.average(pixels["x"], weights=weight),
                             np.average(pixels["y"], weights=weight))
    return centres


def distances(result, flag, centres):
    table = outputs.read_out_all(result.out_all)
    table = table[table["flag"] == flag].set_index("cellID")
    return np.array([np.hypot(table.loc[c, "xpos.nucl"] - x, table.loc[c, "ypos.nucl"] - y)
                     for c, (x, y) in centres.items()])


def test_nucleus_on_the_histone_is_at_its_centre(own_channel, images):
    """On a nuclear marker the nucleus is found within a pixel of its centre
    (median 0.7 pixels; 91% of the 67 cells within 3 pixels)."""
    d = distances(own_channel, 0, histone_centres(own_channel, images[HISTONE]))
    assert np.median(d) < 1.0
    assert np.mean(d <= 3) >= 0.85


def test_nucleus_on_a_non_nuclear_channel_is_misplaced(own_channel, images):
    """Characterization: searched in a channel that is not nuclear (Prm1-mCherry),
    the 'nucleus' lands anywhere in the cell (median 6.7 pixels from the histone)."""
    d = distances(own_channel, 2, histone_centres(own_channel, images[HISTONE]))
    assert np.median(d) > 3.0


def test_histone_as_third_image_places_the_nucleus_for_every_channel(
        cell_binary, tmp_path_factory, images, own_channel):
    result = runner.run_cellid(cell_binary, tmp_path_factory.mktemp("third"), images,
                               [BF] * 2, [STE12, PRM1], parameters=NUCLEAR_LABEL,
                               text_files={"third.txt": f"{HISTONE}\n{HISTONE}\n"},
                               extra_args=("-g", "third.txt"))
    assert result.returncode == 0, result.log
    reference = outputs.read_out_all(own_channel.out_all)
    reference = reference[reference["flag"] == 0].set_index("cellID")
    table = outputs.read_out_all(result.out_all)
    for flag in (0, 1):
        channel = table[table["flag"] == flag].set_index("cellID")
        assert (channel["xpos.nucl"] == reference["xpos.nucl"]).all()
        assert (channel["ypos.nucl"] == reference["ypos.nucl"]).all()


def test_third_image_list_shorter_than_the_fluorescence_list_fails(
        cell_binary, tmp_path_factory, images):
    """B19: the third-image list needs one line per fluorescence image. With
    fewer, Cell-ID stops with exit code 4 and the message "Couldn't open (null)
    file", which does not say what is wrong."""
    result = runner.run_cellid(cell_binary, tmp_path_factory.mktemp("short"), images,
                               [BF] * 2, [STE12, PRM1], parameters=NUCLEAR_LABEL,
                               text_files={"third.txt": f"{HISTONE}\n"},
                               extra_args=("-g", "third.txt"))
    assert result.returncode == 4
    assert "(null)" in result.log
