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


# --- the nucleus parameters --------------------------------------------------

DEFAULTS = runner.DEFAULT_PARAMETERS


def own_run(cell_binary, tmp_path_factory, images, name, channel=HISTONE, **options):
    result = runner.run_cellid(cell_binary, tmp_path_factory.mktemp(name), images, [BF], [channel],
                               parameters=dict(DEFAULTS, **options))
    assert result.returncode == 0, result.log
    return outputs.read_out_all(result.out_all), result.log


def same_position(a, b):
    return ((a["xpos.nucl"].to_numpy() == b["xpos.nucl"].to_numpy())
            & (a["ypos.nucl"].to_numpy() == b["ypos.nucl"].to_numpy()))


def test_radii_are_reported_in_the_log(cell_binary, tmp_path_factory, images):
    _, log = own_run(cell_binary, tmp_path_factory, images, "log", nucleus_radius_2=8)
    assert "Using nucleus radii 2 8 4 5 6 7 px." in log


def test_the_nucleus_is_searched_with_the_first_radius(cell_binary, tmp_path_factory, images):
    """P13: the position comes from the disc of nucleus_radius_1. Changing the
    other radii does not move it; changing the first one does."""
    base, _ = own_run(cell_binary, tmp_path_factory, images, "base")
    others, _ = own_run(cell_binary, tmp_path_factory, images, "others",
                        nucleus_radius_2=7, nucleus_radius_3=1)
    first, _ = own_run(cell_binary, tmp_path_factory, images, "first", nucleus_radius_1=5)
    assert same_position(base, others).all()
    assert not same_position(base, first).all()


def test_f_nucl_is_the_disc_of_the_third_radius(cell_binary, tmp_path_factory, images):
    """f.nucl and a.nucl are the disc of nucleus_radius_3 (4 pixels by default)."""
    table, _ = own_run(cell_binary, tmp_path_factory, images, "third", nucleus_radius_3=6)
    assert (table["a.nucl"] == table["a.nucl3"]).all()
    assert (table["f.nucl"] == table["f.nucl3"]).all()


def test_a_radius_of_zero_is_the_whole_cell(cell_binary, tmp_path_factory, images):
    table, _ = own_run(cell_binary, tmp_path_factory, images, "zero", nucleus_radius_6=0)
    assert (table["a.nucl6"] == table["a.tot"]).all()
    assert (table["f.nucl6"] == table["f.tot"]).all()


def third_run(cell_binary, tmp_path_factory, images, name, **options):
    result = runner.run_cellid(cell_binary, tmp_path_factory.mktemp(name), images, [BF], [STE12],
                               parameters=dict(DEFAULTS, **options),
                               text_files={"third.txt": f"{HISTONE}\n"},
                               extra_args=("-g", "third.txt"))
    assert result.returncode == 0, result.log
    return outputs.read_out_all(result.out_all), result.log


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B24 (docs/behavior.md): with a third image, force_nucleus_in_center is "
    "ignored without a message and the nucleus is searched in the third image",
)
def test_force_nucleus_in_center_applies_with_a_third_image(cell_binary, tmp_path_factory, images):
    table, _ = third_run(cell_binary, tmp_path_factory, images, "force",
                         third_image="nuclear_label", force_nucleus_in_center=True)
    assert ((table["xpos.nucl"] == table["xpos"]) & (table["ypos.nucl"] == table["ypos"])).all()


def test_unknown_third_image_type_is_ignored_with_a_message(cell_binary, tmp_path_factory, images):
    """P14: third_image must contain "nuclear" or "vacuole"; anything else
    prints a message and the third images are not used."""
    labelled, _ = third_run(cell_binary, tmp_path_factory, images, "known",
                            third_image="nuclear_label")
    unknown, log = third_run(cell_binary, tmp_path_factory, images, "unknown",
                             third_image="histone")
    alone, _ = own_run(cell_binary, tmp_path_factory, images, "alone", channel=STE12)
    assert "Unknown third image type, ignoring third images." in log
    assert same_position(unknown, alone).all()
    assert not same_position(unknown, labelled).all()


def test_vacuole_label_does_not_exclude_pixels(cell_binary, tmp_path_factory, images):
    """C55 (Q04): with vacuole_label the third image is masked where the
    fluorescence is high and used to place the nucleus; the code that would
    leave the vacuole out of the sums is disabled, so f.tot and a.tot do not
    change."""
    vacuole, _ = third_run(cell_binary, tmp_path_factory, images, "vacuole",
                           third_image="vacuole_label")
    alone, _ = own_run(cell_binary, tmp_path_factory, images, "plain", channel=STE12)
    assert (vacuole["f.tot"].to_numpy() == alone["f.tot"].to_numpy()).all()
    assert (vacuole["a.tot"].to_numpy() == alone["a.tot"].to_numpy()).all()
