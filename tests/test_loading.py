"""How the loop over images loads each fluorescence image: the dark image
chosen by exposure time, and the size checked against the first image. Also
the third image, and the bright field that cannot be used.

Characterization tests: they pin down today's behaviour before the loading is
moved out of main() (docs/developer/reorganization.md, stage 3). Other cases
are in test_corrections.py and test_robustness.py.
"""

import numpy as np
import pytest

from cellid_testing import outputs, synth


def scene():
    cells, shape = synth.grid("circle", 3, 56, seed=21)
    bf = synth.brightfield(shape, cells, seed=21)
    fl = synth.fluorescence(shape, cells, background=1000, inside=3000).astype(np.uint16)
    return shape, bf, fl


def exposure(ms):
    """MetaMorph writes "Exposure: <time> ms" in the file; Cell-ID searches it."""
    return {"description": f"Exposure: {ms} ms"}


def test_dark_image_with_another_exposure_is_skipped(run):
    shape, bf, fl = scene()
    plain = run({"BF.tif": bf, "FL.tif": (fl, exposure(100))}, ["BF.tif"], ["FL.tif"])
    result = run({"BF.tif": bf, "FL.tif": (fl, exposure(100)),
                  "DARK.tif": (synth.flat(shape, 100), exposure(50))},
                 ["BF.tif"], ["FL.tif"],
                 text_files={"dark.txt": "DARK.tif\n"}, extra_args=("-D", "dark.txt"))
    assert result.returncode == 0, result.log
    assert "Current fluor file exposure time: 100.000000" in result.log
    assert "Skipping dark correction with file DARK.tif. Exposure times were not equal." in result.log
    table, reference = outputs.read_out_all(result.out_all), outputs.read_out_all(plain.out_all)
    assert (table["f.tot"].values == reference["f.tot"].values).all()


def test_dark_image_with_the_same_exposure_is_subtracted(run):
    shape, bf, fl = scene()
    plain = run({"BF.tif": bf, "FL.tif": (fl, exposure(100))}, ["BF.tif"], ["FL.tif"])
    result = run({"BF.tif": bf, "FL.tif": ((fl + 100).astype(np.uint16), exposure(100)),
                  "DARK.tif": (synth.flat(shape, 100), exposure(100))},
                 ["BF.tif"], ["FL.tif"],
                 text_files={"dark.txt": "DARK.tif\n"}, extra_args=("-D", "dark.txt"))
    assert result.returncode == 0, result.log
    assert "Correcting with dark image DARK.tif" in result.log
    table, reference = outputs.read_out_all(result.out_all), outputs.read_out_all(plain.out_all)
    assert (table["f.tot"].values == reference["f.tot"].values).all()


def test_fluorescence_image_of_another_size_than_the_first(run):
    """The size of every image is checked against the first one loaded."""
    _, bf, fl = scene()
    result = run({"BF.tif": bf, "FL1.tif": fl, "FL2.tif": fl[:-10, :-10]},
                 ["BF.tif", "BF.tif"], ["FL1.tif", "FL2.tif"])
    assert result.returncode == 6
    assert "New file has different dimensions that others" in result.log


def flat_run(run, images, fl_names, flat_names, **kwargs):
    _, bf, _ = scene()
    return run({"BF.tif": bf, **images}, ["BF.tif"] * len(fl_names), fl_names,
               text_files={"flat.txt": "".join(n + "\n" for n in flat_names)},
               extra_args=("-F", "flat.txt"), **kwargs)


def test_flat_and_images_in_folders(run):
    """Characterization: the flat of a channel is chosen by the first three
    letters of the file names, without their folders; its correction is
    written in the current folder, as FLAT.corrections.tif."""
    shape, _, fl = scene()
    result = flat_run(run, {"images/YFP_1.tif": fl, "flats/YFP_flat.tif": synth.flat(shape, 10000)},
                      ["images/YFP_1.tif"], ["flats/YFP_flat.tif"])
    assert result.returncode == 0, result.log
    assert "Correcting with should-be-flat image flats/YFP_flat.tif" in result.log
    assert (result.workdir / "YFP_flat.tif.corrections.tif").exists()


def test_flat_correction_that_cannot_be_written(run):
    """Characterization: if FLAT.corrections.tif cannot be written, Cell-ID
    says so and still applies the correction."""
    shape, _, fl = scene()
    result = flat_run(run, {"YFP_1.tif": fl, "YFP_flat.tif": synth.flat(shape, 10000),
                            "YFP_flat.tif.corrections.tif/keep": b""},
                      ["YFP_1.tif"], ["YFP_flat.tif"])
    assert result.returncode == 0, result.log
    assert "Couldn't output data to tif file YFP_flat.tif.corrections.tif." in result.log


@pytest.mark.parametrize("flat, exit_code", [(None, 4), ("smaller", 6)])
def test_flat_that_cannot_be_used(run, flat, exit_code):
    """B46, fixed in 1.6.0: a flat that does not exist, or has another size
    than the images, stops Cell-ID with exit code 4 or 6, as any other image.
    Until then the next image of its channel crashed."""
    shape, _, fl = scene()
    images = {"YFP_1.tif": fl, "YFP_2.tif": fl}
    if flat == "smaller":
        images["YFP_flat.tif"] = synth.flat((shape[0] - 10, shape[1] - 10), 10000)
    result = flat_run(run, images, ["YFP_1.tif", "YFP_2.tif"], ["YFP_flat.tif"])
    assert not result.crashed, result.log
    assert result.returncode == exit_code, result.log


def third_run(run, images, **kwargs):
    _, bf, fl = scene()
    return run({"BF.tif": bf, "FL.tif": (fl, exposure(100)), **images}, ["BF.tif"], ["FL.tif"],
               text_files={"third.txt": "TH.tif\n", **kwargs.pop("text_files", {})},
               extra_args=("-g", "third.txt", *kwargs.pop("extra_args", ())), **kwargs)


def test_third_image_with_its_dark_image(run):
    """Characterization: the third image gets the dark image of its own
    exposure time."""
    shape, _, fl = scene()
    result = third_run(run, {"TH.tif": (fl, exposure(200)),
                             "DARK.tif": (synth.flat(shape, 100), exposure(200))},
                       text_files={"dark.txt": "DARK.tif\n"}, extra_args=("-D", "dark.txt"))
    assert result.returncode == 0, result.log
    assert "Correcting third image with dark image DARK.tif" in result.log


def test_third_image_that_cannot_be_opened(run):
    result = third_run(run, {})
    assert result.returncode == 4
    assert "Couldn't open tif file TH.tif." in result.log


def test_third_image_of_another_size(run):
    _, _, fl = scene()
    result = third_run(run, {"TH.tif": fl[:-10, :-10]})
    assert result.returncode == 6
    assert "Third file has different dimensions than others" in result.log


def test_bright_field_that_cannot_be_opened(run):
    _, _, fl = scene()
    result = run({"FL.tif": fl}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 4
    assert "Couldn't open tif file BF.tif." in result.log


def test_bright_field_of_another_size(run):
    """The fluorescence image is loaded first, so the bright field is checked
    against it."""
    _, bf, fl = scene()
    result = run({"BF.tif": bf[:-10, :-10], "FL.tif": fl}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 6
    assert "BF file has different dimensions than others" in result.log
