"""How Cell-ID reads its image lists (-b, -f, -g, -D, -F) and adds the bright
fields as fluorescence images (treat_brightfield_as_fluorescence_also).

Characterization tests: they pin down today's behaviour before the reading is
moved out of main() (docs/developer/reorganization.md, stage 3). The other
cases of the lists are in test_inputs.py, test_robustness.py and
test_corrections.py.
"""

import datetime as dt

import pytest

from cellid_testing import outputs, runner, synth

D = dt.datetime
LONG_NAME = "x" * 600 + ".tif"  # longer than the 499 characters Cell-ID accepts (B15)


@pytest.fixture(scope="module")
def scene():
    cells, shape = synth.grid("circle", 2, 56, seed=8)
    return (synth.brightfield(shape, cells, seed=8), synth.brightfield(shape, cells, seed=9),
            synth.flat(shape, 1000))


def test_bright_fields_as_fluorescence_paired_by_time(run, scene):
    """With pairing by time, each bright field is added once to the fluorescence
    list and sorted by time with the others; each fluorescence image keeps the
    bright field closest in time."""
    bf1, bf2, fl = scene
    images = {
        "BF_t1.tif": (bf1, {"datetime": D(2024, 5, 1, 10, 0, 0)}),
        "BF_t2.tif": (bf2, {"datetime": D(2024, 5, 1, 10, 10, 0)}),
        "FL_t1.tif": (fl, {"datetime": D(2024, 5, 1, 10, 0, 5)}),
        "FL_t2.tif": (fl, {"datetime": D(2024, 5, 1, 10, 10, 5)}),
    }
    by_time = {k: v for k, v in runner.DEFAULT_PARAMETERS.items() if k != "bf_fl_mapping"}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=dict(by_time, treat_brightfield_as_fluorescence_also=True))
    assert result.returncode == 0, result.log
    mapping = outputs.read_mapping(result.mapping)
    assert list(mapping["fluor"].str.strip()) == ["BF_t1.tif", "FL_t1.tif", "BF_t2.tif",
                                                  "FL_t2.tif"]
    assert list(mapping["bright"].str.strip()) == ["BF_t1.tif", "BF_t1.tif", "BF_t2.tif",
                                                   "BF_t2.tif"]
    assert list(mapping["bf.as.fl"]) == [1, 0, 1, 0]


def test_invalid_fluorescence_list(run, scene):
    bf1, _, _ = scene
    result = run({"BF.tif": bf1}, ["BF.tif"], [LONG_NAME])
    assert result.returncode == 8
    assert "has a name longer than 499 characters" in result.log


def test_missing_third_list(run, scene):
    bf1, _, fl = scene
    result = run({"BF.tif": bf1, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 extra_args=("-g", "nothere.txt"))
    assert result.returncode == 7
    assert "Couldnt open file nothere.txt." in result.log


@pytest.mark.parametrize("option", ["-g", "-F"])
def test_invalid_third_or_flat_list(run, scene, option):
    bf1, _, fl = scene
    result = run({"BF.tif": bf1, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 text_files={"list.txt": LONG_NAME + "\n"}, extra_args=(option, "list.txt"))
    assert result.returncode == 8
    assert "Error in list.txt: image 1 has a name longer than 499 characters." in result.log


def test_bright_fields_as_fluorescence_beyond_the_limit(run, scene):
    """B07: adding the bright field to a full fluorescence list (1000 images)
    stops Cell-ID before any image is read."""
    bf1, _, _ = scene
    by_time = {k: v for k, v in runner.DEFAULT_PARAMETERS.items() if k != "bf_fl_mapping"}
    result = run({"BF.tif": bf1}, ["BF.tif"], [f"FL_{i}.tif" for i in range(1000)],
                 parameters=dict(by_time, treat_brightfield_as_fluorescence_also=True))
    assert result.returncode == 8
    assert "the fluorescence list has more than 1000 images" in result.log
