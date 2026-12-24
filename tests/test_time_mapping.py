"""Pairing images by acquisition time (the default ``bf_fl_mapping``).

Without ``bf_fl_mapping list``, Cell-ID sorts the fluorescence images by
acquisition time, pairs each one with the closest bright-field image in time
and writes the elapsed seconds in the ``time`` column. Images from MetaMorph
carry the time in a private tag; other images are read from the standard TIFF
DateTime tag ("YYYY:MM:DD HH:MM:SS").
"""

import datetime as dt

import numpy as np

import pytest

from cellid_testing import outputs, runner, synth

TIME_PARAMETERS = {k: v for k, v in runner.DEFAULT_PARAMETERS.items() if k != "bf_fl_mapping"}
D = dt.datetime


@pytest.fixture(scope="module")
def scene():
    cells, shape = synth.grid("circle", 2, 56, seed=41)
    return shape, synth.brightfield(shape, cells, seed=1)


def stamped(array, when):
    """An image with a standard TIFF DateTime tag."""
    return (array, {"datetime": when})


def with_datetime_text(array, text):
    """An image whose DateTime tag holds an arbitrary text."""
    return (array, {"extratags": [(306, "s", 0, text, True)]})


def run_two_time_points(run, scene, bf_times, fl_times, *, stamp=stamped, fl_order=(0, 1)):
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    images = {
        "BF_t1.tif": stamp(bf, bf_times[0]),
        "BF_t2.tif": stamp(bf, bf_times[1]),
        "YFP_t1.tif": stamp(fl, fl_times[0]),
        "YFP_t2.tif": stamp((fl * 2).astype(fl.dtype), fl_times[1]),
    }
    fl_names = ["YFP_t1.tif", "YFP_t2.tif"]
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], [fl_names[i] for i in fl_order],
                 parameters=TIME_PARAMETERS)
    assert result.returncode == 0, result.log
    return result, outputs.read_out_all(result.out_all)


def times(t1, t2, lag=5):
    """Bright-field times and fluorescence times taken ``lag`` seconds later."""
    return (t1, t2), (t1 + dt.timedelta(seconds=lag), t2 + dt.timedelta(seconds=lag))


def test_images_are_sorted_and_paired_by_time(run, scene):
    """Fluorescence images listed out of order are sorted by time and each one
    is paired with the closest bright-field image."""
    bf_times, fl_times = times(D(2026, 11, 27, 10, 0), D(2026, 11, 27, 10, 10))
    result, table = run_two_time_points(run, scene, bf_times, fl_times, fl_order=(1, 0))
    mapping = outputs.read_mapping(result.mapping)
    pairs = dict(zip(mapping["fluor"].str.strip(), mapping["bright"].str.strip()))
    assert pairs == {"YFP_t1.tif": "BF_t1.tif", "YFP_t2.tif": "BF_t2.tif"}
    # The second image (twice as bright) is the second time frame
    means = table.groupby("t.frame")["f.tot"].mean()
    assert means[1] == pytest.approx(2 * means[0])


@pytest.mark.parametrize(
    "t1, t2",
    [
        (D(2026, 11, 27, 10, 0), D(2026, 11, 27, 10, 10)),  # same day
        (D(2026, 11, 27, 23, 55), D(2026, 11, 28, 0, 5)),  # across midnight
        (D(2026, 11, 27, 10, 0), D(2026, 11, 27, 16, 0)),  # six hours
        (D(2026, 12, 31, 23, 55), D(2027, 1, 1, 0, 5)),  # across new year
    ],
    ids=["same-day", "midnight", "six-hours", "new-year"],
)
def test_time_column_is_the_elapsed_seconds(run, scene, t1, t2):
    bf_times, fl_times = times(t1, t2)
    _, table = run_two_time_points(run, scene, bf_times, fl_times)
    assert sorted(table["time"].unique()) == [0, (t2 - t1).total_seconds()]


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B10 (docs/behavior.md): the month of the TIFF DateTime is read one "
    "too high, so elapsed times are wrong across the end of a month",
)
@pytest.mark.parametrize(
    "t1, t2",
    [
        (D(2026, 11, 30, 23, 55), D(2026, 12, 1, 0, 5)),
        (D(2026, 2, 28, 23, 55), D(2026, 3, 1, 0, 5)),
    ],
    ids=["end-of-november", "end-of-february"],
)
def test_elapsed_time_across_the_end_of_a_month(run, scene, t1, t2):
    bf_times, fl_times = times(t1, t2)
    _, table = run_two_time_points(run, scene, bf_times, fl_times)
    assert sorted(table["time"].unique()) == [0, 600]


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B11 (docs/behavior.md): DateTime texts that are not "
    "'YYYY:MM:DD HH:MM:SS' (such as MetaSeries' '20191021 18:10:00.000') are read as "
    "garbage without any warning",
)
def test_non_standard_datetime_is_read_or_reported(run, scene):
    bf_times = ("20191021 18:10:00.000", "20191021 18:20:00.000")
    fl_times = ("20191021 18:10:05.000", "20191021 18:20:05.000")
    result, table = run_two_time_points(run, scene, bf_times, fl_times, stamp=with_datetime_text)
    assert sorted(table["time"].unique()) == [0, 600] or result.returncode != 0


def test_z_option_writes_the_time_of_the_first_image(run, scene):
    """-z writes time_of_t0.txt: the acquisition time of the first fluorescence
    image in seconds since midnight (here 10:00:05), or 0 when pairing by list."""
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    t1 = D(2026, 11, 27, 10, 0)
    images = {"BF_t1.tif": stamped(bf, t1), "YFP_t1.tif": stamped(fl, t1 + dt.timedelta(seconds=5))}
    by_time = run(images, ["BF_t1.tif"], ["YFP_t1.tif"], parameters=TIME_PARAMETERS,
                  extra_args=("-z",))
    by_list = run(images, ["BF_t1.tif"], ["YFP_t1.tif"], extra_args=("-z",))
    assert (by_time.workdir / "time_of_t0.txt").read_text().strip() == str(10 * 3600 + 5)
    assert (by_list.workdir / "time_of_t0.txt").read_text().strip() == "0"


def test_flat_without_time_stops_when_pairing_by_time(run, scene):
    """Characterization (C06, Q08): when pairing by time, a flat image (-F)
    without acquisition time stops Cell-ID with exit code 5; bright-field and
    fluorescence images without it only get a line in the log. With
    bf_fl_mapping list no time is read, and the same flat is used."""
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    t1 = D(2026, 11, 27, 10, 0)
    images = {
        "BF_t1.tif": stamped(bf, t1),
        "YFP_t1.tif": stamped(fl, t1 + dt.timedelta(seconds=5)),
        "YFP_flat.tif": synth.flat(shape, 10000),
    }
    flat = {"text_files": {"flat.txt": "YFP_flat.tif\n"}, "extra_args": ("-F", "flat.txt")}
    by_time = run(images, ["BF_t1.tif"], ["YFP_t1.tif"], parameters=TIME_PARAMETERS, **flat)
    by_list = run(images, ["BF_t1.tif"], ["YFP_t1.tif"], **flat)
    assert by_time.returncode == 5
    assert "Couldn't get date and time for YFP_flat.tif." in by_time.log
    assert by_list.returncode == 0, by_list.log
    assert "Correcting with should-be-flat image YFP_flat.tif" in by_list.log


def test_third_and_flat_images_get_their_times(run, scene):
    """Characterization: when pairing by time, the third images (-g) and the
    flats (-F) get their acquisition times too; the time of each third image is
    printed (in seconds since midnight, and the day)."""
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    t1 = D(2026, 11, 27, 10, 0)
    images = {
        "BF_t1.tif": stamped(bf, t1),
        "YFP_t1.tif": stamped(fl, t1 + dt.timedelta(seconds=5)),
        "TH_t1.tif": stamped(fl, t1 + dt.timedelta(seconds=10)),
        "YFP_flat.tif": stamped(synth.flat(shape, 10000), t1),
    }
    result = run(images, ["BF_t1.tif"], ["YFP_t1.tif"], parameters=TIME_PARAMETERS,
                 text_files={"third.txt": "TH_t1.tif\n", "flat.txt": "YFP_flat.tif\n"},
                 extra_args=("-g", "third.txt", "-F", "flat.txt"))
    assert result.returncode == 0, result.log
    assert f"Thirdtime 0: {10 * 3600 + 10}" in result.log


def test_images_taken_at_the_same_time_are_sorted_by_name(run, scene):
    """Characterization: fluorescence images with the same acquisition time are
    sorted by the first letter of their names (CFP before YFP)."""
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    t1 = D(2026, 11, 27, 10, 0)
    same = t1 + dt.timedelta(seconds=5)
    images = {"BF_t1.tif": stamped(bf, t1), "YFP_t1.tif": stamped(fl, same),
              "CFP_t1.tif": stamped(fl, same)}
    result = run(images, ["BF_t1.tif", "BF_t1.tif"], ["YFP_t1.tif", "CFP_t1.tif"],
                 parameters=TIME_PARAMETERS)
    assert result.returncode == 0, result.log
    mapping = outputs.read_mapping(result.mapping)
    assert list(mapping["fluor"].str.strip()) == ["CFP_t1.tif", "YFP_t1.tif"]


def test_z_option_when_time_of_t0_cannot_be_written(run, scene):
    """Characterization: if time_of_t0.txt cannot be opened, -z prints a line and
    the run goes on."""
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    result = run({"BF.tif": bf, "FL.tif": fl, "time_of_t0.txt/keep": b""}, ["BF.tif"],
                 ["FL.tif"], extra_args=("-z",))
    assert result.returncode == 0, result.log
    assert "Couldnt open file time_of_t0.txt." in result.log


def test_third_image_without_time(run, scene):
    """Characterization: a third image without acquisition time gets a line in
    the log and the time 0, and the run goes on (unlike a flat, C06)."""
    shape, bf = scene
    fl = synth.flat(shape, 1000)
    t1 = D(2026, 11, 27, 10, 0)
    images = {"BF_t1.tif": stamped(bf, t1), "YFP_t1.tif": stamped(fl, t1), "TH_t1.tif": fl}
    result = run(images, ["BF_t1.tif"], ["YFP_t1.tif"], parameters=TIME_PARAMETERS,
                 text_files={"third.txt": "TH_t1.tif\n"}, extra_args=("-g", "third.txt"))
    assert "Couldn't get date and time for TH_t1.tif." in result.log
    assert "Thirdtime 0: 0  0" in result.log
    assert result.returncode == 0, result.log


def test_deconvolution_pairs_by_position_even_when_pairing_by_time(run):
    """Characterization: with image_type metamorph_deconvolution, the bright
    field of each fluorescence image is the one at its position in the list,
    whatever their times (the deconvolution was probably done off line)."""
    cells, shape = synth.grid("circle", 3, 56, seed=41)
    bright = synth.fluorescence(shape, cells, background=200, inside=3000).astype(float)
    bright += np.random.default_rng(0).normal(0, 20, shape)  # without noise: B47
    bright = np.clip(bright, 0, 65535).astype(np.uint16)
    fl = synth.flat(shape, 1000)
    t1 = D(2026, 11, 27, 10, 0)
    images = {
        "BF_t1.tif": stamped(bright, t1),
        "BF_t2.tif": stamped(bright, t1 + dt.timedelta(minutes=10)),
        "YFP_t1.tif": stamped(fl, t1 + dt.timedelta(seconds=5)),
        "YFP_t2.tif": stamped(fl, t1 + dt.timedelta(seconds=10)),  # closest to BF_t1
    }
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["YFP_t1.tif", "YFP_t2.tif"],
                 parameters=dict(TIME_PARAMETERS, image_type="metamorph_deconvolution"))
    assert result.returncode == 0, result.log
    mapping = outputs.read_mapping(result.mapping)
    assert list(mapping["bright"].str.strip()) == ["BF_t1.tif", "BF_t2.tif"]
