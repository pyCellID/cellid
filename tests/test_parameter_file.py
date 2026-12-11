"""How Cell-ID reads parameters.txt: what each basic parameter is read as.

Cell-ID echoes the values it will use in its log ("Using parameters:"); these
tests write parameters.txt by hand and compare that echo with what was written.
"""

import re

import pytest
import tifffile

from cellid_testing import outputs, synth

ECHO = {
    "max_split_over_minor": "max_dist_over_minor_axis",
    "max_dist_over_waist": "max_dist_over_waist",
    "background_reject_factor": "background_reject_factor",
    "max_pixels_per_cell": "max_pixels_per_cell",
    "min_pixels_per_cell": "min_pixels_per_cell",
    "tracking_comparison": r"I_over_U_for_match \(tracking_comparison parameter\)",
}


@pytest.fixture(scope="module")
def images():
    cells, shape = synth.grid("circle", 2, 56, seed=1)
    return {"BF.tif": synth.brightfield(shape, cells, seed=1), "FL.tif": synth.flat(shape, 1000)}


def read(run, images, text):
    """Run Cell-ID with ``text`` as parameters.txt; return the values it echoed."""
    result = run(images, ["BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": text})
    assert result.returncode == 0, result.log
    values = {}
    for name, echo in ECHO.items():
        match = re.search(rf"^\s+{echo}=(\S+)$", result.log, re.M)
        values[name] = float(match.group(1))
    return values, result.log


def test_each_basic_parameter_is_read_as_written(run, images):
    written = {"max_split_over_minor": 0.7, "max_dist_over_waist": 5, "background_reject_factor": 1.25,
               "max_pixels_per_cell": 3000, "min_pixels_per_cell": 120, "tracking_comparison": 0.35}
    text = "".join(f"{k} {v}\n" for k, v in written.items())
    values, log = read(run, images, text + "image_type confocal_transmission\nbf_fl_mapping list\n")
    assert values == pytest.approx(written)
    assert "Searching a confocal transmission image for cells." in log


def test_cellid_defaults_differ_from_rcell2(run, images):
    """P10: an empty parameters.txt gives Cell-ID's own values. Three differ
    from rcell2's (in brackets): max_dist_over_waist 6 (8), max_pixels_per_cell
    1500 (2000), background_reject_factor 3.0 (0.75)."""
    values, _ = read(run, images, "")
    assert values == pytest.approx({"max_split_over_minor": 0.5, "max_dist_over_waist": 6,
                                    "background_reject_factor": 3.0, "max_pixels_per_cell": 1500,
                                    "min_pixels_per_cell": 75, "tracking_comparison": 0.2})


def test_file_format(run, images):
    """P11: one parameter per line, its name and its values, an optional note
    after "#"; blank lines and lines starting with "#" are skipped, and when a
    parameter is repeated the last line wins."""
    values, _ = read(run, images, "# rcell2's values\n\n"
                                  "max_pixels_per_cell 3000\n"
                                  "  background_reject_factor\t1.25   # higher\n"
                                  "tracking_comparison 0.3\ntracking_comparison 0.4\r\n")
    assert values["max_pixels_per_cell"] == 3000
    assert values["background_reject_factor"] == 1.25
    assert values["tracking_comparison"] == 0.4


def errors(run, images, text):
    """Run Cell-ID with ``text`` as parameters.txt; it must stop with exit
    code 2. Return the error lines of its log."""
    result = run(images, ["BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": text})
    assert result.returncode == 2, result.log
    assert not result.out_all.exists()
    return [line for line in result.log.splitlines() if line.startswith("Error in ")]


@pytest.mark.parametrize("text, message", [
    ("my_max_pixels_per_cell_v2 3000\n", "line 1: unknown parameter my_max_pixels_per_cell_v2."),
    ("background_reject_factor 0.75 1.25\n", "line 1: background_reject_factor takes one number."),
    ("max_pixels_per_cell 2000 # ok\nforce_nucleus_in_center yes\n",
     "line 2: force_nucleus_in_center is a switch and takes no value."),
    ("nucleus_radius_7 3\n", "line 1: unknown parameter nucleus_radius_7."),
])
def test_every_line_must_be_a_known_parameter(run, images, text, message):
    """P11: names are compared whole, and a value, or text, that the
    parameter does not take is an error (B04, fixed in 1.5.1)."""
    assert errors(run, images, text) == [f"Error in parameters.txt, {message}"]


def test_every_error_is_listed(run, images):
    found = errors(run, images, "background_reject_facor 0.75\nmax_pixels_per_cell 2e3\n"
                                "image_type phase_contrast\n")
    assert [line.split(": ", 1)[0] for line in found] == [
        "Error in parameters.txt, line 1", "Error in parameters.txt, line 2",
        "Error in parameters.txt, line 3"]


def test_first_time_point_variants_are_read(run, images):
    _, log = read(run, images, "max_split_over_minor_t0 0.9\nmax_dist_over_waist_t0 3\n")
    assert "For first image: max_dist_over_waist=3.000000e+00" in log
    assert "For first image: max_dist_over_minor_axis=9.000000e-01" in log


@pytest.mark.parametrize("line, first", [("max_dist_over_waist_t0 100", 87), ("max_split_over_minor_t0 0.1", 87),
                                         ("max_dist_over_waist_t0 3", 100)])
def test_first_time_point_variants_apply_to_the_first_image_only(run, data_dir, line, first):
    """C99: on the real image (97 cells with the tutorial values), the _t0
    variants change the splitting of the first bright field only; the same
    image at the second time point gives the usual 97 cells."""
    bf = tifffile.imread(data_dir / "real" / "BF_Position01_time01.tif")
    fl = tifffile.imread(data_dir / "real" / "YFP_Position01_time01.tif")
    text = ("max_split_over_minor 0.5\nmax_dist_over_waist 8\nmax_pixels_per_cell 2000\n"
            "min_pixels_per_cell 75\nbackground_reject_factor 0.75\ntracking_comparison 0.2\n"
            f"image_type brightfield\nbf_fl_mapping list\n{line}\n")
    result = run({"BF_t1.tif": bf, "BF_t2.tif": bf.copy(), "FL_t1.tif": fl, "FL_t2.tif": fl.copy()},
                 ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": text})
    assert result.returncode == 0, result.log
    counts = outputs.read_out_all(result.out_all).groupby("t.frame").size()
    assert list(counts) == [first, 97]


@pytest.mark.parametrize("value, mode", [("list", "list"), ("time", "time")])
def test_mapping_is_list_or_time(run, images, value, mode):
    """P12: bf_fl_mapping takes list or time."""
    result = run(images, ["BF.tif", "BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": f"bf_fl_mapping {value}\n"})
    # Lists of different length are rejected only when pairing by list (exit code 3)
    assert result.returncode == (3 if mode == "list" else 0), result.log


@pytest.mark.parametrize("value", ["lista", "by_time", "order"])
def test_any_other_mapping_is_an_error(run, images, value):
    """P12: before 1.5.1, a value containing "list" or "time" was read as
    that, and any other fell back to time with a message."""
    assert errors(run, images, f"bf_fl_mapping {value}\n") == [
        "Error in parameters.txt, line 1: bf_fl_mapping takes list or time."]


def test_integer_parameters_are_decimal(run, images):
    """B21, fixed in 1.5.1: a leading 0 is not octal."""
    values, _ = read(run, images, "min_pixels_per_cell 075\n")
    assert values["min_pixels_per_cell"] == 75


@pytest.mark.parametrize("text", ["8e3", "2000.7", "0x10", "2,000"])
def test_integer_parameters_must_be_whole_numbers(run, images, text):
    """B21, fixed in 1.5.1: before, %i read 8e3 as 8, 2000.7 as 2000 and
    0x10 as 16, without a message."""
    assert errors(run, images, f"max_pixels_per_cell {text}\n") == [
        "Error in parameters.txt, line 1: max_pixels_per_cell takes one whole number."]


@pytest.mark.parametrize("text, line", [("background_reject_factor=1.25\n", 1),
                                        ("tracking_comparison 0.35\nbackground_reject_factor\n", 2)])
def test_unreadable_values_are_reported(run, images, text, line):
    """B22, fixed in 1.5.1: before, the value was left at 0 or took the number
    of the previous line, without a message."""
    found = errors(run, images, text)
    assert len(found) == 1 and found[0].startswith(f"Error in parameters.txt, line {line}: ")


@pytest.mark.parametrize("value", ["phase_contrast", "bright", "Brightfield"])
def test_unknown_image_type_is_reported(run, images, value):
    """B23, fixed in 1.5.1: image_type takes its four values whole; before, a
    value without a known word meant bright field, without a message."""
    assert errors(run, images, f"image_type {value}\n") == [
        "Error in parameters.txt, line 1: image_type takes brightfield, confocal_transmission, "
        "metamorph_deconvolution or hexagonal_grid."]


def test_without_image_type_the_image_is_bright_field(run, images):
    """B23, fixed in 1.5.1: without image_type, the image is read as bright
    field and the log says so (before, an uninitialized buffer was read)."""
    _, log = read(run, images, "")
    assert "Searching brightfield image for cells." in log
