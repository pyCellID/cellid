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
    """P11: the name may appear anywhere in the line, text after the value is
    ignored, and when a parameter is repeated the last line wins."""
    values, _ = read(run, images, "my_max_pixels_per_cell_v2 3000\n"
                                  "background_reject_factor 1.25 # higher\n"
                                  "tracking_comparison 0.3\ntracking_comparison 0.4\n")
    assert values["max_pixels_per_cell"] == 3000
    assert values["background_reject_factor"] == 1.25
    assert values["tracking_comparison"] == 0.4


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


@pytest.mark.parametrize("value, mode", [("list", "list"), ("lista", "list"), ("by_time", "time")])
def test_mapping_accepts_any_value_containing_list_or_time(run, images, value, mode):
    """P12: bf_fl_mapping is "list" if its value contains "list", "time" if it
    contains "time"; any other value prints a message and uses time."""
    result = run(images, ["BF.tif", "BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": f"bf_fl_mapping {value}\n"})
    # Lists of different length are rejected only when pairing by list (exit code 3)
    assert (result.returncode == 3) == (mode == "list")


def test_invalid_mapping_falls_back_to_time(run, images):
    result = run(images, ["BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": "bf_fl_mapping order\n"})
    assert "-order- is a invalid value for bf_fl_mapping" in result.log
    assert "Using time mapping by default." in result.log


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B21 (docs/behavior.md): integer parameters are read with C's %i, so "
    "'075' is read as octal (61) and '8e3' stops at the 'e' (8)",
)
@pytest.mark.parametrize("text, expected", [("075", 75), ("8e3", 8000)])
def test_integer_parameters_are_decimal(run, images, text, expected):
    values, _ = read(run, images, f"min_pixels_per_cell {text}\n")
    assert values["min_pixels_per_cell"] == expected


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B22 (docs/behavior.md): an unreadable value is not reported; the "
    "parameter takes the number of the previous parameter line, or 0",
)
@pytest.mark.parametrize("text", ["background_reject_factor=1.25\n",
                                  "tracking_comparison 0.35\nbackground_reject_factor\n"])
def test_unreadable_values_are_reported(run, images, text):
    result = run(images, ["BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": text})
    assert result.returncode != 0 or "background_reject_factor" in result.log.split("Using parameters:")[0]


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B23 (docs/behavior.md): an image_type with none of the known words is "
    "ignored without a message, and the bright-field type is used",
)
def test_unknown_image_type_is_reported(run, images):
    result = run(images, ["BF.tif"], ["FL.tif"], write_parameters_file=False,
                 text_files={"parameters.txt": "image_type phase_contrast\nbf_fl_mapping list\n"})
    assert "phase_contrast" in result.log or result.returncode != 0
