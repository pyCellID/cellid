"""How Cell-ID reads its command line (parse_command_line() in src/cell.c).

Characterization tests: they pin down what the parser does today, before and
after it was moved out of main() (docs/developer/reorganization.md, stage 3).
"""

import subprocess

import pytest

from cellid_testing import synth


def one_image():
    cells, shape = synth.grid("circle", 2, 56, seed=8)
    return synth.brightfield(shape, cells, seed=8), synth.flat(shape, 1000)


def cell(cell_binary, tmp_path, *args):
    return subprocess.run([str(cell_binary), *args], cwd=tmp_path, capture_output=True, text=True)


@pytest.mark.parametrize("option", ["-h", "--help", "-?"])
def test_help_options(cell_binary, tmp_path, option):
    """-h through getopt; --help and -? through the second pass by hand."""
    result = cell(cell_binary, tmp_path, option)
    assert result.returncode == 0
    assert "CellID help" in result.stdout


def test_no_arguments_show_the_help(cell_binary, tmp_path):
    """B42: until 1.6.0 the check of no arguments was inside the loop over the
    arguments, which does not run when there are none: Cell-ID looked for
    parameters.txt and stopped with exit code 7."""
    result = cell(cell_binary, tmp_path)
    assert result.returncode == 0
    assert "CellID help" in result.stdout


def test_param_without_a_file_name(cell_binary, tmp_path):
    result = cell(cell_binary, tmp_path, "-b", "bf.txt", "-p")
    assert result.returncode == 3
    assert "Filename required after -p or --param option" in result.stdout


def test_param_long_form(run):
    """--param name is read by the second pass, after getopt(): it wins over -p."""
    bf, fl = one_image()
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 extra_args=("--param", "other.txt"))
    assert result.returncode == 7
    assert "Cannot open the parameters file other.txt." in result.log


def test_param_with_an_equal_sign(run):
    """B43: getopt() reads --param=name as the options '-' and -p with the value
    'aram=name'; until 1.6.0 the second pass only recognized -p and --param as
    whole words, so that value was kept."""
    bf, fl = one_image()
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 extra_args=("--param=other.txt",))
    assert "Cannot open the parameters file other.txt." in result.log


def test_unknown_options_and_missing_values_are_skipped(run):
    """C102: an unknown option, or one without its value, is printed and the run goes on."""
    bf, fl = one_image()
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"], extra_args=("-x", "-D"))
    assert result.returncode == 0, result.log
    assert " - unknown option: x" in result.log
    assert " - unknown option: D" in result.log
    assert result.out_all.exists()


def test_words_that_are_not_options_are_printed(run):
    bf, fl = one_image()
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"], extra_args=("extra",))
    assert result.returncode == 0, result.log
    assert " - Non-option args: extra" in result.log
