"""Output options: masks (-t, -l, -i, -w, -m), PAW format, individual cell
images and appending to an existing output."""

import subprocess

import numpy as np
import pandas as pd
import pytest
import tifffile

from cellid_testing import outputs, runner, synth

MAX = 65535


@pytest.fixture(scope="module")
def scene():
    cells, shape = synth.grid("circle", 3, 56, seed=51)
    return synth.brightfield(shape, cells, seed=51), synth.flat(shape, 1000)


def segment(run, scene, *args, **params):
    bf, fl = scene
    parameters = dict(runner.DEFAULT_PARAMETERS, **params)
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=parameters, extra_args=args)
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    return result, table[table["flag"] == 0].set_index("cellID")


def mask_image(result):
    return tifffile.imread(result.workdir / "BF.tif.out.tif")


def pixels(rows):
    return set(zip(rows["x"], rows["y"]))


def mask_pixels(result, kind):
    masks = outputs.read_masks(result.masks)
    masks = masks[(masks["flag"] == 0) & (masks["pixtype"] == kind)]
    return {cid: pixels(rows) for cid, rows in masks.groupby("cellID")}


def encoded(image, value):
    ys, xs = np.nonzero(image == value)
    return set(zip(xs, ys))


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B12 (docs/behavior.md): the interior loop of the -t output stops "
    "before the last pixel, so each cell lists a.tot - 1 interior pixels",
)
def test_masks_list_every_interior_pixel(run, scene):
    result, table = segment(run, scene, "-t")
    interior = mask_pixels(result, "i")
    assert all(len(interior[cid]) == table.loc[cid, "a.tot"] for cid in table.index)


def test_masks_boundary_is_the_contour_labelled_by_l(run, scene):
    """-t writes the contour pixels; -l writes them in the image with intensity
    65535 - cellID - 1. Both describe the same pixels."""
    result, table = segment(run, scene, "-t", "-l")
    boundary = mask_pixels(result, "b")
    image = mask_image(result)
    for cid in table.index:
        assert encoded(image, MAX - cid - 1) == boundary[cid]


def test_annotated_image_is_8_bit_without_mask_options(run, scene):
    """Characterization: without -l, -i or -m, BF.out.tif is an 8-bit annotated
    image without cell numbers encoded: -l is off by default."""
    result, _ = segment(run, scene)
    assert mask_image(result).dtype == np.uint8


def test_help_says_that_l_is_off_by_default(cell_binary):
    """B13: until 1.5.0 the help said that -l was enabled by default."""
    help_text = subprocess.run([str(cell_binary), "-h"], capture_output=True, text=True).stdout
    line = next(line for line in help_text.splitlines() if line.strip().startswith("-l "))
    assert "off by default" in line


def test_fill_option_encodes_each_whole_cell(run, scene):
    """-i writes interior and contour with intensity 65535 - cellID - 1."""
    result, table = segment(run, scene, "-i")
    image = mask_image(result)
    for cid, row in table.iterrows():
        cell = encoded(image, MAX - cid - 1)
        assert len(cell) >= row["a.tot"]
        assert (int(row["xpos"]), int(row["ypos"])) in cell


def test_offset_option_separates_interior_from_contour(run, scene):
    """-i -w: the contour keeps 65535 - cellID - 1 and the interior is lowered
    by the offset (5000 by default)."""
    result, table = segment(run, scene, "-i", "-w")
    image = mask_image(result)
    for cid, row in table.iterrows():
        assert encoded(image, MAX - cid - 1)
        assert (int(row["xpos"]), int(row["ypos"])) in encoded(image, MAX - cid - 5000 - 1)


def test_mask_only_option_removes_the_image(run, scene):
    """-m keeps only the masks: one value per cell plus the background."""
    result, table = segment(run, scene, "-m")
    assert len(np.unique(mask_image(result))) == len(table) + 1


def test_paw_output_has_the_same_numbers(run, scene):
    """paw_output writes the same measurements, without header, split into
    several files. Part 1 holds the first 20 columns, part 2 the annuli."""
    _, r_table = segment(run, scene)
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, paw_output=True))
    assert result.returncode == 0, result.log
    part1 = pd.read_csv(result.workdir / "out_all", sep=r"\s+", header=None)
    part2 = pd.read_csv(result.workdir / "out_all_part2", sep=r"\s+", header=None)
    r = r_table.reset_index()
    first = ["cellID", "t.frame", "time", "xpos", "ypos", "f.tot", "a.tot", "num.pix",
             "fft.stat", "perim", "maj.axis", "min.axis", "f.nucl", "a.nucl", "flag",
             "rot.vol", "con.vol", "a.vacuole", "f.vacuole", "f.bg"]
    annuli = ["f.tot.p1", "a.tot.p1", "f.tot.m1", "a.tot.m1",
              "f.tot.m2", "a.tot.m2", "f.tot.m3", "a.tot.m3"]
    assert np.allclose(part1.iloc[:, :20].to_numpy(float), r[first].to_numpy(float), rtol=1e-6)
    assert np.allclose(part2.to_numpy(float), r[annuli].to_numpy(float), rtol=1e-6)


def test_individual_cell_images(run, scene):
    """output_individual_cells writes one cropped image per cell and per image
    (bright field and fluorescence) into a cells/ directory."""
    result, table = segment(run, scene, output_individual_cells=True)
    images = sorted((result.workdir / "cells").glob("*.tif"))
    assert len(images) == 2 * len(table)


def rerun(result):
    """Run Cell-ID again in the same directory, with the same inputs."""
    subprocess.run([str(result.binary), "-p", "parameters.txt", "-b", "bf.txt",
                    "-f", "fl.txt", "-o", "out"], cwd=result.workdir, capture_output=True,
                   check=True)


def test_append_output_adds_the_new_rows(run, scene):
    result, table = segment(run, scene, append_output=0)
    rerun(result)
    lines = result.out_all.read_text().splitlines()
    assert len(lines) == 2 * (len(table) + 1)


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B14 (docs/behavior.md): append_output writes the header again, "
    "leaving a header line in the middle of out_all",
)
def test_append_output_keeps_a_single_header(run, scene):
    result, _ = segment(run, scene, append_output=0)
    rerun(result)
    lines = result.out_all.read_text().splitlines()
    assert sum(line.lstrip().startswith("cellID") for line in lines) == 1


# --- Parameter reference: how the output parameters are read and what they
# --- write (docs/user/parameters.md, "Outputs and others").


def first_id(run, scene, parameters):
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"], parameters=parameters)
    assert result.returncode == 0, result.log
    return outputs.read_out_all(result.out_all)["cellID"].min()


def test_append_output_offsets_the_cell_numbers(run, scene):
    """append_output <n> adds n to every cellID (P20)."""
    assert first_id(run, scene, dict(runner.DEFAULT_PARAMETERS, append_output=1000)) == 1000
    assert first_id(run, scene, dict(runner.DEFAULT_PARAMETERS, append_output=0)) == 0


def test_append_output_needs_a_number(run, scene):
    """P20: append_output takes one whole number; written alone, Cell-ID
    stops with exit code 2 (before 1.5.1 it took the last whole number read)."""
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, append_output=True))
    assert result.returncode == 2
    assert "append_output takes one whole number." in result.log


def test_a_negative_append_offset_is_reported_as_an_error(run, scene):
    """B27: until 1.5.0 Cell-ID stopped with exit code 0 and no output. Now it is
    an error of the parameters file, with its line (exit code 2)."""
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, append_output=-5))
    assert "append_output must be 0 or more." in result.log
    assert not result.out_all.exists()
    assert result.returncode == 2


def test_append_output_only_appends_out_all(run, scene):
    """P21: out_all is appended; out_bf_fl_mapping and the -t masks are
    rewritten and describe only the last run."""
    result, table = segment(run, scene, "-t", append_output=0)
    parameters = result.workdir / "parameters.txt"
    parameters.write_text(parameters.read_text().replace("append_output 0", "append_output 1000"))
    subprocess.run([str(result.binary), "-p", "parameters.txt", "-b", "bf.txt", "-f", "fl.txt",
                    "-o", "out", "-t"], cwd=result.workdir, capture_output=True, check=True)
    assert len(result.out_all.read_text().splitlines()) == 2 * (len(table) + 1)
    assert len(outputs.read_mapping(result.mapping)) == 1
    masks = outputs.read_masks(result.masks)
    assert masks["cellID"].min() == 1000


def test_paw_output_replaces_the_r_table(run, scene):
    """C74: with paw_output, out_all has no header and five more parts are
    written; the table read by R or Python is no longer there."""
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, paw_output=True))
    assert result.returncode == 0, result.log
    names = sorted(p.name for p in result.workdir.glob("out_all*"))
    assert names == ["out_all"] + [f"out_all_part{i}" for i in range(2, 7)]
    assert not result.out_all.read_text().lstrip().startswith("cellID")


def run_with_blocked_output(run, scene, part):
    """A directory with the name of a paw_output file makes fopen() fail on it."""
    bf, fl = scene
    blocked = f"out_all_part{part}"
    result = run({"BF.tif": bf, "FL.tif": fl, f"{blocked}/keep": b""}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, paw_output=True))
    return result, blocked


@pytest.mark.parametrize("part", [4, 6])
def test_paw_output_names_the_file_it_cannot_open(run, scene, part):
    result, blocked = run_with_blocked_output(run, scene, part)
    assert f"Couldn't open file {blocked}\n" in result.log


def test_paw_output_that_cannot_be_written_is_an_error(run, scene):
    """B40: Cell-ID stops with exit code 7, as when the folder of -o is missing."""
    result, _ = run_with_blocked_output(run, scene, 2)
    assert result.returncode == 7, result.log
    assert not (result.workdir / "out_bf_fl_mapping").exists()


def test_r_output_that_cannot_be_written_is_an_error(run, scene):
    """B40, the default format: out_all cannot be opened."""
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl, "out_all/keep": b""}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 7, result.log
    assert "Couldn't open file out_all\n" in result.log


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B41 (docs/behavior.md): the masks file (-t) is opened without checking, "
    "so when it cannot be written the masks are lost and Cell-ID ends with exit code 0",
)
def test_masks_file_that_cannot_be_written_is_an_error(run, scene):
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl, "out_all_masks.tsv.gz/keep": b""},
                 ["BF.tif"], ["FL.tif"], extra_args=("-t",))
    assert result.returncode == 7, result.log


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B28 (docs/behavior.md): output_individual_cells writes to cells/ + the "
    "image path, so nothing is written when the path has a directory",
)
def test_individual_cell_images_with_image_paths(run, scene):
    bf, fl = scene
    result = run({"images/BF.tif": bf, "images/FL.tif": fl}, ["images/BF.tif"], ["images/FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, output_individual_cells=True))
    assert result.returncode == 0, result.log
    assert list((result.workdir / "cells").rglob("*.tif"))


def test_mapping_file_that_cannot_be_written_is_an_error(run, scene):
    """Characterization: if out_bf_fl_mapping cannot be opened, Cell-ID stops
    with exit code 7, after writing out_all."""
    bf, fl = scene
    result = run({"BF.tif": bf, "FL.tif": fl, "out_bf_fl_mapping/keep": b""}, ["BF.tif"],
                 ["FL.tif"])
    assert result.returncode == 7, result.log
    assert "Couldn't open file out_bf_fl_mapping" in result.log
    assert result.out_all.exists()


def run_with_third_image(run, scene, extra_files=None, **params):
    """One bright field, one fluorescence image and a third image (nuclear_label)."""
    bf, fl = scene
    images = {"BF.tif": bf, "FL.tif": fl, "TH.tif": fl, **(extra_files or {})}
    return run(images, ["BF.tif"], ["FL.tif"],
               parameters=dict(runner.DEFAULT_PARAMETERS, third_image="nuclear_label", **params),
               text_files={"third.txt": "TH.tif\n"}, extra_args=("-g", "third.txt"))


def test_individual_cell_images_of_the_third_image(run, scene):
    """Characterization: with a third image, output_individual_cells writes its
    cropped images too, and TH.tif.out.tif is written."""
    result = run_with_third_image(run, scene, output_individual_cells=True)
    assert result.returncode == 0, result.log
    names = {p.name for p in (result.workdir / "cells").glob("*.tif")}
    assert any(n.startswith("TH.tif") for n in names)
    assert any(n.startswith("FL.tif") for n in names)
    assert any(n.startswith("BF.tif") for n in names)
    assert (result.workdir / "TH.tif.out.tif").exists()


def test_output_images_that_cannot_be_written(run, scene):
    """Characterization (C103): when an output image cannot be written (here a
    directory has its name, and cells is a file), Cell-ID goes on and the
    measurements are still written. Each .out.tif gets a line of Cell-ID; an
    image of a cell gets only the message of libtiff, because
    output_individual_cells_to_file() always returns 1."""
    blocked = {"BF.tif.out.tif/keep": b"", "FL.tif.out.tif/keep": b"",
               "TH.tif.out.tif/keep": b"", "cells": b""}
    result = run_with_third_image(run, scene, blocked, output_individual_cells=True)
    assert result.returncode == 0, result.log
    for name in ("BF.tif", "FL.tif", "TH.tif"):
        assert f"Couldn't output data to tif file {name}.out.tif" in result.log
        assert f"TIFFOpen: cells/{name}" in result.log
    assert "Couldn't output individual" not in result.log
    assert result.out_all.exists()
