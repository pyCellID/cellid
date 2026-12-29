"""Recombination of buds with their mother cells (``do_recombination``).

When a bud is segmented as a cell of its own, Cell-ID can merge it back into
the neighbouring cell that has a nucleus. Criteria:

- ``recombination_fl_per_a_nucleus <flag> <cut>``: a cell has a nucleus if
  ``f.nucl / a.nucl - f.bg`` in channel ``flag`` is at least ``cut``;
  cells without a nucleus are merged into a neighbour that has one.
- ``recombination_all_new_cells``: cells that appear after the first time
  point are buds.

The merged bud is not removed: it stays in out_all, marked by its position.
"""

import gzip

import numpy as np
import pytest
import tifffile

from cellid_testing import outputs, runner, synth

SHAPE = (90, 330)
MOTHER_X = (45, 150, 255)


def parameters(**options):
    return dict(runner.DEFAULT_PARAMETERS, do_recombination=True, **options)


@pytest.fixture(scope="module")
def mothers_and_buds():
    """Three mothers with a nucleus, each with a bud touching it that Cell-ID
    segments as a separate cell. The fluorescence has noise, as real images do."""
    mothers = [synth.Cell("circle", x, 45, 11.0) for x in MOTHER_X]
    buds = [synth.Cell("circle", x + 15, 45, 7.0) for x in MOTHER_X]
    cells = mothers + buds
    yy, xx = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]]
    fl = synth.fluorescence(SHAPE, cells, background=1000, inside=2000).astype(float)
    for m in mothers:
        fl[(xx - m.cx) ** 2 + (yy - m.cy) ** 2 <= 4] = 6000
    fl = np.clip(fl + np.random.default_rng(1).normal(0, 40, SHAPE), 0, 65535)
    return synth.brightfield(SHAPE, cells, seed=3), fl.astype(np.uint16), mothers


def measure(run, scene, **options):
    bf, fl, _ = scene
    params = parameters(**options) if options else None
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"], parameters=params)
    assert result.returncode == 0, result.log
    return outputs.read_out_all(result.out_all).set_index("cellID")


NUCLEUS_CUT = "0 1500"  # mothers ~2060, buds ~1000 on these images


def is_mother(table):
    return table["xpos"].round().astype(int).isin([x - 1 for x in MOTHER_X])


def test_buds_without_nucleus_are_merged_into_their_mothers(run, mothers_and_buds):
    before = measure(run, mothers_and_buds)
    after = measure(run, mothers_and_buds, recombination_fl_per_a_nucleus=NUCLEUS_CUT)
    mothers = before[is_mother(before)].index
    buds = before[~is_mother(before)].index
    for mother, bud in zip(mothers, buds):
        for column in ("a.tot", "f.tot", "a.tot.p1", "f.tot.m1", "sphere.vol"):
            expected = before.loc[mother, column] + before.loc[bud, column]
            assert after.loc[mother, column] == pytest.approx(expected, rel=1e-6), column


def test_merged_buds_stay_in_the_table_marked_by_their_position(run, mothers_and_buds):
    """Characterization: the bud keeps its row and its measurements; its xpos and
    ypos become -999 - (cellID of the mother). Analyses must drop these rows, or
    the bud is counted twice (alone and inside its mother)."""
    before = measure(run, mothers_and_buds)
    after = measure(run, mothers_and_buds, recombination_fl_per_a_nucleus=NUCLEUS_CUT)
    mothers = before[is_mother(before)].index
    buds = before[~is_mother(before)].index
    for mother, bud in zip(mothers, buds):
        assert after.loc[bud, "xpos"] == after.loc[bud, "ypos"] == -999 - mother
        assert after.loc[bud, "f.tot"] == before.loc[bud, "f.tot"]


def test_merged_perimeter_is_the_sum_of_perimeters(run, mothers_and_buds):
    """Characterization: perim of a merged cell is the sum of both perimeters,
    including the boundary they share; position and shape statistics keep
    the mother's values."""
    before = measure(run, mothers_and_buds)
    after = measure(run, mothers_and_buds, recombination_fl_per_a_nucleus=NUCLEUS_CUT)
    mothers = before[is_mother(before)].index
    buds = before[~is_mother(before)].index
    for mother, bud in zip(mothers, buds):
        assert after.loc[mother, "perim"] == pytest.approx(
            before.loc[mother, "perim"] + before.loc[bud, "perim"], rel=1e-5)
        assert after.loc[mother, "xpos"] == before.loc[mother, "xpos"]


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B17 (docs/behavior.md): when merging, the mother's vacuole area is "
    "added to itself instead of adding the bud's",
)
def test_merged_vacuole_area_is_the_sum(run, mothers_and_buds):
    before = measure(run, mothers_and_buds)
    after = measure(run, mothers_and_buds, recombination_fl_per_a_nucleus=NUCLEUS_CUT)
    mothers = before[is_mother(before)].index
    buds = before[~is_mother(before)].index
    for mother, bud in zip(mothers, buds):
        # Both must have a vacuole, or doubling and adding cannot be told apart
        assert before.loc[mother, "a.vacuole"] > 0 and before.loc[bud, "a.vacuole"] > 0
        expected = before.loc[mother, "a.vacuole"] + before.loc[bud, "a.vacuole"]
        assert after.loc[mother, "a.vacuole"] == expected


def test_cells_that_appear_later_are_merged(run, mothers_and_buds):
    """recombination_all_new_cells: the buds appear at the second time point
    and are merged into the mothers found at the first one."""
    bf, fl, mothers = mothers_and_buds
    bf0 = synth.brightfield(SHAPE, mothers, seed=4)
    fl0 = synth.fluorescence(SHAPE, mothers, background=1000, inside=2000)
    images = {"BF_t1.tif": bf0, "BF_t2.tif": bf, "FL_t1.tif": fl0, "FL_t2.tif": fl}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=parameters(recombination_all_new_cells=True))
    table = outputs.read_out_all(result.out_all)
    second = table[table["t.frame"] == 1]
    merged_buds = second[second["xpos"] < 0]
    assert len(merged_buds) == len(mothers)
    first_ids = set(table.loc[table["t.frame"] == 0, "cellID"])
    assert set(second.loc[second["xpos"] >= 0, "cellID"]) == first_ids


@pytest.mark.parametrize("cut, merged", [("0 800", 3), ("0 900", 0)])
def test_dim_cells_are_left_out_of_recombination(run, mothers_and_buds, cut, merged):
    """recombination_is_a_cell_fl_per_a <flag> <cut>: a cell is taken into account
    only if f.tot / a.tot - f.bg reaches the cut (about 860 for these buds and
    1020 for their mothers). Above the buds' value, they are not merged."""
    after = measure(run, mothers_and_buds, recombination_fl_per_a_nucleus=NUCLEUS_CUT,
                    recombination_is_a_cell_fl_per_a=cut)
    assert (after["xpos"] < 0).sum() == merged


# --- Parameter reference: how the recombination parameters are read and what
# --- they do on real images (docs/user/parameters.md, "Recombination of buds").


def scene_with_gap(distance):
    """Mothers with a nucleus and buds whose centres are `distance` pixels to
    the right (the circles touch at 18)."""
    mothers = [synth.Cell("circle", x, 45, 11.0) for x in MOTHER_X]
    buds = [synth.Cell("circle", x + distance, 45, 7.0) for x in MOTHER_X]
    cells = mothers + buds
    yy, xx = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]]
    fl = synth.fluorescence(SHAPE, cells, background=1000, inside=2000).astype(float)
    for m in mothers:
        fl[(xx - m.cx) ** 2 + (yy - m.cy) ** 2 <= 4] = 6000
    fl = np.clip(fl + np.random.default_rng(1).normal(0, 40, SHAPE), 0, 65535)
    return synth.brightfield(SHAPE, cells, seed=3), fl.astype(np.uint16), mothers


def merged_count(run, scene, options):
    bf, fl, _ = scene
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, **options))
    assert result.returncode == 0, result.log
    return (outputs.read_out_all(result.out_all)["xpos"] < 0).sum(), result.log


def test_cuts_without_do_recombination_merge_nothing(run, mothers_and_buds):
    """P19: the criteria alone do nothing; the log says so (without a line
    break before "Using parameters:")."""
    merged, log = merged_count(run, mothers_and_buds, {"recombination_fl_per_a_nucleus": NUCLEUS_CUT})
    assert merged == 0
    assert "Recombination cuts were set but NOT doing the" in log


def test_do_recombination_alone_merges_nothing(run, mothers_and_buds):
    """P19: without a criterion every cell counts as having a nucleus; only
    cells under 75 pixels would be merged (C94)."""
    merged, _ = merged_count(run, mothers_and_buds, {"do_recombination": True})
    assert merged == 0


def test_a_cut_applies_only_to_its_channel(run, mothers_and_buds):
    """P18: the first number is the channel's flag. A flag that no channel has
    (here 1, with a single channel of flag 0) merges nothing."""
    merged, log = merged_count(run, mothers_and_buds,
                               {"do_recombination": True, "recombination_fl_per_a_nucleus": "1 1500"})
    assert merged == 0
    assert "for fl images with flag=1." in log


def test_a_cut_needs_its_flag_and_its_number(run, mothers_and_buds):
    """P18: the cut takes two numbers, the flag and the cut; with one, Cell-ID
    stops with exit code 2 (before 1.5.1 it was read as the flag, cut 0)."""
    bf, fl, _ = mothers_and_buds
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=dict(runner.DEFAULT_PARAMETERS, do_recombination=True,
                                 recombination_fl_per_a_nucleus="1500"))
    assert result.returncode == 2
    assert "recombination_fl_per_a_nucleus takes the flag of a channel and a cut." in result.log


@pytest.mark.parametrize("distance, merged", [(15, 3), (18, 3), (20, 3), (22, 0), (30, 0), (40, 0)])
def test_only_touching_cells_are_merged(run, distance, merged):
    """C97: a cell without a nucleus is merged only into a cell whose contour
    is within about 2 pixels of its own; otherwise it stays as it is ("Cells
    too far apart to combine" or "Tried 10x to match ... giving up")."""
    count, _ = merged_count(run, scene_with_gap(distance),
                            {"do_recombination": True, "recombination_fl_per_a_nucleus": NUCLEUS_CUT})
    assert count == merged


def test_merged_buds_get_a_new_number_at_every_time_point(run, mothers_and_buds):
    """C96: in a time course the bud is merged again at every time point and
    each time it gets a new cellID; the mothers keep theirs."""
    bf, fl, mothers = mothers_and_buds
    images = {f"{kind}_t{i}.tif": image.copy() for i in (1, 2, 3) for kind, image in (("BF", bf), ("FL", fl))}
    result = run(images, [f"BF_t{i}.tif" for i in (1, 2, 3)], [f"FL_t{i}.tif" for i in (1, 2, 3)],
                 parameters=parameters(recombination_fl_per_a_nucleus=NUCLEUS_CUT))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all)
    buds = table[table["xpos"] < 0]
    assert len(buds) == 3 * len(mothers)
    assert buds["cellID"].nunique() == len(buds)
    kept = table[table["xpos"] >= 0].groupby("t.frame")["cellID"].apply(set)
    assert kept[0] == kept[1] == kept[2]


@pytest.mark.xfail(
    strict=True,
    reason="Known bug B26 (docs/behavior.md): recombination_all_new_cells written after "
    "recombination_fl_per_a_nucleus marks every cell of the first time point as having a nucleus",
)
def test_the_order_of_the_recombination_lines_does_not_matter(run, mothers_and_buds):
    nucleus_first = {"do_recombination": True, "recombination_fl_per_a_nucleus": NUCLEUS_CUT,
                     "recombination_all_new_cells": True}
    all_new_first = {"do_recombination": True, "recombination_all_new_cells": True,
                     "recombination_fl_per_a_nucleus": NUCLEUS_CUT}
    assert merged_count(run, mothers_and_buds, all_new_first)[0] == 3
    assert merged_count(run, mothers_and_buds, nucleus_first)[0] == 3


@pytest.fixture(scope="module")
def nucleus_example(data_dir):
    import tifffile

    return {p.name: tifffile.imread(p) for p in (data_dir / "nucleus").glob("*.tif")}


@pytest.mark.parametrize("cut, low, high", [(300, 5, 9), (500, 9, 13), (900, 10, 14)])
def test_recombination_on_the_nucleus_example(run, nucleus_example, cut, low, high):
    """C98: on the nucleus example (67 cells, histone as the channel of flag 0)
    the number of cells merged grows with the cut and then levels off (7, 11
    and 12 cells at 300, 500 and 900): more cells fall below the cut, but they
    must touch a cell that is still above it. Every receiving cell passes the
    cut."""
    bf, histone = "BF_Position01_time01.tif", "CFP_Position01_time01.tif"
    result = run(nucleus_example, [bf], [histone],
                 parameters=parameters(recombination_fl_per_a_nucleus=f"0 {cut}"))
    assert result.returncode == 0, result.log
    plain = run(nucleus_example, [bf], [histone])
    before = outputs.read_out_all(plain.out_all).set_index("cellID")
    after = outputs.read_out_all(result.out_all).set_index("cellID")
    buds = after[after["xpos"] < 0]
    assert low <= len(buds) <= high
    score = before["f.nucl"] / before["a.nucl"] - before["f.bg"]
    assert (score[buds.index] < cut).all()
    receivers = (-999 - buds["xpos"]).astype(int)
    assert (score[receivers.values] >= cut).all()


def test_merged_contours_are_written_with_bare_image_names(run, mothers_and_buds):
    """With bare image names, the merged contours go to COMBINE_BF.tif.out.tif."""
    bf, fl, _ = mothers_and_buds
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=parameters(recombination_fl_per_a_nucleus=NUCLEUS_CUT))
    assert result.returncode == 0, result.log
    assert (result.workdir / "COMBINE_BF.tif.out.tif").exists()


def test_recombination_with_images_in_a_folder(run, mothers_and_buds):
    """B29, fixed in 1.5.1: the merged contours go next to the bright-field
    image; before, to "COMBINE_images/BF.tif.out.tif", and Cell-ID crashed."""
    bf, fl, _ = mothers_and_buds
    result = run({"images/BF.tif": bf, "images/FL.tif": fl}, ["images/BF.tif"], ["images/FL.tif"],
                 parameters=parameters(recombination_fl_per_a_nucleus=NUCLEUS_CUT))
    assert not result.crashed
    assert result.returncode == 0, result.log
    assert (result.workdir / "images" / "COMBINE_BF.tif.out.tif").exists()


def test_recombination_with_images_in_a_folder_and_two_bright_fields(run, mothers_and_buds):
    """B45, fixed in 1.6.0: with a new bright field, the merged contours of the
    previous one are written too, and they go next to it as well."""
    bf, fl, _ = mothers_and_buds
    images = {"images/BF_t1.tif": bf, "images/FL_t1.tif": fl,
              "images/BF_t2.tif": bf, "images/FL_t2.tif": fl}
    result = run(images, ["images/BF_t1.tif", "images/BF_t2.tif"],
                 ["images/FL_t1.tif", "images/FL_t2.tif"],
                 parameters=parameters(recombination_fl_per_a_nucleus=NUCLEUS_CUT))
    assert result.returncode == 0, result.log
    assert (result.workdir / "images" / "COMBINE_BF_t2.tif.out.tif").exists()
    assert (result.workdir / "images" / "COMBINE_BF_t1.tif.out.tif").exists()



@pytest.mark.parametrize("option", ["-l", "-m"])
def test_merged_contours_are_encoded_with_the_cellid(run, mothers_and_buds, option):
    """B48: with a mask option (-l, -i, -m), the merged contours image encodes
    each contour with the cellID (65535 - cellID - 1), as BF.tif.out.tif does.
    The contour of a mother and its merged bud is one contour, with the
    mother's cellID, and the bud is not drawn by itself. Two bright fields, so
    both writes run: before the new bright field and after the last image."""
    bf, fl, mothers = mothers_and_buds
    images = {"BF_t1.tif": bf, "FL_t1.tif": fl, "BF_t2.tif": bf, "FL_t2.tif": fl}
    result = run(images, ["BF_t1.tif", "BF_t2.tif"], ["FL_t1.tif", "FL_t2.tif"],
                 parameters=parameters(recombination_fl_per_a_nucleus=NUCLEUS_CUT),
                 extra_args=(option,))
    assert result.returncode == 0, result.log
    for name in ("COMBINE_BF_t1.tif.out.tif", "COMBINE_BF_t2.tif.out.tif"):
        combined = tifffile.imread(result.workdir / name)
        assert combined.dtype == np.uint16
        encoded = (combined >= 65535 - 20) & (combined < 65535)
        assert len(np.unique(combined[encoded])) == len(mothers), name
        for m in mothers:
            y, x = int(m.cy), int(m.cx)
            left = combined[y - 2 : y + 3, x - 11 - 2 : x - 11 + 3]  # mother's far side
            right = combined[y - 2 : y + 3, x + 22 - 2 : x + 22 + 3]  # bud's far side
            values = set(np.unique(left[left >= 65535 - 20])) | set(np.unique(right[right >= 65535 - 20]))
            assert len(values) == 1 and values <= set(np.unique(combined[encoded])), (name, m.cx)
            assert not encoded[y, x + 15], (name, m.cx)  # the bud is not filled
        assert (combined == 65535).any() == (option == "-l"), name  # the cell numbers


def test_masks_file_has_no_rows_for_merged_buds(run, mothers_and_buds):
    """B49: a bud merged into its mother kept pointers to its old contour, part
    of it freed and part joined to the mother's. With -t the masks file walked
    it: the bud got rows from the mother's contour and from invalid memory
    (under valgrind, a crash). Now the bud has no rows of its own: its pixels
    are in the mother's, as in the images drawn since B48."""
    bf, fl, mothers = mothers_and_buds
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 parameters=parameters(recombination_fl_per_a_nucleus=NUCLEUS_CUT), extra_args=("-t",))
    assert result.returncode == 0, result.log
    table = outputs.read_out_all(result.out_all).set_index("cellID")
    merged = set(table.index[table["xpos"] < 0])
    assert len(merged) == len(mothers)
    with gzip.open(result.workdir / "out_all_masks.tsv.gz", "rt") as masks:
        ids = {int(line.split("\t")[0]) for line in masks.read().splitlines()[1:]}
    assert ids == set(table.index) - merged
