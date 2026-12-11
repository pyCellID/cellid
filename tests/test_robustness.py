"""How Cell-ID handles problematic inputs.

A clean failure (an error message and a positive exit code) is acceptable; a
crash (killed by a signal, or a memory error reported by a sanitizer) is not.
Exit codes seen: 3 lists of different length, 4 image that cannot be opened,
6 images of different size, 7 output that cannot be written, 8 a list or a name
beyond Cell-ID's limits.
"""

import pytest

from cellid_testing import outputs, runner, synth


def path_of_length(length, name):
    """A path of exactly ``length`` characters ending in ``name``, in folders
    of at most 100 characters (file systems limit each part to 255)."""
    folders, left = [], length - len(name)
    while left > 0:
        part = min(100, left) - 1
        if part == 0:  # a single character left: lengthen the previous folder
            folders[-1] += "d"
        else:
            folders.append("d" * part)
        left -= part + 1
    return "/".join(folders) + "/" + name


@pytest.fixture(scope="module")
def images():
    cells, shape = synth.grid("circle", 2, 56, seed=61)
    return synth.brightfield(shape, cells, seed=61), synth.flat(shape, 1000)


def test_missing_image_is_reported(run, images):
    bf, _ = images
    result = run({"BF.tif": bf}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 4
    assert "Couldn't open tif file FL.tif" in result.log


def test_file_that_is_not_a_tiff_is_reported(run, images):
    bf, _ = images
    result = run({"BF.tif": bf, "FL.tif": b"not an image"}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 4


def test_images_of_different_size_are_rejected(run, images):
    bf, _ = images
    result = run({"BF.tif": bf, "FL.tif": synth.flat((100, 90), 1000)}, ["BF.tif"], ["FL.tif"])
    assert result.returncode == 6


def test_output_that_cannot_be_written_is_reported(run, images, cell_binary):
    bf, fl = images
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"])
    rerun = __import__("subprocess").run(
        [str(cell_binary), "-p", "parameters.txt", "-b", "bf.txt", "-f", "fl.txt",
         "-o", "missing_directory/out"],
        cwd=result.workdir, capture_output=True, text=True,
    )
    assert rerun.returncode == 7
    assert "Couldn't open the output files missing_directory/out_*." in rerun.stdout


def test_empty_lists_give_an_empty_table(run, images):
    """Characterization: empty image lists are not an error; out_all has only
    the header."""
    result = run({}, [], [])
    assert result.returncode == 0
    assert len(outputs.read_out_all(result.out_all)) == 0


def test_paths_with_spaces_are_split(run, images):
    """Characterization (C05): the lists are read word by word, so a path with
    a space becomes two paths and the first one cannot be opened."""
    bf, fl = images
    result = run({"BF t1.tif": bf, "FL t1.tif": fl}, ["BF t1.tif"], ["FL t1.tif"])
    assert result.returncode == 4
    assert not result.crashed


def test_paths_up_to_500_characters_work(run, images):
    bf, fl = images
    folder = "/".join(["d" * 120] * 4) + "/"  # 484 characters
    result = run({folder + "BF.tif": bf, folder + "FL.tif": fl},
                 [folder + "BF.tif"], [folder + "FL.tif"])
    assert result.returncode == 0


def test_paths_of_499_characters_work_with_every_name_built_from_them(run, images):
    """499 characters is the limit. The longest name Cell-ID builds from an
    image, COMBINE_ + name + .out.tif, still fits (B15)."""
    bf, fl = images
    bf_path, fl_path = path_of_length(499, "BF.tif"), path_of_length(499, "FL.tif")
    assert len(bf_path) == len(fl_path) == 499
    result = run({bf_path: bf, fl_path: fl}, [bf_path], [fl_path],
                 parameters=dict(runner.DEFAULT_PARAMETERS, do_recombination=True))
    assert result.returncode == 0
    combine = result.workdir / bf_path.rsplit("/", 1)[0] / "COMBINE_BF.tif.out.tif"
    assert combine.exists()


def test_longer_paths_are_reported(run, images):
    """Until 1.5.0 a longer path overflowed a fixed buffer and Cell-ID aborted
    (B15). Now it stops before reading any image, with exit code 8."""
    bf, fl = images
    bf_path = path_of_length(500, "BF.tif")
    result = run({bf_path: bf, "FL.tif": fl}, [bf_path], ["FL.tif"])
    assert not result.crashed
    assert result.returncode == 8
    assert "Error in bf.txt: image 1 has a name longer than 499 characters." in result.log


def test_longer_output_name_is_reported(run, images):
    bf, fl = images
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"],
                 extra_args=("-o", "o" * 500))
    assert not result.crashed
    assert result.returncode == 8
    assert "the output name given with -o is longer than 499 characters" in result.log


@pytest.fixture(scope="module")
def tiny():
    cells, shape = synth.grid("circle", 1, 40, seed=1)
    return synth.brightfield(shape, cells, seed=1), synth.flat(shape, 1000)


def test_1000_images_work(run, tiny):
    bf, fl = tiny
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"] * 1000, ["FL.tif"] * 1000)
    assert result.returncode == 0
    assert len(outputs.read_out_all(result.out_all)) == 1000


def test_more_than_1000_images_are_reported(run, tiny):
    """Until 1.5.0 the extra names were written past the end of fixed arrays
    (B07). Now Cell-ID stops before reading any image, with exit code 8."""
    bf, fl = tiny
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"] * 1001, ["FL.tif"] * 1001)
    assert not result.crashed
    assert result.returncode == 8
    assert "Error in bf.txt: 1001 images; Cell-ID accepts at most 1000 per list." in result.log


def test_bright_field_as_fluorescence_beyond_1000_images_is_reported(run, tiny):
    """treat_brightfield_as_fluorescence_also adds the bright fields to the
    lists, which can take them beyond 1000 images (B07)."""
    bf, fl = tiny
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"] * 1000, ["FL.tif"] * 1000,
                 parameters=dict(runner.DEFAULT_PARAMETERS,
                                 treat_brightfield_as_fluorescence_also=True))
    assert not result.crashed
    assert result.returncode == 8
    assert "with treat_brightfield_as_fluorescence_also the lists have more than 1000" \
        in result.log


def test_missing_image_lists_stop_with_exit_code_7(run, images, cell_binary):
    """C06: without -b or -f, Cell-ID stops with exit code 7 and
    "Couldnt open file (null)."."""
    import subprocess

    bf, fl = images
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"])
    for missing in ("-b", "-f"):
        args = {"-p": "parameters.txt", "-b": "bf.txt", "-f": "fl.txt", "-o": "again/out"}
        del args[missing]
        rerun = subprocess.run([str(cell_binary)] + [x for pair in args.items() for x in pair],
                               cwd=result.workdir, capture_output=True, text=True)
        assert rerun.returncode == 7
        assert "Couldnt open file (null)." in rerun.stdout


def test_without_o_the_outputs_are_called_output(run, images, cell_binary):
    """Without -o, the tables are Output_all and Output_bf_fl_mapping in the
    current folder."""
    import subprocess

    bf, fl = images
    result = run({"BF.tif": bf, "FL.tif": fl}, ["BF.tif"], ["FL.tif"])
    rerun = subprocess.run([str(cell_binary), "-p", "parameters.txt", "-b", "bf.txt", "-f", "fl.txt"],
                           cwd=result.workdir, capture_output=True, text=True)
    assert rerun.returncode == 0
    assert (result.workdir / "Output_all").exists() and (result.workdir / "Output_bf_fl_mapping").exists()


def test_annotated_image_that_cannot_be_written_is_reported(run, images):
    """B29, fixed in 1.5.1: a folder in the place of FL.tif.out.tif. Cell-ID
    says it cannot write it and goes on; before, it crashed."""
    bf, fl = images
    result = run({"BF.tif": bf, "FL.tif": fl, "FL.tif.out.tif/placeholder": b""}, ["BF.tif"], ["FL.tif"])
    assert "TIFFOpen: FL.tif.out.tif" in result.log
    assert "Couldn't output data to tif file FL.tif.out.tif." in result.log
    assert not result.crashed
    assert result.returncode == 0
    assert result.out_all.exists()
